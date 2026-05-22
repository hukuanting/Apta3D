from __future__ import annotations

from pathlib import Path
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np

from compartments import CONFUSION_MATRIX_ORGANS, EXTENSION_ORGANS, REPORT_ORGAN_ORDER
from normalization import amount_fraction_curve


ORGAN_COLORS = {
    "aorta": "#1f77b4",
    "venous": "#6baed6",
    "heart": "#ef3b2c",
    "lung": "#31a354",
    "liver": "#e6550d",
    "kidney": "#2ca25f",
    "spleen": "#756bb1",
    "stomach": "#636363",
    "pancreas": "#9ecae1",
    "bone": "#969696",
    "muscle": "#74c476",
    "tumor": "#cb181d",
}


class PBPKVisualizer:
    def __init__(
        self,
        out_dir: Path,
        dpi: int = 150,
        plot_ymax: float | None = None,
        plot_focus_percentile: float = 95.0,
    ) -> None:
        self.out_dir = out_dir
        self.dpi = dpi
        self.plot_ymax = plot_ymax
        self.plot_focus_percentile = plot_focus_percentile
        self.out_dir.mkdir(parents=True, exist_ok=True)

    def plot_sequence_windows(
        self,
        seq_id: str,
        suv_curves: Dict[str, np.ndarray],
        amount_states_nmol: Dict[str, np.ndarray],
        dose_nmol: float,
    ) -> Dict[str, Path]:
        early = self._plot(seq_id, suv_curves, amount_states_nmol, dose_nmol, 0.0, 1.0, f"pk_{seq_id}_early.png")
        return {"early": early}

    def plot_auc_confusion_matrix(self, auc_df) -> Path:
        if auc_df.empty:
            return self.out_dir / "organ_auc_confusion_matrix.png"

        pivot = auc_df.pivot(index="seq_id", columns="organ", values="auc_value")
        pivot = pivot.reindex(columns=[o for o in CONFUSION_MATRIX_ORGANS if o in pivot.columns])
        pivot = pivot.fillna(0.0)

        values = pivot.to_numpy(dtype=float)
        # Compress the dynamic range first so a few large cells do not flatten the rest.
        values_display = np.log1p(values)
        col_max = values_display.max(axis=0, keepdims=True)
        col_max[col_max == 0.0] = 1.0
        normalized = values_display / col_max

        fig, ax = plt.subplots(figsize=(max(12, 0.9 * normalized.shape[1] + 4), max(4, 0.55 * normalized.shape[0] + 3)))
        im = ax.imshow(
            normalized,
            aspect="auto",
            cmap="turbo",
            norm=PowerNorm(gamma=0.65, vmin=0.0, vmax=1.0),
        )
        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label("Normalized color scale by organ (0-1)", fontsize=12)

        xlabels = []
        for organ in pivot.columns:
            if organ == "bladder":
                xlabels.append("bladder")
            elif organ in EXTENSION_ORGANS:
                xlabels.append(f"{organ}\n[ext]")
            else:
                xlabels.append(organ)
        ax.set_xticks(np.arange(len(pivot.columns)))
        ax.set_xticklabels(xlabels, rotation=30, ha="right", fontsize=10)
        ax.set_yticks(np.arange(len(pivot.index)))
        ax.set_yticklabels(list(pivot.index), fontsize=10)
        ax.set_title("13-Organ AUC Confusion Matrix", fontsize=14)

        for i in range(normalized.shape[0]):
            for j in range(normalized.shape[1]):
                norm_val = normalized[i, j]
                text_color = "white" if normalized[i, j] > 0.60 else "black"
                ax.text(j, i, f"{norm_val:.2f}", ha="center", va="center", fontsize=7, color=text_color)

        plt.tight_layout()
        out = self.out_dir / "organ_auc_confusion_matrix.png"
        plt.savefig(out, dpi=self.dpi, bbox_inches="tight")
        plt.close(fig)
        return out

    def _plot(
        self,
        seq_id: str,
        suv_curves: Dict[str, np.ndarray],
        amount_states_nmol: Dict[str, np.ndarray],
        dose_nmol: float,
        start_h: float,
        end_h: float,
        filename: str,
    ) -> Path:
        time_h = suv_curves["time"]
        mask = (time_h >= start_h) & (time_h <= end_h)
        x = time_h[mask] * 60.0 if end_h <= 1.0 else time_h[mask]

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
        for organ in REPORT_ORGAN_ORDER:
            if organ in ("bladder", "gallbladder"):
                continue
            curve = suv_curves.get(organ)
            if curve is None:
                continue
            is_extension = organ in EXTENSION_ORGANS
            ax1.plot(
                x,
                curve[mask],
                lw=2.2 if organ in ("aorta", "kidney", "liver", "tumor") else 1.4,
                alpha=0.95 if organ in ("aorta", "kidney", "liver", "tumor") else 0.7,
                color=ORGAN_COLORS.get(organ, "#444444"),
                ls="--" if is_extension else "-",
                label=f"{organ} [ext]" if is_extension else organ,
            )
        ax1.set_ylabel("SUV_like (a.u.)", fontsize=16)
        ax1.set_title(f"{seq_id}  {'0-60 min' if end_h <= 1.0 else '0-72 h'}", fontsize=16)
        ymax = self._compute_focus_ymax(suv_curves, mask)
        if ymax is not None:
            ax1.set_ylim(0.0, ymax)
        ax1.grid(True, alpha=0.25)
        ax1.legend(ncol=4, fontsize=16, loc="upper right")

        bladder = amount_fraction_curve(amount_states_nmol["bladder_nmol"], dose_nmol)
        gb = amount_fraction_curve(amount_states_nmol["gallbladder_nmol"], dose_nmol)
        ax2.plot(x, bladder[mask], color="#31a354", lw=2.0, label="bladder amount / dose")
        ax2.plot(x, gb[mask], color="#fd8d3c", lw=2.0, label="gallbladder amount / dose")
        ax2.set_ylabel("Amount Fraction", fontsize=16)
        ax2.set_xlabel("Time (min)" if end_h <= 1.0 else "Time (h)", fontsize=16)
        ax2.grid(True, alpha=0.25)
        ax2.legend(fontsize=16, loc="upper left")

        out = self.out_dir / filename
        plt.tight_layout()
        plt.savefig(out, dpi=self.dpi, bbox_inches="tight")
        plt.close(fig)
        return out

    def _compute_focus_ymax(self, suv_curves: Dict[str, np.ndarray], mask: np.ndarray) -> float | None:
        if self.plot_ymax is not None and self.plot_ymax > 0:
            return float(self.plot_ymax)

        values = []
        for organ in REPORT_ORGAN_ORDER:
            if organ in ("bladder", "gallbladder"):
                continue
            curve = suv_curves.get(organ)
            if curve is None:
                continue
            organ_vals = np.asarray(curve[mask], dtype=float)
            organ_vals = organ_vals[np.isfinite(organ_vals)]
            organ_vals = organ_vals[organ_vals > 0]
            if organ_vals.size:
                values.append(organ_vals)

        if not values:
            return None

        merged = np.concatenate(values)
        ymax = float(np.percentile(merged, self.plot_focus_percentile))
        raw_max = float(np.max(merged))
        if ymax <= 0:
            return raw_max if raw_max > 0 else None
        return min(raw_max, ymax * 1.15)
