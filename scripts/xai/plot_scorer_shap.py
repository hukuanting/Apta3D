from __future__ import annotations

import argparse
import os
from pathlib import Path

os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scripts.xai.common import XLOCK_FEATURE_NAMES

FIG_DPI = 300


def set_pub_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": FIG_DPI,
        "savefig.dpi": FIG_DPI,
    })


def main(args):
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    set_pub_style()
    shap_values = np.load(args.shap_values)
    test_xlocks = np.load(args.test_xlocks)
    if shap_values.ndim > 2:
        shap_values = np.squeeze(shap_values)

    try:
        import shap  # type: ignore
        plt.figure(figsize=(8, 10))
        shap.summary_plot(shap_values, test_xlocks, feature_names=XLOCK_FEATURE_NAMES, show=False, max_display=20)
        plt.title("SHAP Feature Importance\n(Protein Site to Compatibility Logit)", fontweight="bold")
        plt.tight_layout()
        plt.savefig(out_dir / "shap_summary_beeswarm.png", dpi=FIG_DPI, bbox_inches="tight")
        plt.close()
    except Exception:
        mean_abs = np.abs(shap_values).mean(axis=0)
        top = np.argsort(mean_abs)[::-1][:20]
        fig, ax = plt.subplots(figsize=(8, 8))
        ax.barh([XLOCK_FEATURE_NAMES[i] for i in top[::-1]], mean_abs[top[::-1]], color="#3A7EBD")
        ax.set_xlabel("Mean |Attribution|")
        ax.set_title("Feature Attribution Summary\n(SHAP-compatible fallback)", fontweight="bold")
        plt.tight_layout()
        plt.savefig(out_dir / "shap_summary_beeswarm.png", dpi=FIG_DPI, bbox_inches="tight")
        plt.close()

    mean_abs = np.abs(shap_values).mean(axis=0)
    sorted_idx = np.argsort(mean_abs)[::-1][:15]
    fig, ax = plt.subplots(figsize=(8, 6))
    vals = mean_abs[sorted_idx[::-1]]
    bars = ax.barh([XLOCK_FEATURE_NAMES[i] for i in sorted_idx[::-1]], vals, color="#E84B3C")
    ax.set_xlabel("Mean |Attribution|")
    ax.set_title("Top 15 Features Driving Compatibility Logit", fontweight="bold")
    for bar, val in zip(bars, vals):
        ax.text(val + max(vals.max() * 0.01, 1e-6), bar.get_y() + bar.get_height() / 2, f"{val:.4f}", va="center", fontsize=8)
    plt.tight_layout()
    plt.savefig(out_dir / "shap_bar_top15.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.close()

    shap_sums = shap_values.sum(axis=1)
    for label, idx in [("high_score", int(np.argmax(shap_sums))), ("low_score", int(np.argmin(shap_sums)))]:
        order = np.argsort(np.abs(shap_values[idx]))[::-1][:15]
        fig, ax = plt.subplots(figsize=(8, 6))
        colors = ["#E84B3C" if shap_values[idx, i] >= 0 else "#3A7EBD" for i in order[::-1]]
        ax.barh([XLOCK_FEATURE_NAMES[i] for i in order[::-1]], shap_values[idx, order[::-1]], color=colors)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlabel("Attribution")
        ax.set_title(f"Waterfall-Style Attribution: {label.replace('_', ' ').title()}", fontweight="bold")
        plt.tight_layout()
        plt.savefig(out_dir / f"shap_waterfall_{label}.png", dpi=FIG_DPI, bbox_inches="tight")
        plt.close()

    top2 = np.argsort(mean_abs)[::-1][:2]
    fig, ax = plt.subplots(figsize=(7, 5))
    sc = ax.scatter(test_xlocks[:, top2[0]], shap_values[:, top2[0]], c=test_xlocks[:, top2[1]], cmap="viridis", s=24)
    ax.set_xlabel(XLOCK_FEATURE_NAMES[top2[0]])
    ax.set_ylabel("Attribution")
    ax.set_title(f"Dependence: {XLOCK_FEATURE_NAMES[top2[0]]}", fontweight="bold")
    cb = plt.colorbar(sc, ax=ax)
    cb.set_label(XLOCK_FEATURE_NAMES[top2[1]])
    plt.tight_layout()
    plt.savefig(out_dir / "shap_dependence_top2.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.close()
    print(f"Saved scorer figures to {out_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--shap_values", required=True)
    parser.add_argument("--test_xlocks", required=True)
    parser.add_argument("--output_dir", default="results/xai/scorer")
    main(parser.parse_args())
