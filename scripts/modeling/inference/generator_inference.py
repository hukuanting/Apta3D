from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional

import torch

from ..config.generator_config import DPOConfig, GeneratorFinetuneConfig, GeneratorPretrainConfig
from ..data.generator_data import clean_dna_sequence, decode_generator_tokens, seq_len_to_bin
from ..interfaces.generator_interface import SiteConditionedGenerator
from ..models.generator_model import SiteConditionedGeneratorModel
from ..utils.checkpoint import load_checkpoint
from ..utils.generator_metrics import compute_specificity_scores
from .predictor import AptamerPredictor


def _infer_generator_config(cfg_dict: dict):
    if "generator_ckpt" in cfg_dict or "scorer_ckpt" in cfg_dict:
        return DPOConfig.from_dict(cfg_dict)
    if "site_encoder_ckpt" in cfg_dict or "feature_dir" in cfg_dict:
        return GeneratorFinetuneConfig.from_dict(cfg_dict)
    return GeneratorPretrainConfig.from_dict(cfg_dict)


class AptamerGenerator(SiteConditionedGenerator):
    """Site-conditioned sequence generator with optional scorer reranking."""

    def __init__(
        self,
        checkpoint_path: str | Path,
        scorer_checkpoint_path: str | Path | None = None,
        device: str = "auto",
    ):
        if device == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        self.device = torch.device(device)
        self.ckpt_path = Path(checkpoint_path)
        if not self.ckpt_path.exists():
            raise FileNotFoundError(f"Generator checkpoint not found: {self.ckpt_path}")

        ckpt = load_checkpoint(self.ckpt_path, self.device)
        if not ckpt:
            raise ValueError(f"Failed to load generator checkpoint: {self.ckpt_path}")

        cfg_dict = ckpt.get("config", {})
        self.cfg = _infer_generator_config(cfg_dict)
        self.model = SiteConditionedGeneratorModel(self.cfg.generator).to(self.device)

        state_dict = None
        for key in ("generator_state_dict", "model_state_dict", "state_dict"):
            if key in ckpt:
                state_dict = ckpt[key]
                break
        if state_dict is None and all(isinstance(v, torch.Tensor) for v in ckpt.values()):
            state_dict = ckpt
        if state_dict is None:
            raise ValueError("Generator checkpoint does not contain a recognizable state_dict payload.")

        missing, unexpected = self.model.load_state_dict(state_dict, strict=False)
        self.model.eval()
        self.scorer = AptamerPredictor(scorer_checkpoint_path, device=device) if scorer_checkpoint_path else None

        print(f"[Generator] Loaded checkpoint {self.ckpt_path.name}")
        print(f"  missing={len(missing)} unexpected={len(unexpected)}")

    @torch.no_grad()
    def generate(
        self,
        site_emb: torch.Tensor,
        num_candidates: int = 100,
        max_new_tokens: Optional[int] = None,
        temperature: Optional[float] = None,
        top_k: Optional[int] = None,
        top_p: Optional[float] = None,
        site_mask: Optional[torch.Tensor] = None,
        length_bin: Optional[int] = None,
    ) -> List[str]:
        site_emb = site_emb.to(self.device)
        mask = site_mask.to(self.device) if site_mask is not None else None
        lb = torch.tensor(length_bin, dtype=torch.long, device=self.device) if length_bin is not None else None

        tokens = self.model.generate(
            site_emb=site_emb,
            max_new_tokens=int(max_new_tokens or self.cfg.generator.max_seq_len),
            temperature=temperature,
            top_k=top_k,
            top_p=top_p,
            num_return_sequences=max(1, int(num_candidates)),
            site_mask=mask,
            length_bin=lb,
        )
        seqs: List[str] = []
        seen = set()
        for row in tokens:
            seq = clean_dna_sequence(decode_generator_tokens(row))
            if seq and seq not in seen:
                seen.add(seq)
                seqs.append(seq)
        return seqs

    @torch.no_grad()
    def generate_diverse(
        self,
        site_emb: torch.Tensor,
        num_candidates: int = 100,
        temperatures: tuple[float, ...] = (0.85, 1.0, 1.15, 1.3, 1.45),
        top_ps: tuple[float, ...] = (0.92, 0.97, 1.0),
        top_ks: tuple[int, ...] = (0, 4, 8),
        site_mask: Optional[torch.Tensor] = None,
        length_bin: Optional[int] = None,
    ) -> List[str]:
        num_buckets = max(1, len(temperatures) * len(top_ps) * len(top_ks))
        per_bucket = max(1, int(math.ceil(float(num_candidates) / float(num_buckets))))
        out: List[str] = []
        seen = set()
        for temp in temperatures:
            for top_p in top_ps:
                for top_k in top_ks:
                    seqs = self.generate(
                        site_emb=site_emb,
                        num_candidates=per_bucket,
                        temperature=temp,
                        top_k=top_k,
                        top_p=top_p,
                        site_mask=site_mask,
                        length_bin=length_bin,
                    )
                    for seq in seqs:
                        if seq not in seen:
                            seen.add(seq)
                            out.append(seq)
        return out[: max(1, int(num_candidates))]

    @torch.no_grad()
    def generate_beam(
        self,
        site_emb: torch.Tensor,
        beam_width: int = 4,
        max_new_tokens: int | None = None,
        num_return_sequences: int = 1,
        site_mask: Optional[torch.Tensor] = None,
        length_bin: Optional[int] = None,
    ) -> List[str]:
        site_emb = site_emb.to(self.device)
        if site_emb.ndim == 1:
            site_emb = site_emb.unsqueeze(0)
        tokens = self.model.beam_search(
            site_emb=site_emb, # Note: SiteConditionedGeneratorModel.beam_search now supports batch dimension
            beam_width=beam_width,
            max_new_tokens=int(max_new_tokens or self.cfg.generator.max_seq_len),
            num_return_sequences=num_return_sequences,
            site_mask=site_mask.to(self.device) if site_mask is not None else None,
            length_bin=torch.tensor(length_bin, dtype=torch.long, device=self.device) if length_bin is not None else None,
        )
        seqs: List[str] = []
        seen = set()
        for row in tokens:
            seq = clean_dna_sequence(decode_generator_tokens(row))
            if seq and seq not in seen:
                seen.add(seq)
                seqs.append(seq)
        return seqs

    @torch.no_grad()
    def generate_with_constraints(
        self,
        site_emb: torch.Tensor,
        num_candidates: int = 100,
        target_length: int | None = None,
        required_motif: str | None = None,
        gc_range: tuple[float, float] | None = None,
        max_attempts_multiplier: int = 8,
        site_mask: Optional[torch.Tensor] = None,
    ) -> List[str]:
        accepted: List[str] = []
        seen = set()
        attempts = 0
        max_attempts = max(1, num_candidates * max_attempts_multiplier)
        motif = clean_dna_sequence(required_motif or "")
        length_bin = None
        if target_length is not None:
            from ..data.generator_data import seq_len_to_bin
            length_bin = seq_len_to_bin(target_length)
        
        while len(accepted) < num_candidates and attempts < max_attempts:
            attempts += 1
            seqs = self.generate_diverse(site_emb, num_candidates=min(16, num_candidates), site_mask=site_mask, length_bin=length_bin)
            for seq in seqs:
                if seq in seen:
                    continue
                seen.add(seq)
                if target_length is not None and len(seq) != int(target_length):
                    continue
                if motif and motif not in seq:
                    continue
                if gc_range is not None and seq:
                    gc = float(seq.count("G") + seq.count("C")) / float(len(seq))
                    if gc < float(gc_range[0]) or gc > float(gc_range[1]):
                        continue
                accepted.append(seq)
                if len(accepted) >= num_candidates:
                    break
        return accepted

    @torch.no_grad()
    def generate_from_site_graph(
        self,
        site_graph: dict,
        matcher: AptamerPredictor,
        num_candidates: int = 100,
        diverse: bool = True,
        target_lengths: Optional[List[int]] = None,
    ) -> List[str]:
        p_batch = matcher._prepare_protein(site_graph)
        use_multi = getattr(self.cfg.generator, "use_multi_token_site", True)
        protein_tower = getattr(getattr(matcher, "model", None), "protein_tower", None)
        if use_multi and protein_tower is not None and hasattr(protein_tower, "encode_dense"):
            max_nodes = getattr(self.cfg.generator, "site_max_nodes", 128)
            site_emb, site_mask = protein_tower.encode_dense(
                x_lock=p_batch["x_lock"],
                x_esm=p_batch["x_esm"],
                pos=p_batch["pos"],
                edge_index=p_batch["edge_index"],
                edge_attr=p_batch["edge_attr"],
                batch=p_batch["batch"],
                max_nodes=max_nodes,
            )
        else:
            site_emb = matcher.model.encode_protein(p_batch)
            site_mask = None

        if target_lengths:
            uniq_lengths = []
            seen_lengths = set()
            for value in target_lengths:
                try:
                    length = int(value)
                except Exception:
                    continue
                if length <= 0 or length in seen_lengths:
                    continue
                seen_lengths.add(length)
                uniq_lengths.append(length)
            if uniq_lengths:
                per_length = max(1, int(math.ceil(float(num_candidates) / float(len(uniq_lengths)))))
                seqs: List[str] = []
                seen = set()
                for target_length in uniq_lengths:
                    length_bin = seq_len_to_bin(target_length)
                    if diverse:
                        local = self.generate_diverse(
                            site_emb,
                            num_candidates=per_length,
                            site_mask=site_mask,
                            length_bin=length_bin,
                        )
                    else:
                        local = self.generate(
                            site_emb,
                            num_candidates=per_length,
                            site_mask=site_mask,
                            length_bin=length_bin,
                        )
                    for seq in local:
                        if seq not in seen:
                            seen.add(seq)
                            seqs.append(seq)
                if seqs:
                    return seqs[: max(1, int(num_candidates))]

        if diverse:
            return self.generate_diverse(site_emb, num_candidates=num_candidates, site_mask=site_mask)
        return self.generate(site_emb, num_candidates=num_candidates, site_mask=site_mask)

    def generate_and_rerank(
        self,
        site_graph: dict,
        matcher: AptamerPredictor,
        num_candidates: int = 1000,
        top_k: int = 100,
        off_target_graphs: Optional[List[dict]] = None,
        specificity_weight: float = 1.0,
        kd_weight: float = 0.0,
    ) -> List[Dict[str, float]]:
        candidates = self.generate_from_site_graph(site_graph, matcher, num_candidates=num_candidates, diverse=True)
        results = matcher.predict(site_graph, candidates)
        off_target_max = {str(seq): 0.0 for seq in candidates}
        for neg_graph in off_target_graphs or []:
            neg_rows = matcher.predict(neg_graph, candidates)
            for row in neg_rows:
                seq = str(row.get("sequence", ""))
                compat = float(row.get("compatibility_score", 0.0))
                if seq:
                    off_target_max[seq] = max(off_target_max.get(seq, 0.0), compat)
        enriched: List[Dict[str, float]] = []
        for row in results:
            spec = compute_specificity_scores(
                compatibility_score=float(row.get("compatibility_score", 0.0)),
                kd_proxy=float(row.get("kd_proxy", 0.0)),
                offtarget_max_compatibility=off_target_max.get(str(row.get("sequence", "")), 0.0),
                offtarget_weight=specificity_weight,
                kd_weight=kd_weight,
            )
            merged = dict(row)
            merged.update(spec)
            enriched.append(merged)
        sort_key = "ranking_score" if off_target_graphs else "compatibility_score"
        enriched.sort(key=lambda x: float(x.get(sort_key, 0.0)), reverse=True)
        return enriched[:top_k]
