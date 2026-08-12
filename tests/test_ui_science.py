from pathlib import Path

import pandas as pd

from ui.charts import enrich_candidates, structure_vs_spr_figure
from ui.science import (
    FINAL_SPR_EVIDENCE,
    attach_final_spr_evidence,
    filter_developable_candidates,
    resolve_design_inputs,
    sequence_max_run,
)
from ui.structure_viz import (
    best_protein_chain_match,
    extract_last_pdb_model,
    find_interface_residues,
    load_structure,
    parse_residue_keys,
    resolve_residue_selection,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_residue_key_parser_preserves_insertion_codes():
    assert parse_residue_keys("H:77A; H:89, L:12") == {"H:77A", "H:89", "L:12"}


def test_design_modes_have_isolated_complete_input_contracts():
    auto = resolve_design_inputs(
        "complex",
        auto_protein_path="pure_auto.cif",
        auto_complex_path="reference_complex.cif",
        manual_protein_path="pure_manual.cif",
        manual_residue_keys="H:89",
    )
    assert auto.ready
    assert auto.protein_path == "pure_auto.cif"
    assert auto.complex_path == "reference_complex.cif"
    assert auto.residue_keys == ""

    manual = resolve_design_inputs(
        "manual",
        auto_protein_path="demo_thrombin.cif",
        auto_complex_path="demo_hd22.cif",
        manual_protein_path=None,
        manual_residue_keys="H:89",
    )
    assert not manual.ready
    assert manual.protein_path is None
    assert manual.complex_path is None
    assert manual.residue_keys == "H:89"


def test_manual_residue_selection_merges_valid_keys_and_reports_missing():
    valid, invalid = resolve_residue_selection(
        ["H:89 (ARG)", "H:77A (GLY)"],
        "H:93; X:999",
        ["H:77A", "H:89", "H:93", "L:12"],
    )
    assert valid == ["H:77A", "H:89", "H:93"]
    assert invalid == ["X:999"]


def test_sequence_gates_reject_poly_t_and_preserve_upstream_order():
    candidates = pd.DataFrame(
        {
            "sequence": [
                "T" * 32,
                "ACGTACGTACGTACGT",
                "GGGACCGTACCGTTAA",
                "ACGTNNNNACGTACGT",
            ],
            "generator_mean_log_prob": [-0.1, -0.5, -0.6, -0.7],
        }
    )
    kept = filter_developable_candidates(
        candidates,
        min_len=14,
        max_len=40,
        gc_min=0.20,
        gc_max=0.85,
        max_homopolymer=5,
        top_k=10,
    )
    assert kept["sequence"].tolist() == ["ACGTACGTACGTACGT", "GGGACCGTACCGTTAA"]
    assert kept["passes_developability"].all()
    assert sequence_max_run("AAACCCCCGT") == 5


def test_candidate_enrichment_preserves_formal_candidate_ids():
    data = enrich_candidates(pd.DataFrame({"candidate_id": ["E1-1"], "sequence": ["ACGTACGT"]}))
    assert data.loc[0, "candidate_id"] == "E1-1"
    assert data.loc[0, "gc_percent"] == 50.0


def test_spr_plot_contract_uses_primary_and_diagnostic_values():
    data = pd.DataFrame(
        {
            "candidate_id": ["E1-1", "E2-1"],
            "sequence": ["ACGTACGT", "GGGACGTA"],
            "protein_dna_buried_sasa_A2": [1200.0, 1900.0],
            "apparent_kd_nm": [3.13, 2.07],
            "five_concentration_kd_nm": [31.2, 23.4],
            "iptm": [0.83, 0.91],
            "mean_atom_plddt": [79.0, 88.4],
        }
    )
    figure = structure_vs_spr_figure(data)
    assert len(figure.data) == 2
    assert figure.layout.yaxis.type == "log"


def test_final_spr_contract_matches_all_six_structure_sequences():
    metrics = pd.read_csv(PROJECT_ROOT / "paper" / "analysis" / "structure_prediction_metrics_top_models.csv")
    cohort = attach_final_spr_evidence(metrics[metrics["model_index"] == 0])
    assert cohort["candidate_id"].tolist() == ["E1-1", "E1-2", "E1-3", "E2-1", "E2-2", "E2-3"]
    assert cohort["aptamer_sequence"].str.len().tolist() == cohort["aptamer_length"].tolist()
    assert cohort.loc[cohort["candidate_id"] == "E2-3", "apparent_kd_nm"].item() == 1.92
    assert set(cohort["paper_id"]) == set(FINAL_SPR_EVIDENCE)


def test_hd22_mmcif_has_nucleic_chain_and_geometric_interface():
    path = PROJECT_ROOT / "inference_data" / "hd22_ans.cif"
    structure = load_structure(path)
    pure = load_structure(PROJECT_ROOT / "inference_data" / "thrombin.cif")
    contacts = find_interface_residues(path)
    match = best_protein_chain_match(
        structure,
        pure,
        source_chains={key.split(":", 1)[0] for key in contacts},
    )
    assert len(structure.protein_residues) > 200
    assert len(structure.nucleic_residues) == 27
    assert len(contacts) >= 10
    assert match is not None
    assert match.identity > 0.95
    assert match.source_coverage > 0.95


def test_last_model_extraction_is_compact_and_selects_final_frame(tmp_path):
    source = tmp_path / "trajectory.pdb"
    source.write_text(
        "REMARK test\n"
        "MODEL        1\n"
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "ATOM      1  CA  ALA A   1       9.000   0.000   0.000  1.00  0.00           C\n"
        "ENDMDL\nEND\n",
        encoding="utf-8",
    )
    destination = extract_last_pdb_model(source, tmp_path / "final.pdb")
    text = destination.read_text(encoding="utf-8")
    assert "MODEL        2" in text
    assert "MODEL        1" not in text
    assert "       9.000" in text
