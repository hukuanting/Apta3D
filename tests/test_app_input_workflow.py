from pathlib import Path

from streamlit.testing.v1 import AppTest


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _app() -> AppTest:
    return AppTest.from_file(str(PROJECT_ROOT / "app.py"), default_timeout=60)


def test_design_mode_switch_changes_the_complete_input_contract():
    app = _app().run()
    assert not app.exception
    assert app.radio[0].value == "complex"
    assert len(app.get("file_uploader")) == 2

    app.radio[0].set_value("manual").run()
    assert not app.exception
    assert app.radio[0].value == "manual"
    assert len(app.get("file_uploader")) == 1
    assert app.session_state["manual_protein_path"] is None


def test_demo_populates_only_the_automatic_mode_structure_state():
    app = _app()
    app.query_params["demo"] = "1"
    app.run()

    assert not app.exception
    assert Path(app.session_state["auto_protein_path"]).name == "thrombin.cif"
    assert Path(app.session_state["auto_complex_path"]).name == "hd22_ans.cif"
    assert app.session_state["manual_protein_path"] is None
    assert app.session_state["manual_residue_keys"] == ""
    next_button = next(button for button in app.button if button.label == "下一步 →")
    assert not next_button.disabled


def test_manual_inputs_survive_step_two_reruns_and_back_navigation():
    app = _app().run()
    app.radio[0].set_value("manual").run()

    protein_path = PROJECT_ROOT / "inference_data" / "thrombin.cif"
    app.session_state["manual_protein_path"] = str(protein_path)
    app.session_state["manual_selected_residue_labels"] = ["H:533 (SER)"]
    app.session_state["manual_residue_text_value"] = "H:534"
    app.session_state["manual_residue_keys"] = "H:533; H:534"
    app.session_state["design_wizard_step"] = 1

    app.run()
    app.run()  # The old widget-bound strategy was lost on this second rerun.

    assert not app.exception
    assert app.session_state["design_strategy"] == "manual"
    assert Path(app.session_state["manual_protein_path"]).name == "thrombin.cif"
    assert app.session_state["manual_residue_keys"] == "H:533; H:534"
    assert any("手動指定殘基 · thrombin.cif · H:533; H:534" in message.value for message in app.caption)

    app.session_state["design_wizard_step"] = 0
    app.run()
    assert not app.exception
    assert app.radio[0].value == "manual"
    assert app.multiselect[0].value == ["H:533 (SER)"]
    assert app.text_area[0].value == "H:534"
    assert app.session_state["manual_residue_keys"] == "H:533; H:534"


def test_automatic_files_survive_repeated_step_two_reruns():
    app = _app().run()
    app.session_state["auto_protein_path"] = str(
        PROJECT_ROOT / "inference_data" / "thrombin.cif"
    )
    app.session_state["auto_complex_path"] = str(
        PROJECT_ROOT / "inference_data" / "hd22_ans.cif"
    )
    app.session_state["design_wizard_step"] = 1

    app.run()
    app.run()

    assert not app.exception
    assert app.session_state["design_strategy"] == "complex"
    assert Path(app.session_state["auto_protein_path"]).name == "thrombin.cif"
    assert Path(app.session_state["auto_complex_path"]).name == "hd22_ans.cif"
    assert any(
        "參考複合體自動辨識 · thrombin.cif · hd22_ans.cif" in message.value
        for message in app.caption
    )
    visible_text = " ".join(
        element.value for element in [*app.markdown, *app.caption] if isinstance(element.value, str)
    )
    assert "可開發性軟性門檻" not in visible_text
    assert "GC 20–85%" not in visible_text
