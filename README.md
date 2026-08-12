# AptaGen-3D

AptaGen-3D is a structure-aware research platform for aptamer design. It combines protein–nucleic-acid interface analysis, sequence generation and ranking, explainability, and in-silico PK/ADMET checks in one reproducible Python project.

The repository contains both a local Streamlit exhibition interface and the research pipelines behind it. The default exhibition case uses a thrombin / HD22 complex and bundled structure-analysis tables, so the scientific story can be reviewed without downloading model checkpoints.

## Run the offline demo

Use Python 3.10 or newer. The lightweight dependency file is enough for the reference viewer and the PBPK/ADMET demonstration:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -r requirements-demo.txt
streamlit run app.py --server.port 8501
```

Open `http://127.0.0.1:8501/?demo=1`. On Windows, `run_ui.bat` performs the same launch with the active Conda/Python environment.

The demo provides:

- an interactive residue-level 3D view of the thrombin / HD22 reference complex;
- automatic interface-residue detection and geometry QC;
- six candidate structures linked to the stored SPR evidence table;
- sequence composition, developability gates, structure metrics, and XAI outputs;
- an optional paired PBPK/ADMET simulation that writes only to the ignored `results/` directory.

The reference case is an evidence browser, not a claim that a model checkpoint is present. Live sequence generation and docking require the local data and checkpoints described below.

## Full research environment

Install the complete training and structure-simulation stack with:

```powershell
python -m pip install -r requirements.txt
python -m pytest -q
```

The default test command collects the AptaGen-3D tests under `tests/`, `scripts/modeling/tests/`, `scripts/xai/tests/`, and `inference_data/apoe_structure_analysis/tests/`. The vendored `fpocket-master/tests/` suite is not part of this command because it requires the upstream native `bin/fpocket` executable.

## Project map

| Path | Role |
| --- | --- |
| `app.py` | Streamlit exhibition and live-analysis entry point |
| `ui/` | Pure presentation, structure parsing, charts, and scientific display contracts |
| `scripts/core/` | Experiment presets and shared structure utilities |
| `scripts/data_prep/` | Dataset construction, contact supervision, and hard-negative pipelines |
| `scripts/modeling/` | Configurations, datasets, models, trainers, inference, and tests |
| `scripts/xai/` and `XAI/` | Explainability pipelines and generated evidence reports |
| `admet/` | Deterministic whole-body PBPK/ADMET simulation and ranking |
| `sandbox/` | Experimental diffusion-generator prototype kept separate from production training code |
| `inference_data/` | Small structure fixtures and ApoE structural-analysis example |
| `paper/analysis/` | Compact analysis tables used by the exhibition case |
| `thesis_assets/` | Curated thesis figures, tables, and insertion snippets |

The experiment presets live in `scripts/core/experiment_settings.py`. They define data contracts, staged training semantics, checkpoints, and output locations rather than hiding them inside the UI.

## Cloud Demo

The repository is ready for Streamlit Community Cloud. Create an app from `app.py` on the pushed branch and select `requirements-demo.txt` in the deployment settings. The app URL can then be shared with `?demo=1` appended.

The full `requirements.txt` intentionally includes PyTorch Geometric, ESM, OpenMM, and training dependencies. It is appropriate for a research workstation, but the lightweight demo file keeps a public reference viewer fast to provision. Cloud runtimes do not contain the ignored `data/`, `checkpoints/`, or `results/` directories, so live checkpoint inference is disabled until those artifacts are mounted or supplied separately.

## Scientific scope

The interface separates structural evidence, learned scores, developability heuristics, and PBPK proxies. Predicted interface geometry, apparent Kd values, pLDDT/ipTM, XAI attributions, and simulated exposure are computational evidence; they are not substitutes for SPR, biochemical replication, pharmacology, or toxicity experiments. The generation pipeline therefore keeps length/GC/homopolymer gates and reports the relevant uncertainty and failure state instead of presenting a computational rank as biological validation.

## Repository boundaries

Large raw datasets, MSA files, checkpoints, generated results, temporary uploads, and local presentation exports remain ignored. The repository keeps source code, tests, compact reports, and the small deterministic fixtures needed for the public demo. Store model/data artifacts in a release, object store, or mounted research workspace and record their paths in the experiment configuration.

## License

See [LICENSE](LICENSE). The bundled `fpocket-master` component retains its upstream licensing and notices.
