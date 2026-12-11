# Draft v0.4 to code and archived evidence

The article is copied unchanged under paper/. Its hashes are in
provenance/DRAFT_LINK.json. Evidence names below are installed package assets;
the complete inventory is available with `python -m brain_emg evidence`.

| Paper component | Code / specification | Saved evidence |
|---|---|---|
| M1/PMRF sources and delayed commands | `sources.py`, `_frozen/v4_m1.py`, `_frozen/v4_cst.py`, `_frozen/v4_c6_2_pmrf_neural_mass.py`; Supplement S1 | Native synthetic reference resources and figure inputs |
| Adaptive LIF and c216 | `simulation.py`, `_frozen/kernels.py`, `data/c216_selection.json`; Supplement S2 | Benchmark FEATURES / TRANSFER / KEY_RESULTS |
| Figure 1: source and observed signal chain | `sources.py`, `simulation.py`, `observer.py`; Supplement S3/S7 | `observed_figure_inputs.npz`; final PNG/SVG |
| Figure 2 and Table 1: controlled source detection | Native core plus historical benchmark/inference recipe | `benchmark_key.json`, `benchmark_TRANSFER.csv`, `benchmark_FEATURES.csv` |
| Figure 3: rectification order | Historical observer diagnostic; fixed bank; Supplement S3 | `observer_key.json`, `observer_summary.json`, `observer_TRANSFER.csv` |
| Figure 4 and Table 2: observed pair sensitivity/zero controls | Historical observed-pair scoring/inference; Supplement S4/S5/S8 | `observed_minimum.csv`, `observed_tests.csv`, `observed_figure_inputs.npz` |
| Figure 5 and Table 3: matched estimators | `matched.py`; historical matched engine/inference; Supplement S6 | `matching.json`, `matching_qc.json`, `matched_ledger.json`, `matched_tests.csv`, `matched_20_110.npz`, `matched_40_110.npz` |
| S1 to S12 panels | Saved final English artwork under paper/figures/supplement | Original stage identifiers/captions in `SUPPLEMENT_SELECTION.json` |
| Null and statistical definitions | Supplement S4 to S8 and research/stages protocols | Original corrected decision ledgers; no recalculation on installation |

Preserved correction families remain distinct: Holm18/24 in source/observer
work; Holm1152 in observed pairs; Holm2808, Holm1300 and Holm400 in successive
tone/smoothing diagnostics; Holm240 in the final matched control. Figure
captions retain their original denominators and pointwise-interval limits.
No installation checker pools those families, estimates new effects or
constructs a new global false-positive claim.

The ordinary wavelet API is not the custom fixed-resolution bank. Calibrated
area is not a portable fixed threshold. Historical inference recipes require
the original calibration/score inputs; see REPRODUCIBILITY.md before running.
Complete compact saved-score inputs for the Holm1152 and Holm240 replays are
included under research/replay_observed and research/replay_matched, with
file manifests. Their statistical code was not executed during packaging.
