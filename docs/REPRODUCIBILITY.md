# Reproducibility levels

The public-facing candidate separates four operations.

| Operation | Provided route | Execution in this release check |
|---|---|---|
| Install and inspect frozen resources/configurations | `python -m brain_emg verify`, `configurations`, `results`, `evidence` | Yes |
| Inspect/copy archived evidence and original paper figures | Installed allowlisted assets; `paper/`; `export-evidence` | Yes, hash checks and file reads only |
| Recompute observed-pair or matched-control statistics from saved numerical records | Portable `research/replay_observed` and `research/replay_matched` bundles | Not run |
| Generate new signals or reproduce a complete campaign | Explicit simulator API/CLI; original campaign recipes and external comparator environment | Not run |

The wheel installs the simulator, parameter/bank resources and compact
synthetic evidence. The source archive additionally contains manuscript v0.4,
its main/supplementary artwork, source provenance, tests, documentation and
historical recipe files. These are different deliverables; `paper/` is not
installed into site-packages by the wheel.

## Frozen inputs

The unchanged v0.2 numerical core is the source-to-EMG implementation. The
new release adds package metadata, explicit configuration selection,
read-only evidence commands, physical/observer primitives and an isolated
matched-estimator adapter. New adapters do not select parameters using
evaluation data. All copies/extractions are traceable in SOURCE_PROVENANCE.
The original master, c216 selection lock, v0.2 package and v0.4 manuscript
are checked separately by the local release-build report.

## Historical recipes are not a turnkey campaign

research/historical_recipes preserves source used in the reported analyses.
It is outside the importable package. Some files import other original stage
modules, use sibling stage directories or require saved signal/coefficient
caches that are not included in this compact distribution. Merely copying
these files is not a claim that the complete original 30-seed campaign can be
regenerated from this archive alone. The supplied source hashes, protocols,
methods and result tables support auditing the reported procedure.

No command installed as part of this release automatically calls those
historical scripts. The original matched-stage replay script recalculates
240 tests from score caches; it is intentionally not used as an installation
check. Complete resimulation would also require obtaining MyoGen at the
recorded commit in its own NEURON environment and following its license.
No comparator dependencies are installed by the core package.

## Two portable saved-score replays

The source archive includes the original replay scripts and all their compact
numerical inputs for observed pairs (Holm1152) and the matched control
(Holm240). Their distribution manifests list the copied files and original
hashes; the original statistical function bodies and saved vectors are unchanged.
They do not need the project directory, raw human records or neural simulation.
For an explicitly requested statistical replay after installation:

```powershell
python -B research/replay_observed/replay_results.py
python -B research/replay_matched/replay_results.py
```

These commands **do calculate statistics**: they reconstruct effect vectors,
exact sign-test p-values and Holm corrections, and the observed-pair replay
also reconstructs AR1 thresholds from saved Monte Carlo medians. Neither
command was run in the current installation-only task. Providing them is
distinct from claiming a new verification of their numerical output here.
Full original-stage registrations and large neural/coefficient caches remain
separate from these compact replay bundles. Installation hashes verify the
copied inputs, not a rerun of the inferential conclusions.

## Interpretation

The paper compares two motor-pool architectures, with baseline/c216 profiles
within V4, using a common EMG observer. It does not rank all native capabilities
of MyoGen or NeuroMotion. The current candidate is sufficient for native V4
signal generation, explicit controlled V4 operating points, inspection of
archived paper evidence and access to the analysis implementations described
above. Complete campaign orchestration is a separately documented extension,
not a feature verified by installation.

No human record or old ADM/FDI dataset is required for these operations. Force,
individual MVC and whole-chain physiological/anatomical validation remain
outside the supported claims. The distinction between transmission and
observability remains the manuscript's central conclusion.
