# Brain to EMG research simulator

**[0.4.0rc2 pre-release](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/tag/v0.4.0rc2)** · **MIT** · aligned with manuscript draft v0.4.

The simulator retains M1 and PMRF population sources, delayed descending
commands, a 72-unit adaptive LIF pool and a common physical surface-EMG
observer. Baseline and c216 are explicit frozen profiles. The paper asks when
known descending modulation becomes observable in discharges and EMG.
Force/MVC remains experimental.

## Install and inspect

Use a separate environment. From a clone of this repository:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[wavelet]"
.\.venv\Scripts\python.exe -m brain_emg verify
.\.venv\Scripts\python.exe -m brain_emg configurations
.\.venv\Scripts\python.exe -m brain_emg results
```

On macOS/Linux use `.venv/bin/python`. Alternatively, install the wheel from
the [release assets](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/tag/v0.4.0rc2). The optional `wavelet` extra supplies PyCWT.
The read-only commands above do not generate signals or recompute statistics.
The wheel and source distribution passed eight engineering tests each in an
isolated Windows x64/Python 3.14.3 environment. See
[installation details](docs/INSTALLATION.md) and the
[recorded report](docs/INSTALLATION_REPORT.json).

## Explicit configurations

| Configuration | Profile | Tonic model drive |
|---|---|---|
| `native_baseline` | baseline_v0571 | 2.0222794960174553 |
| `native_c216` | c216_research | 2.4 |
| `benchmark_baseline` | baseline_v0571 | 3.9272683629380705 |
| `benchmark_c216` | c216_research | 4.099447202166065 |

These drive values are not human MVC percentages. Selecting an external
operating point does not change the frozen neural parameters.

New signal generation is an explicit user action:

```python
from brain_emg import simulate_configuration
out = simulate_configuration("native_c216", seed=65, duration_s=30,
                             condition="both")
```

This example was not run for publication. It is a generation example, not
a coherence detection test. [API details](docs/API.md) distinguish the
original Morlet CWT, matched-resolution estimator and historical inference.

## Paper, evidence and reproduction

- [Main manuscript v0.4](paper/manuscript/MANUSCRIPT_v0_4.md).
- [Supplementary methods](paper/manuscript/SUPPLEMENT_v0_4.md).
- [Figure/table-to-evidence map](docs/PAPER_MAP.md).
- [Reproducibility levels and two saved-score replays](docs/REPRODUCIBILITY.md).
- [Publication and archive provenance](PUBLICATION.md).

The full HTML reading copies and exact sealed source snapshot are included
in the release ZIP. Compact synthetic evidence is installed with the package.
The two statistical replay bundles are provided but were not executed during
publication. Complete campaign orchestration still has the historical
environment/cache requirements documented in the repository.

Seeds are computational replicates, not participants. The model does not
establish anatomical source identification or whole-chain human physiological
validity. The benchmark uses a common V4 EMG observer for the compared pools;
it does not rank all native capabilities of the external simulators.

## License and citation

The new V4 components and synthetic derived assets use [MIT](LICENSE),
explicitly authorized by the author. Existing notices in [licenses/](licenses/)
are preserved. [Scope](LICENSE_STATUS.md) distinguishes code/synthetic assets,
dependencies, comparators and the separately copied manuscript text.

[CITATION.cff](CITATION.cff) identifies this versioned software repository.
The reused EMGSim sources retain their original citations in
[references.bib](references.bib) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
Their existing DOIs do not identify this new V4 release.
