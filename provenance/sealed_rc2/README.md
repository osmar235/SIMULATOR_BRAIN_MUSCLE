# Brain to EMG research simulator, 0.4.0rc2

A locally verified release candidate aligned with manuscript draft v0.4. The
simulator retains M1 and PMRF population sources, delayed descending commands,
a 72-unit adaptive LIF pool, and a common physical surface-EMG observer.
Baseline and c216 are separate frozen profiles. Source transmission and
observability are the evaluated question; force/MVC remains experimental.

**Publication status:** this folder has not been uploaded to GitHub or PyPI.
The new V4 components and synthetic derived assets use MIT, explicitly
authorized by the author; existing component notices are preserved. See
[LICENSE](LICENSE) and [scope](LICENSE_STATUS.md). No new accession, DOI,
public upload or complete physiological validation is claimed.

## Install

Use a separate Python environment. The installation checked for this candidate
used Windows x64 and Python 3.14.3, without system-site packages. Other Python
versions satisfying the metadata have not been tested in this release check.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[wavelet]"
.\.venv\Scripts\python.exe -m brain_emg verify
.\.venv\Scripts\python.exe -m brain_emg configurations
.\.venv\Scripts\python.exe -m brain_emg results
```

On macOS/Linux use `.venv/bin/python`. The optional `wavelet` extra installs
PyCWT 0.5.0b0. Core simulation does not require PyCWT. Tested dependency locks,
installation details and limitations are in [docs/INSTALLATION.md](docs/INSTALLATION.md).

The `verify`, `configurations`, `evidence`, `results` and `export-evidence`
commands do not simulate, filter signals, generate surrogates or calculate
new p-values. `results` reads an archived summary. It is distinct from a
statistical replay. No simulation runs during import or installation.

## Choose the operating point explicitly

| Configuration | Frozen profile | Tonic drive | Purpose |
|---|---|---|---|
| `native_baseline` | `baseline_v0571` | 2.0222794960174553 | Native reference |
| `native_c216` | `c216_research` | 2.4 | Native candidate |
| `benchmark_baseline` | `baseline_v0571` | 3.9272683629380705 | External operating control |
| `benchmark_c216` | `c216_research` | 4.099447202166065 | External operating control |

These are model-drive units, not human MVC. The external control selects an
input without changing the frozen threshold/noise profile. It does not match
all discharge-rate distributions or ISI variability between architectures.

New simulations are explicit opt-in work for users of the package:

```python
from brain_emg import simulate_configuration

out = simulate_configuration("native_c216", seed=65, duration_s=30,
                             condition="both")
# out["interference"] and out["rectified"]: 1 kHz, uncalibrated amplitude
# out["spikes"]: 5 kHz, including one second of motor prehistory
```

The equivalent command is:

```powershell
python -m brain_emg simulate --configuration native_c216 --seed 65 --duration 30 --condition both --output example.npz
```

This command was **not executed in the present installation check**. The
unchanged core had prior reference verification; this release verifies
packaging and installation without a new scientific campaign. Source
normalization uses the analyzed duration, so same-seed runs with different
durations must not be assumed to be exact prefixes. See [docs/API.md](docs/API.md).

## Paper and archived evidence

- [Main manuscript v0.4](paper/manuscript/MANUSCRIPT_v0_4.html).
- [Supplementary Methods and figures](paper/manuscript/SUPPLEMENT_v0_4.html).
- [Figure/table-to-evidence map](docs/PAPER_MAP.md).
- [Reproducibility levels and historical recipes](docs/REPRODUCIBILITY.md).
- [Public-distribution checklist](docs/PUBLICATION_CHECKLIST.md).

To inspect the included evidence without computing analyses:

```powershell
python -m brain_emg evidence
python -m brain_emg export-evidence archived_results
```

The package includes synthetic derived results and a small set of historical
reference records. It contains no human recording, participant-level fitting
summary, old ADM/FDI dataset, virtual environment or MyoGen/NeuroMotion source.
The historical scripts are supplied for transparency, with explicit original
workspace dependencies. A full 30-seed resimulation is not silently presented
as a portable installation test or automatically run.

## Analysis APIs and interpretation

The ordinary/partial Morlet functions adapted from the author-supplied EMGSim
core remain available. They return coherence maps and cone-of-influence masks,
without automatic p-values. Fourier and fixed-resolution matched controls
have separate implementations; original Morlet-6 CWT and matched Gaussian
estimators must not be conflated. Area thresholds are condition/procedure
specific; published cutoffs are not universal significance thresholds for new data.

MyoGen72 results concern one pinned comparator with the **same V4 EMG observer**.
NeuroMotion is contextual literature, not a numerically benchmarked third
architecture. Seeds are computational replicates, not participants. A missing
coherence peak is not evidence that no descending modulation was transmitted.

## Attribution

See [CITATION.cff](CITATION.cff), [references.bib](references.bib) and
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The reused EMGSim framework
article has DOI [10.1016/j.cmpb.2026.109657](https://doi.org/10.1016/j.cmpb.2026.109657),
online 25 September 2026 and assigned to the January 2027 issue. The associated
software is [10.5281/zenodo.19703513](https://doi.org/10.5281/zenodo.19703513).
That existing DOI does not identify this new V4 release.
