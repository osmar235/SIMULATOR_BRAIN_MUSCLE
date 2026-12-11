# Installation and verification

The local release verification uses a newly created virtual environment with
`include-system-site-packages = false`. Dependencies are installed from the
separate local wheelhouse prepared for this check, not inherited through
system-site packages. The pinned scientific packages are NumPy 2.4.3, SciPy
1.17.1, Numba 0.65.1, llvmlite 0.47.0 and optional PyCWT 0.5.0b0.

The final installation report records actual Python/package versions, source
and wheel installation outcomes, `pip check`, installed module locations,
resource hashes, configuration checks, read-only CLI calls and export behavior.
Check that report for the observed status rather than treating this protocol
as a result. The Windows lock and local dependency manifest record the exact
resolved transitive versions. That lock is specific to the tested platform;
it is not a claim that identical wheels exist on all operating systems.

## Normal source installation

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[wavelet]"
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m brain_emg verify
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

Run verification/tests from a separate working directory when checking a
wheel installation. That avoids accidentally importing an editable source
tree. Installed imports must resolve to the new environment's site-packages.

The standard-library tests are engineering checks: frozen configuration
selection, installed-file checksums, resource availability, explicit invalid
input rejection and refusal to overwrite exported files. They must not call
the forward model, CWT/coherence, surrogate or inference functions.

## Version boundaries

This release tests installation on the recorded Windows/Python environment.
It does not newly verify numerical trajectory parity on another Python/CPU,
execute either native reference simulation, regenerate the physical bank,
recompute a Monte Carlo threshold or run the 30-seed campaign. Prior reference
verification belongs to the original v0.2 snapshot, whose hash is retained;
its results are not relabeled as new tests of this release.

No dependency environment or wheelhouse is part of the public source archive.
Build the wheel from source using a separate build environment or
`python -m pip wheel .`. Preserve the accompanying license/status notices.

## MIT revision rc2

The revision adds an installed-distribution license check: the new MIT LICENSE
and the two retained MIT notices must match their registered hashes. The
current suite contains eight engineering tests. The rc1 report is preserved
separately in provenance/RC1_INSTALLATION_REPORT.json as a historical record.
