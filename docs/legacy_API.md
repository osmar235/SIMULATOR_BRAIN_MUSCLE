# Historical API notes for 0.4.0rc2

These notes describe the earlier distribution and its verification scope. For the current interface and calibration options see [Protocols](PROTOCOLS.md).

The pre-existing functions `preset`, `generate_sources`, `simulate_motor_units`,
`synthesize_emg`, `simulate`, `partial_band_coherence`, `wavelet_coherence` and
`partial_wavelet_coherence` retain their implementation from v0.2. Source
hashes are recorded. The original v0.2 folder has not been changed.

## Operating configurations

`configuration(name)` returns a new dictionary, and
`simulate_configuration(name, seed=65, duration_s=30, condition="both")`
delegates to the unchanged simulation API. Names must be explicit:
`native_baseline`, `native_c216`, `benchmark_baseline`, `benchmark_c216`.
There is no implicit best profile and no `MVC` setting.

`condition` is `off`, `m1`, `pmrf` or `both`. The sources have a five-second
warm-up. The spike raster contains one second of motor prehistory; returned
EMG and source references have that second removed. EMG outputs are sampled
at 1 kHz and spikes at 5 kHz. The PMRF stream uses seed + 100. Native PMRF
is divided by the same M1 SD, without equalizing source power.

Source/OU normalization depends on total analyzed length. Regenerating shorter
records with the same seed does not guarantee an exact prefix of longer ones.
For nested analysis windows, retain the same long record and define the
analysis interior separately. A short generation example is not a detection test.

## One common command, independently noisy pools

For new exploratory code, a common command can be supplied to two calls of
`simulate_motor_units` with different private-noise seeds. Generate the source
once, rather than changing the source seed for the second pool. This generic
API example is not the exact historical EEG-EMG/EMG-EMG seed-stream recipe.
That recipe is recorded under research/historical_recipes and Supplementary
Methods. Do not claim archival parity from a different private seed convention.

## Physical and cortical observation

`brain_emg.physical` exposes the preserved `FiniteFiberConfig` and
`mu_source_contact_kernel`. Rebuilding a bank is opt-in numerical work;
installation checks only compare the archived A-bank hash. The representative
fiber count, disk radius and finite-fiber assumptions are specified in the
supplement. The API does not calibrate EMG to human mV.

`brain_emg.observer.two_compartment` exposes the original passive soma/dendrite
current mapping with literal parameter values and unchanged function body.
It is a hypothetical conductance-to-current observer, not a validated EEG
generator. No direct PMRF scalp generator or fitted cell count is supplied.
The full historical EEG mixture and its normalization/background procedure
are described in Supplementary Methods S7 and the original recipe; calling
the two-compartment primitive alone does not reproduce that complete mixture.

## Coherence

`brain_emg.comparison.fourier_band_coherence` is the retained generalized
ordinary/partial one-second Hann helper. Its interval must comprise at least
three complete epochs. It does not implement the final half-overlap of the
4.5-second historical condition. `partial_band_coherence` is the original
known-source benchmark statistic. Neither attaches significance automatically.

The wavelet APIs use the preserved ordinary-coherence functions and partial
spectral-matrix extension. The output has frequency, local coherence and a
cone-of-influence validity mask. `brain_emg.wavelet.band_summary` uses the
specified interior and interpolation convention. It is not calibrated area.
Installing PyCWT does not construct a null model or validate a threshold.

`brain_emg.matched.matched_band_coherence` exposes the archived fixed-resolution
20/40-Hz EMG-EMG diagnostic. It requires aligned 120-second 500-Hz records,
uses the original guard/slice and supported useful durations, and returns
Hann and Gaussian-Morlet summaries with no inference. Its core coefficient
and MSC functions are extracted unchanged; only the metadata loader is
isolated. This custom bank is distinct from the original local Morlet-6 CWT.
It was not executed in this release's installation-only verification.

Condition-specific calibrated area, AR1 nulls, sign tests and Holm families
remain in the historical research recipes and archived results. They are not
silently rerun by the installed package, and historical cutoffs are not
reusable universal thresholds for arbitrary records.

## Evidence inspection

`brain_emg.evidence.evidence_bytes(name)` reads an allowlisted asset and checks
its archived SHA256. `archived_summary()` reads the matched-stage JSON summary.
`export_evidence(destination)` checks all assets and writes a new directory;
it refuses to overwrite an existing directory. These operations are file
inspection/copy, not statistical reproduction.
