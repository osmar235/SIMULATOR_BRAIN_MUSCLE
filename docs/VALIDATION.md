# Verification and scope of version 1.0.0

## Check an installation

Use an activated environment with the package installed. Start in the source directory to access the tests and replay scripts.

```sh
python -m pip check
python -m brain_emg verify
python -m unittest discover -s tests -v
python research/replay_observed/replay_results.py
python research/replay_matched/replay_results.py
```

- `verify` checks installed file hashes, retained license notices and environment metadata. Its report does not certify physiology.
- The tests check frozen operating points, reference discharges, EEG and paired EMG handling, calibration limits, spatial controls, event pooling and safe recording I/O. These tests include short simulations.
- The two replay scripts reconstruct 1,152 observed-pair tests and 240 matched-resolution tests from archived synthetic inputs. They verify exact probabilities and Holm adjustments. They do not regenerate the neural recordings.
- `requirements-tested-windows-py314.txt` records versions for the Windows reference installation. Other combinations allowed by the package metadata have not been verified here.

For the first recording with seed 65, expect the following approximate band-averaged Fourier coherence values on the reference installation. They describe one example. They have no inferential threshold.

| Pair | Interference | Full-wave rectification |
|---|---:|---:|
| EEG–EMG | 0.138122 | 0.055142 |
| EMG–EMG | 0.280521 | 0.050773 |

## What was checked against the original project

The independent installation was compared with selected original files during release preparation. Those working files are not required to use the library.

- With seed 65, the four operating points reproduced the discharge arrays and signed EMG from the original simulator on a three-second run.
- A 120 s benchmark recording reproduced both saved discharge rasters and both EMG representations for each muscle exactly on the reference machine. The maximum absolute EEG difference divided by the maximum absolute archived EEG amplitude was below 4 × 10⁻¹³.
- For that unattenuated recording, Fourier, mean local Morlet coherence and calibrated area were checked for both pairs, both representations, alpha and beta, and 4.5, 9, 18, 48 and 108 s. The maximum absolute difference relative to the largest absolute element of each three-score reference vector was below 2 × 10⁻¹³.
- Additional checks covered a task-locked trial, the 48 anatomy definitions, two spatial discharge settings, selected electrode configurations, summed rectified unit contributions and 16 tone scores at 20 Hz. They sample the protocols. They do not repeat the full study across all seeds.

## Evidence supplied with the library

`brain_emg.article_rows(name, **filters)` reads a table of strings. Filters match the exact CSV representation. These five files are synthetic inputs to manuscript v0.7.

| Name | Unit of information |
|---|---|
| `sources` | Source presence, readout, surrogate and partial coherence results |
| `archived_tests` | Individual observed-pair tests with multiplicity correction |
| `direction` | Counts and uncertainty by change, measurement and noise condition |
| `processing_summary` | Paired and mismatched estimates under alternative preprocessing |
| `trials` | Task decisions by event duration, number of trials, method and imposed change |

`python -m brain_emg article` reads the direction table. `python -m brain_emg results` retains the older matched-resolution summary. The [historical API](legacy_API.md) and the older files in `provenance/` refer to the releases they document. `provenance/calibration.json` identifies the source arrays for this version's empirical wavelet cutoffs. `provenance/article_inputs.json` identifies the five tables. The current installed-file manifest is `src/brain_emg/data/package_integrity.json`.

`research/historical_recipes` and `research/stages` preserve earlier research workflows. Some expect the original development layout, optional tools or external inputs. Use `examples/` for standalone workflows. Human validation data, the external comparator and a complete manuscript production environment are outside this software distribution.
