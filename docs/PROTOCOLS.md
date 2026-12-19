# Recording protocols and reference signals

The software version and the manuscript revision have separate numbers. This guide links the callable simulator to the scientific questions in draft 0.7. Repeating a single seed checks a trajectory. It cannot reproduce a group statistic.

## 1. What reaches the motor units?

`generate_sources(seed, duration_s)` returns excitatory and inhibitory population activity, a delayed cortical projection and a delayed PMRF projection. The PMRF reference is unweighted. The command adds half this reference to the standardized M1 projection. Model signals are available with and without each descending projection. No PMRF term goes directly to the scalp. In `record(condition="off")` the muscle receives tonic drive and private noise, and the cortical observation remains available. An intervention in gain acts on projected activity downstream of the population equations.

| Operating point | Profile | Tonic input |
|---|---|---:|
| native_baseline | baseline_v0571 | 2.0222794960174553 |
| native_c216 | c216_research | 2.4 |
| benchmark_baseline | baseline_v0571 | 3.9272683629380705 |
| benchmark_c216 | c216_research | 4.099447202166065 |

`record` defaults to benchmark_c216. `simulate_configuration` requires an explicit name and retains the original API. The last two inputs alter tonic drive while preserving the profile. They are dimensionless operating controls. These values do not give human MVC or muscle force.

```python
import brain_emg as sim
x = sim.record(seed=65, duration_s=120, muscles=1)
sp = sim.raster(x)
units = sim.unit_statistics(sp)
signals = sim.contributions(sp)
for name in ("interference", "rectified", "sum_rectified"):
    print(name, sim.partial_band_coherence(
        x["pmrf_ref_1k"], x["m1_ref_1k"], signals[name],
        band_hz=(5, 10), start_s=4, seconds=110))
```

For the M1 analysis exchange the two references and use inclusive bins 15 to 30 Hz. The full source test used its own surrogates and Holm family. The function above returns partial coherence, without an inferential decision. See `article_rows("sources")` for archived rejection data. The original discharge generator and fixed surface bank are available here. MyoGen remains an external comparator.

Unit statistics use the full analyzed record, rates in Hz, one cumulative count per millisecond and sample CV of intervals as a fraction. A unit with fewer than five intervals has undefined CV. The count of active units uses at least one discharge. Match the paper window before comparing to a protocol-specific rate. The sum of absolute contributions in Fig. 3 needs all filtered unit waveforms. A single bipolar EMG only permits the absolute value of their sum. Decomposition can provide a subset of discharge times.

## 2. What is observable at the electrodes?

`record` returns a dictionary. `save_recording` preserves metadata inside a compressed NumPy archive readable with `load_recording`. Time starts after motor prehistory. Use `np.arange(len(signal))/sampling_rate` for any individual waveform.

| Key | Rate | Interpretation |
|---|---:|---|
| time_s, eeg_500 | 500 Hz | seconds and signed C3 common-average projection with background |
| cortical_500, background_500 | 500 Hz | normalized source before weighting and additive background after weighting |
| m1_e_1k, m1_i_1k, pmrf_e_1k, pmrf_i_1k | 1 kHz | latent population states |
| m1_ref_1k, pmrf_ref_1k | 1 kHz | source references before any gain intervention |
| A_command_5k, B_command_5k | 5 kHz | delivered shared modulation before tonic and private drive |
| A_spikes_5k, B_spikes_5k | 5 kHz | 72 rows per muscle, prehistory removed |
| A_history_5k, B_history_5k | 5 kHz | separate one-second prehistory, restored by `raster` |
| A_interference_1k, A_rectified_1k | 1 kHz | physical bank, 5 to 180 Hz filtering before absolute value |
| A_interference_500, A_rectified_500 | 500 Hz | each representation resampled separately for pairing |

Muscle B follows the same conventions. `keep_spikes=False` omits raster and history. The signed scalp channel includes a passive two-compartment M1 projection filtered at 1 to 100 Hz, aperiodic activity and alpha background. Original power weights are stored in `data/scalp.json`. The normalization window is seconds 4 through 24. Short examples use available complete epochs and have no paper calibration. `background_scale` multiplies the amplitude of both background components. It is not a decibel value.

`pair(x,"EEG_EMG","rectified")` yields signed EEG and rectified A. `pair(x,"EMG_EMG","rectified")` yields rectified B and rectified A. Use `"interference"` for the signed EMGs. Resampling after rectification can introduce small negative excursions. `donor=other` replaces EEG or B only. Supply an independent command to examine a mismatch control. The two pools use independent private innovations and identical motor unit potentials for continuous recordings.

### Electrode placement and waveform controls

`contributions(sp,bank="identical")` substitutes the waveform of unit 0. `bank="scaled"` adjusts its norm for each unit. `invert` accepts zero-based unit indices. `retain_units=True` exposes the 72 filtered signals. The returned cancellation index is one minus the ratio of the integrated absolute sum to the integrated sum of absolute contributions.

For Fig. 4, `spatial_pool(index=0, family="gain", compensation=.72)` generates the second 30 s realization for one anatomy. `family="adapt"` selects the alternative threshold jump. The 48 indices run from 0 to 47. The two matched spatial settings are distinct controls on drive, noise or adaptation. They do not overwrite either frozen configuration. Compensation is the fraction of the threshold difference offset in the drive. Values 0, .36 and .72 allow sensitivity checks.

`spatial_scores` uses seconds 7 through 23 and the excitatory M1 activity filtered to 1 to 100 Hz as reference. It averages bins 15 through 30 inclusive. Positive G favors interference. Test offsets 0, ±4, ±8 and ±12 mm separately. For the common 16 mm pair, the midpoint moves relative to the mean endplate. Individual and mixed arrangements are virtual controls. `electrode_bank` generates 72 finite-fiber potentials with 12 fibers per unit, two 3 mm disk contacts and two propagation directions. `surface` accepts a supplied 72 by 96 matrix sampled at 5 kHz. Contributions are filtered at 10 to 500 and 5 to 180 Hz and sampled at 1 kHz. The phase alignment and amplitude cancellation indices describe different properties.

### Sinusoids and location

`tone_pair` follows the separate 130 s motor protocol for Supplementary Fig. 11. It returns an interior 108 s with A and B recorded at 1 kHz and a synthetic scalp sinusoid in background at 500 Hz. The target is present in the EEG by design. A and B have separate FDI-like anatomies and delays of 6 and 9 ms. B receives 90% of the input. Frequency is 10, 20 or 40 Hz. `tone_scores` uses the same frequency and its two neighboring bins, with 9, 18, 48 or 108 s. Specify `spacing_mm=8` or 16 and `offset_mm=-8`, 0 or 8. For an EEG contrast subtract `condition="remove_A"` from actual. For an intermuscular contrast retain A and subtract `"remove_B"`. Independent-noise controls use `"independent_A"` or `"independent_B"`.

`center="estimated"` reads the saved propagation estimates from independent contractions, indexed by anatomy and family. To locate a center on a new acquisition use `brain_emg.locator.pick(y, pitch)` for 13 ordered monopolar channels sampled at 2048 Hz, pitch 4 or 8 mm, with missing channels as NaN. Check eligibility and full contact coverage before using the zero-based line. The localizer does not use coherence. For a supplied conductor pass `templates={"A": hA, "B": hB}`, 72 by 13 by samples at 5 kHz and `template_zero` as its alignment index. Estimated centers then remain those of the original isotropic recordings, a shared-location control. No external solver is invoked.

A simpler fixed-bank tone is available with `record(tone_hz=15)`, also accepting 10, 20 and 40. This replaces the population command with a sine and allows manual delays, amplitude and second gain. It omits latent population arrays and has no archived area calibration.

## 3. How reliably can a change be followed?

The continuous experiment uses 120 s. `gain=.95` reduces amplitude by 5% in the chosen band. The command and the clean cortical contribution both change with `target="joint"`. Exploratory targets are `"motor"` and `"scalp"`. Alpha covers [5,13), beta [13,30) and exploratory low gamma [30,50) Hz. No RMS correction follows. `event=(15,5)` confines the change to seconds 15 to 20 with 50 ms ramps. These boundaries refer to recording time and exclude prehistory.

- `fourier` uses 1 s demeaned periodic Hann epochs. Its tuple upper bound is exclusive. The 4.5 s design overlaps the last epoch by 0.5 s.
- `compare` adds local Morlet coherence with parameter 6, eight scales per octave, scale-dependent time smoothing and a five-point scale kernel. It requires one second of recording on each side. Mean local coherence uses interpolation to the same integer frequencies.
- `calibration="required"` rejects unsupported designs. Automatic area uses stored scale-specific 95th percentiles from six mismatched pairs of three calibration realizations for each compatible arm, representation, duration, gain and band. The 120 s continuous design starts at 5 s and uses 4.5, 9, 18, 48 or 108 s, alpha or beta, gain 1, .975 or .95. Area is the mean count of scales above cutoff. Area fraction divides by the number of selected scales. These local thresholds do not give a p-value for a condition difference. The 1,152-test Holm family and alternative AR1 analysis are archived separately.
- `processing` compares signed EEG with or without a further 13 to 30 Hz filter. It also gives zero-lag Pearson correlations between beta envelopes of both signals, using Hilbert magnitude or RMS over 250 ms. These correlations address amplitude covariation.
- `attenuation` returns original minus attenuated Fourier scores for the same noise and for fresh noise in the unattenuated recording. Positive values describe direction alone. `noise_grid` crosses up to four private motor inputs and four EEG backgrounds for one root and gain. Hold row or column fixed when comparing noise sources.
- `trial` uses the task-specific child seed, input and background streams. `task_scores` accumulates cross-spectra and powers before normalization across trials. Hann and fixed Morlet use 1.5 Hz equivalent noise bandwidth. Morlet 6 has frequency-dependent bandwidth. All three use 50 ms spacing. Local mean and area fraction are averaged per trial. The latter uses fixed unattenuated 108 s EEG–EMG calibration. Intervals are 8–10 vs 15–17 or 5–10 vs 15–20 s. Only EEG with interference A was studied.
- `task_series` accepts one root and 1 to 40 independent trials. For counts 1, 5, 10, 20 or 40 it also reports the original decision cutoffs outside the 12 calibration roots. A correct sign may be inconclusive. The first n trials are one subset. The smaller-n manuscript estimates averaged 512 nested selections. The 18 evaluation roots and the two directions must remain paired.

One simulated realization is not an independent human observation. Neither coherence pair identifies a descending pathway in people. Force calibration, clinical predictions and recommendations about minimum recording duration are outside the evidence provided here.
