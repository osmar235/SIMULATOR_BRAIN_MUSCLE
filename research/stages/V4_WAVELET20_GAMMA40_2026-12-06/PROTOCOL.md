# Wavelet20 diagnostic and 40 Hz extension; 6 December 2026

## Preservation and scope
Read-only reuse of saved 20 Hz signals and OFF targets from V4_PURE_TONES_2026-12-05. No neural simulation of 20 Hz, no human records or reserved participants, no fit or promotion of c216. The prior tone stage, all earlier baseline/c216 files and drafts are immutable. New results live here. Prior state is hash-locked before computation.

## 40 Hz addition
Same 30 evaluation seeds and three CAL801-803, exact inherited kernels and 72-unit c216 motor pool, tonic level, independent private noise streams, phases, 6 ms delay, MUAP bank, EMG 5-180 Hz filtering, 120-second records, EEG B_1 coefficients and saved backgrounds. External RMS1 probe at40 Hz replaces the descending command, as in the prior pure-tone experiment; this is not a new intrinsic M1/PMRF rhythm or physiological gamma validation. Gains1/.975/.95 and independent-noise zero-change repeats. Reuse66 saved OFF pool records, generating only258 new neural conditions (18 CAL and240 evaluation). No compensation of firing/recruitment/output. EEG is never rectified.

Useful windows4.5/9/18/48/108 seconds, buffered from4 seconds exactly as before. EEG_EMG, EMG_EMG and secondary clean-probe_EMG; clean source only focused. Main methods Fourier/Hann1s, Gaussian Morlet6/dj1/8 mean and CAL-pixel95 area unchanged. Broad low-gamma is [30,50) Hz (integer bins30..49), focused bins39,40,41 and area[38.5,41.5). CAL: six cross-pairs with no-tone targets, separate by condition/readout/scope/window; sham/disconnection reuse baseline thresholds. Same-frequency cyclic phase pairs descriptive only, never a null. No new AR1 Monte Carlo is requested or included here. Core50 cells x18 tests =900 vectors, same three main methods and reductions as before.

## 20 Hz diagnostic: analysis-only, exploratory
Use EMG interference from the saved paired pools. Both scopes: focused19/20/21 Hz with area[18.5,21.5), broad13..29 with area[13,30). Same five windows. Seven predefined analysis variants, not candidate model changes:
1. legacy: Morlet6,dj1/8,scale width parameter.6,time factor1.
2. dense_grid: dj1/24, other settings identical; this densifies sampling, not intrinsic frequency bandwidth.
3. centered_grid: Morlet6,dj1/8 with s0 chosen to make20 Hz an exact node; identical smoother conventions.
4. time_x2: double time-smoothing SD, same scale smoothing and CWT.
5. scale_half: scale-width parameter.3 instead of.6, same temporal filter/CWT.
6. scale_none: identity scale smoothing; temporal smoothing retained (never unsmoothed unit coherence).
7. morlet12: Morlet12,dj1/8,scale parameter.6, half time factor (approximately matches absolute temporal smoothing at a given frequency while narrowing the intrinsic wavelet bandwidth). It is a custom diagnostic estimator, not the standard Morlet6 significance formula; calibrate with CAL, no analytic significance constants.

Each variant gets its own six CAL ON-source/OFF-target cross-pair localpixel95 thresholds. Same CAL seeds, no threshold tuning against evaluation, sham uses baseline cut. Scores: wavelet mean interpolated at the same integer-Hz bins and area fraction of selected scales above cut; use fraction for cross-resolution comparability. Save each original grid/scale count and reconstruct previous legacy area via multiplication by scale count. Store time-averaged per-scale coherence and auto powers for baseline, disconnected and complete-OFF pairs; no per-pixel inferential tests. Save frequency filter responses at20 and adjacent frequencies for a mechanism audit.

For7 variants x5 windows x2 scopes x2 metrics: association ON-disconnected one-sided and zero-change base-sham two-sided =280 vectors. Six variant-vs-legacy paired differences of association contrast x5 windows x2 scopes x2 metrics =120 two-sided direct vectors, in raw common metric units. No direct method ranking from differing significance alone. Diagnostic400 + gamma900 = ONE new Holm1300 family,alpha.05; previous2808 p-values remain unchanged, no global claim across historic families. Exact2^30 sign enumeration conditional on joint symmetry of30 seed rows;5000 paired bootstrap pointwise intervals conditional on only3 CAL seeds. Nested windows and cross-pairs do not increase N. Exploratory diagnosis prompted by the prior result; no independent confirmatory claim.

## Checks and deliverables
Before evaluation: syntax, probe purity/RMS/gain/delay and stream parity; legacy-grid/smoother and CAL thresholds must reproduce prior saved narrow/broad scores within1e-11. Save code/input hashes. Afterward: independently reconstruct all1300 tests and Holm with statsmodels, rebuild CAL cuts, check complete neural output hashes and bitwise replay a CAL40 Hz record. Inspect figures, package statistical replay with saved scores and recipes; full synthetic records retained locally. Record null rejections before/after correction, actual rates/recruitment and limitations. Update project checkpoint and addendum pointers without rewriting draft or protected models.
