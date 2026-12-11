# Seven smoothing/resolution tests at40 Hz —6 December2026

## Scope and preservation
Reuse only saved synthetic EMG40 Hz recordings from V4_WAVELET20_GAMMA40_2026-12-06 and the same OFF recordings from V4_PURE_TONES_2026-12-05. No neural forward simulations, human records, candidate fitting or promotion. Preserve baseline,c216,all prior stages,archives and drafts by hashes. This is an exploratory analysis of an external known probe, not intrinsic gamma or human validation.

## Same diagnostic as20 Hz
EMG–EMG interference/interference,30 evaluation seeds and CAL801/802/803 unchanged. Buffered windows6.5/11/20/50/110s begin4s into saved120s records; trim1s per side for4.5/9/18/48/108s. The EMG observer remains5–180Hz. No new filtering, rectification, signal gain or noise adjustments.

Seven exact variants of the20 Hz diagnostic:
legacy Morlet6,dj1/8,time factor1,scale parameter.6;
dense_grid dj1/24 with same smoother convention;
centered_grid change s0 to put40 Hz exactly on a node;
time_x2 double temporal Gaussian SD;
scale_half change scale parameter.6 to.3;
scale_none identity across scales, temporal smoothing retained;
morlet12 Morlet12,dj1/8,time factor.5,scale parameter.6 (custom estimator with approximately matched temporal-smoothing SD, not standard Morlet6 significance constants).
Grade densification changes discrete kernel rounding as before; not an isolated change of interpolation. No result-dependent variant selection.

Focused mean bins39/40/41Hz,focused area[38.5,41.5)Hz. Broad mean30..49Hz,broad area[30,50). Interpolation and smoothing support retained independently of summary bounds; diagnostic curves span approximately20..90Hz. Mean and fraction of selected-scale pixels above calibrated thresholds are the two metrics. Fraction rather than scale count permits comparison across dj. Same-frequency stable-tone pairs are not used as a null.

Each variant/window uses the same six CAL cross-pairs: left poolB with40 Hz, right poolA without tone, different CAL seeds. Localpixel95 per-scale cuts are recalculated in CAL only; sham uses the baseline cut. ON contains40 Hz in both pools with independent private noise; disconnected holds leftON fixed and replaces targetA with savedA_OFF; independent-private-noise repeat at unchanged input gives zero-change control. BothOFF is descriptive only. Saved20 Hz outcomes are context, not a new combined significance family.

## Inference
Exactly400 tests:7variants x5windows x2scopes x2metrics x2outcomes(positive ON-disconnected association and two-sided base-sham)=280;6nonlegacy x5windows x2scopes x2metrics two-sided paired changes in association versus legacy=120. One NEW Holm400 family alpha.05. Earlier Holm1300/2808 and all their files remain unchanged; no claim of global5% error across historical stages. Exact2^30 sign enumeration conditional on joint symmetry of30 seed rows;5000paired bootstrap intervals are pointwise and conditional on the small CAL set. No new attenuation or AR1 Monte Carlo tests; no inference by frequency pixel or diagnostic-peak bin. A significant versus nonsignificant result alone is not a direct estimator comparison.

## Verification and delivery
Before evaluation: freeze protocol/code/input hashes, CAL-only reconstruction of legacy focused/broad thresholds at9s, verify CWT frequency labels and actual versus analytic response to pure40 Hz for all seven variants. Reuse legacy equality checks across every evaluation window; new legacy mean/fraction must reproduce saved original40 Hz scores within1e-11 after converting original scale count to fraction. Rebuild all400 vectors and exact p-values independently; verify Holm using statsmodels; reconstruct CAL cuts in all seven variants at9s; check manifest and input hashes. Save curves/thresholds/scores,analytical passbands,all tests and small portable replay. Inspect scientific PNG/SVG figures and reproduce them from extracted results. Full neural source records stay in original stages. Update checkpoint/addendum pointers while preserving draft and c216. No assumption that greater coherence recovers correct peak frequency; report peak descriptively separately from transmission detection.
