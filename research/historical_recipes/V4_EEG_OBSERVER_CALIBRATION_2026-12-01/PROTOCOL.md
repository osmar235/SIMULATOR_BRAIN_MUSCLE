# Calibration-only EEG observer experiment

Registered01Dec2026 before opening P2–P6 signal payloads. P1 development only;
P2–P6 calibration; P7–P12 evaluation signals forbidden in this stage. User article
DOI10.3389/fnins.2026.1874302 used all12 previously, so withheld here is not
"never seen". User-provided Second_dataset: three P1 files match official ZIP
exactly. Other local files will have hashes/format checks, not an unsupported
claim that complete public archive hashes were independently matched.

Preserve original M1/PMRF/CST/LIF/EMG/force sources and physical records.
Only a separate scalar C3 observation candidate changes. No dipole count or
microvolt gain will be fitted. Force remains experimental. No new LIF trials.

Reuse pilot channels(C3CAR32,FDI), event windows1s from liftOff+0.25 ending
beforeLEDOff-0.25, native-time interpolation and20–180Hz EMG,1–100Hz EEG.
Same prespecified flat-run>=5native-samples rejection; report counts and the
possibility of valid quantized/low-activity signals being removed. Verify every
WS crop against HS with exact packets/common export origin, no coherence-based
clock fitting. Raw and native-rate-rectified EMG remain separate.

Observer templates: unchanged primary source C3, independent white sensor
noise, independent aperiodic1/f^chi background(chi1/1.5/2/2.5), plus an independent
Gaussian spectral alpha/mu component(center10Hz,SD2Hz). Width/center are fixed
engineering hypotheses, not identified population constants. Colored/background
and sensor independence is an assumption, not a demonstrated neural mechanism.
Reference rationale: Donoghue etal2020 DOI10.1038/s41593-020-00744-x; this is
NOT an implementation or validation of specparam/FOOOF.

Models: O0 unchanged observer; W(source+white); B_chi(source+aperiodic+alpha);
BW_chi(source+aperiodic+alpha+white): total10families including O0. No grid expansion.
Generate8 independent30s template realizations per background component, filter
with same1–100Hz processing, use same20Hann1s windows4–24s, average PSD then
normalize1–100Hz. Unit-power templates define relative observed power fractions.

Fit ONLY EEG PSD: per participant, pooled EEG power normalized1–100Hz; equal
participant weight, pointwise median target then renormalize. Nonnegative least
squares with weights1/sqrt(targetPSD). Fit frequencies2–95Hz excluding47–53Hz
(line-noise region); do not invent physiological50Hz generator to fit mains.
Coefficients normalized to sum1. A zero source coefficient is allowed and must
be reported as inability to identify the motor contribution, not successful
validation of cortical transmission. At least one positive coefficient required.

Choose family by minimum mean leave-one-PARTICIPANT-out log-PSD squared loss
on the same frequency mask, fitting the other4. Fix ties by listed family order.
For this shape loss, normalize both spectra over the fit mask, so excluded mains
power is not reinterpreted as a physiological amplitude mismatch. Full1–100Hz
fractions remain descriptive and can include residual line contamination.
After selection, refit its weights on all5 and freeze selection/configuration
BEFORE calculating human EEG–EMG coherence. Human P1 not in fitting or scoring.
No EMG/coherence, event label decoding or held-out participant feature can
enter observer fitting/selection. Other fitted families are ablations, not
posthoc choices based on coherence agreement.

Then diagnose all calibration participants using the frozen observer: human
1000seeded20-trial subsamples per person, full counts separately; simulated
200independent background/sensor realizations on same frozen20physicalEMG
windows. Save scalarC3 relative-unit mixture, source/aperiodic/alpha/sensor
fractions, random seeds and distribution. It is not a multichannel head model
or a calibrated number of cells. No generated background may contain EMG.
Model Monte Carlo intervals are not human population confidence intervals.

Check numerical mixture/PSD, independent noise, gain invariance and nativeP1
processing parity if adapter changes. Verify original file hashes and the
reserved-path guard. Calibrated PSD plus better coherence does not close global
physiological HOLD; noise can dilute coupling without validating brain dynamics.
Do not open P7–P12 until a later evaluation stage with the configuration frozen.

## QC amendment before any calibration PSD/coherence fit

Extraction found P5 has12 accepted epochs and282 flat-run rejections. Keep the
same conservative rule and all5 participants for EEG PSD calibration, but mark
P5 N20 coherence as unavailable; show only its full-N12 diagnostic separately.
Do not duplicate trials, relax QC or substitute evaluation participants. The
initial >=20 extraction assertion was an inappropriate coupling of PSD eligibility
to the matched-count coherence diagnostic; require >0 for extraction instead.
