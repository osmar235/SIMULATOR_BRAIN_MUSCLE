# Supplementary Methods

These specifications describe the implementations used to produce the archived results. They were transcribed from the executed source modules and protocols; no simulation or statistical analysis was repeated for this revision. Source-file hashes and locations are provided in the accompanying provenance inventory.

## S1. Parameters inherited from earlier development

The c216 profile was selected before the present source-recovery comparisons using discharge-rate and interspike-interval variability summaries from seven Cabral FDI development participants [@cabral2024filtering; @cabral2024data]. The development objective combined rate and variability, including variability conditional on rate, with equal participant/phase weighting. The selected profile retained the threshold endpoints and private-input RMS, changed threshold rank from linear to square-root spacing, and reduced the private-input correlation time. The correlation time is an effective fitted parameter, not a measured synaptic time constant. No human outcome from that development or subsequent evaluation is reported here.

EEG observation weights came from a separate earlier development procedure using WAY-EEG-GAL [@luciw2014grasp; @luciw2014data]. Participants P2 to P6 supplied the EEG-spectrum calibration; P1 was outside the fit, and P7 to P12 were withheld from that calibration. Withholding from this procedure did not imply historical unfamiliarity with those participants. Candidate observations combined the unchanged cortical proxy with independent background templates. The selected family used an aperiodic exponent of 1 and an alpha component centered at 10 Hz with spectral standard deviation 2 Hz. Component weights were fitted by nonnegative least squares to participant-balanced normalized EEG spectra over 2 to 95 Hz, excluding 47 to 53 Hz. Family selection used leave-one-participant-out log-spectral loss, followed by weight fitting across the five calibration participants. The previously specified EMG quality rules determined eligible segments, so an EEG-spectrum objective did not imply segment selection independent of EMG quality. These inherited choices were fixed before the synthetic evaluations described in this article.

| Component | Values used | Provenance and interpretation |
|---|---|---|
| M1 population transfer | Unit gain/maximum; thresholds -0.2836525106 and 2.0472978604 | Preserved population-model parameterization; no unique human M1 identification |
| M1 dynamics | Time constants 10/20 ms; weights 10/12/10/2; OU SD 0.15 and correlation 50 ms | Engineering population-source configuration, within the Wilson-Cowan modeling framework [@wilson1972populations] |
| PMRF dynamics | Time constants 22/15 ms; weights 7/10/9/2; biases -0.85/-1.0; independent OU SD 0.35/0.25, correlation 14 ms | Engineering source-role configuration; not identified reticulospinal neurons |
| Source projections | M1 requested mean/SD delay 6/1.5 ms; PMRF delays 7/10/13 ms with weights 0.25/0.50/0.25 | Fixed delay priors; projected source references, not scalp signals |
| V4 membrane | Resistance 10 megaohms; time constant 10 ms; rest/reset -75/-80 mV | Preserved adaptive LIF configuration |
| V4 adaptation | Refractory 18 ms; threshold increment 3 mV; adaptation decay 250 ms | Preserved effective discharge-generation parameters |
| Baseline thresholds/private input | Endpoints -55/-40 mV, linear rank; OU RMS 0.2, correlation 20 ms | Original profile |
| c216 thresholds/private input | Same endpoints, square-root rank; OU RMS 0.2, correlation 5 ms | Previously selected effective profile; no extra private-amplitude heterogeneity |
| Native tonic inputs | Baseline 2.0222794960174553; c216 2.4 | Model-drive units, not MVC |
| Benchmark external tonic inputs | V4 3.9272683629380705; c216 4.099447202166065; MyoGen external rate 380 Hz | Synthetic operating controls selected independently of evaluation-seed coherence |
| EEG relative power weights | Cortical 0.025469557504440594; aperiodic 0.8097954347838431; alpha 0.16473500771171637 | Earlier EEG-spectrum fit; transferred without fitting to the present records |
| EMG source and contact geometry | Specified in S3 | Prescribed physical observer; no subject-specific anatomical or amplitude calibration |

The native c216 tonic input and externally controlled benchmark input are distinct configurations. A fit at the native operating point does not validate the fully recruited benchmark operating point. Matching mean rates and recruitment across architectures did not match the full rate distributions, irregularity, synaptic filtering or effective input signal-to-noise ratios.

## S2. Adaptive LIF, private input and update order

At the integration timestep $\Delta t=0.0002$ s, each unit received

$$I_i(t)=1.5\times10^{-9}\,[T+\epsilon Tq(t)+x_i(t)]\;\mathrm{A},\qquad
\epsilon=0.05/2.0222794960174553,$$

where $T$ is the external tonic level, $q$ the common centered command and $x_i$ the private input. The native baseline branch retained the literal coefficient 0.05. Motor-unit thresholds were $\theta_{0i}=-0.055+0.015r_i^p$ V, with $r_i=i/71$ for $i=0,\ldots,71$, $p=1$ in the baseline and $p=0.5$ in c216.

The continuous subthreshold membrane equation was

$$\tau_m\dot V_i=-(V_i-V_{\mathrm{rest}})+R_m I_i.$$

The discrete implementation first relaxed the dynamic threshold,

$$\bar\theta_i[k]=\theta_{0i}+(\theta_i[k]-\theta_{0i})\exp(-\Delta t/0.25),$$

then tested whether the current membrane potential $V_i[k]$ exceeded $\bar\theta_i[k]$ outside the refractory interval. Spike detection preceded the Euler voltage update; the candidate voltage after that update was not used for the current step's spike decision. The candidate update was

$$V_i^*=V_i[k]+\frac{\Delta t}{0.01}\{-(V_i[k]+0.075)+10^7 I_i[k]\}.$$

During refractoriness or on a discharge, the next voltage was reset to -0.080 V. A discharge added 0.003 V to the relaxed threshold, while a nondischarging unit retained the relaxed threshold. Refractoriness lasted 90 integration samples. Initial voltages were the reset potential and initial thresholds were the unit baseline thresholds.

Private input was generated from independent standard-normal innovations using $a=\exp(-\Delta t/\tau_x)$ and $b=\sqrt{1-a^2}$, with recursion $z_i[k]=az_i[k-1]+b\eta_i[k]$. The initial raw value was the first innovation. Each full unit trajectory was centered and scaled to the specified RMS over the post-prehistory analyzed record. This finite-record rescaling was preserved; trajectories with the same seed but different total lengths were not assumed to be exact prefixes. Paired attenuation conditions reused their specified private trajectory, whereas zero-repeat conditions used a new private stream. MyoGen retained its native discharge implementation at the pinned commit rather than this LIF update.

## S3. Action-potential bank and spatial observation

All benchmark rasters used the same archived geometry-A bank, containing 72 unit event kernels at 5 kHz. Each unit kernel summed 12 representative finite-fiber contributions. This representative count was not assigned the meaning of a measured biological innervation ratio. Geometry was drawn once using the joint seed consisting of geometry seed 16065 and unit index. Unit centers were uniform over -12 to 12 mm in both transverse and endplate coordinates; central depths were uniform over 3 to 10 mm. Fiber offsets had normal SD 0.8 mm transversely and 1.0 mm along the endplate coordinate. Depth offsets had SD 0.5 mm with a 1.5-mm lower bound, and conduction velocities were uniform from 3 to 5 m/s. Geometry was fixed across conditions and profiles.

The prescribed travelling intracellular waveform, in volts, was

$$V_m(q)=-0.090+0.096z^3e^{-z}\,\mathbf{1}_{q>0},\qquad z=1000q,$$

where $q$ is distance in meters behind the action-potential front. This is a phenomenological waveform, not a solution of an excitable-membrane partial differential equation. Two symmetric finite branches extended 25 mm from the endplate, with spatial step 0.25 mm, intracellular conductivity 0.7 S/m and fiber radius 30 micrometers. Axial fluxes and outward membrane segment currents followed

$$F_j=-\sigma_i\pi r_f^2\frac{V_{m,j+1}-V_{m,j}}{\Delta s},\qquad
Q_j=F_{j-1}-F_j,$$

with zero axial flux at terminal boundaries. Thus, segment currents summed to zero within each branch, including terminal contributions. Kernel duration retained the prescribed 20-mm travelling tail after the semi-fiber exit.

Contact potentials used the quasistatic isotropic insulating half-space Green function $1/(2\pi\sigma_e d)$, summed over segment currents on both branches, with extracellular conductivity 0.25 S/m. Each circular contact was spatially averaged over equal-area quadrature nodes. The selected montage had 20-mm center-to-center spacing and 5-mm contact radius, corresponding to a 10-mm diameter. The bank used 8 radial rings and 32 angular nodes per disk; the archived construction also checked a 64-angular-node refinement. The bipolar waveform was contact 0 minus contact 1. The existing convergence checks were not repeated for this manuscript revision.

The interference signal before acquisition filtering was

$$e(t)=\sum_{i=1}^{72}(s_i*h_i)(t),$$

where $s_i$ is the binary discharge train and $h_i$ its stored event kernel. Convolution retained the full prehistory, followed by a fourth-order 180-Hz low-pass filter applied forward/backward at 5 kHz. One second of motor prehistory was removed before polyphase resampling to 1 kHz. The fourth-order Butterworth 5-to-180-Hz specification was then applied forward/backward, and its absolute value formed aggregate rectified EMG. Rectification preceded the later resampling to 500 Hz for observed-pair analyses. These geometry and conductivity values were fixed model assumptions; the outputs were not calibrated to human millivolts or a participant-specific FDI volume conductor.

## S4. Coherence, smoothing and band summaries

For Fourier coefficients $X_k(f),Y_k(f)$ from the retained Hann epochs, ordinary coherence was

$$C_F(f)=\frac{|\sum_k X_k^*(f)Y_k(f)|^2}{\sum_k|X_k(f)|^2\sum_k|Y_k(f)|^2}.$$

Epochs were demeaned before multiplication by the periodic Hann window. At 500 Hz, useful windows of 9, 18, 48 and 108 s used nonoverlapping one-second epochs; the 4.5-s window used epoch starts at 0, 1, 2, 3 and 3.5 s. All epochs had equal averaging weights. Frequency-bin coherence was averaged over the specified integer bins. The original source benchmark used the corresponding 1-kHz implementation and partial coherence after conditioning on the other source, rather than ordinary observed-pair coherence.

For wavelet coefficients $W_x(s,t)$ and $W_y(s,t)$, local coherence was

$$C_W(s,t)=\frac{|S[s^{-1}W_x(s,t)W_y^*(s,t)]|^2}
{S[s^{-1}|W_x(s,t)|^2]S[s^{-1}|W_y(s,t)|^2]}.$$

The original operator used Morlet parameter 6 and $dj=1/8$. Time smoothing was performed by Fourier multiplication with a Gaussian transfer function $\exp[-(s/\Delta t)^2\omega^2/2]$ at each scale, after inverse-scale weighting. Scale smoothing then used a normalized finite kernel constructed with $q=0.6/(2dj)$: fractional endpoint weights $q-\lfloor q\rfloor$, with $2\,\mathrm{round}(q)-1$ interior unit weights. With $dj=1/8$, the unnormalized kernel was [0.4, 1, 1, 1, 0.4]. FFT smoothing used the next power-of-two length; scale convolution retained the original support convention. Numerical local coherence was clipped to [0,1].

Scales covering the selected frequency bins and their smoothing/interpolation support were retained. One second was excluded at each buffered edge, and retained wavelet coefficients were checked against the cone of influence. Mean wavelet coherence first averaged over retained time points, linearly interpolated to the same integer-Hz bins as the Fourier band summary, and then averaged over those bins. Significant area instead counted the selected logarithmic scale nodes; it was not the same frequency weighting as the mean-coherence summary.

The area statistic for a selected scale set $B$ and local cut $c_s$ was

$$A_B=\frac{1}{N_t}\sum_t\sum_{s\in B}\mathbf{1}\{C_W(s,t)>c_s\}.$$

Its units were mean suprathreshold scale count. Only division by the number of selected scales made it an area fraction, as explicitly used in the smoothing diagnostics. For ordinary source/observed-pair calibration, $c_s$ was the per-scale 95th percentile of pooled retained pixels from the six ordered cross-pairs of three calibration seeds. Thresholds were specific to gain, modality, representation, band and duration; baseline cuts were reused for donors and zero-repeat conditions. The six cross-pairs shared components and did not form six independent calibration participants. Standardized method contrasts used each method's fixed baseline calibration SD; uncertainty in these calibration estimates was not propagated into the conditional evaluation intervals.

Ordinary wavelet routines were adapted from the author-supplied EMGSim `functions.py`, linked to the framework article and archived software [@pintoneto2027framework; @emgsim2026software]. The supplied file had internal version 3.3.0 despite its containing folder name 3.3.1. Its recorded hash and extracted-function identity are retained in the software provenance record. This attribution does not claim byte identity with an unspecified repository tag or with every file in the archived software release.

## S5. Tone calibration and smoothing variants

The tone calibration differed from independent-intention calibration in S4. Each map paired an ON source at the specified gain from one calibration seed with a target pool lacking the tone from a different calibration seed. Six ordered cross-pairs were formed from the three calibration seeds. Thus, two ON signals at the same frequency were not treated as an independence null. Gain-specific cuts were used for attenuation conditions, and baseline cuts for the sham and disconnected evaluation controls. Disconnection retained tonic activation and private noise but changed the target's marginal spectrum.

| Variant | Morlet parameter | Scale spacing | Time-smoothing factor | Scale width parameter | Exact tone node |
|---|---:|---:|---:|---:|---|
| Original | 6 | 1/8 | 1 | 0.6 | No |
| Dense grid | 6 | 1/24 | 1 | 0.6 | No |
| Centered grid | 6 | 1/8 | 1 | 0.6 | Yes |
| Time doubled | 6 | 1/8 | 2 | 0.6 | No |
| Half scale smoothing | 6 | 1/8 | 1 | 0.3 | No |
| No scale smoothing | 6 | 1/8 | 1 | 0 | No |
| Morlet 12 | 12 | 1/8 | 0.5 | 0.6 | No |

The time factor multiplied scale in the Gaussian smoother. Zero scale width replaced the scale kernel with a single unit weight. The centered grid changed the starting scale to include the imposed tone; densification changed node spacing without narrowing the kernel. The 20-Hz narrow area used [18.5,21.5) Hz and broad beta used [13,30) Hz; the corresponding 40-Hz areas used [38.5,41.5) Hz and [30,50) Hz. These modifications were chosen after the original discrepancies and retained as diagnostic extensions.

The supplied AR1 sensitivity implementation was distinct from the local-pixel calibration. It fitted Yule-Walker AR1 coefficients per actual pair, generated 30 independent surrogate pairs with zero initial state, no burn-in and no additional surrogate filtering, and formed the per-scale 95th percentile of surrogate temporal medians. Its fallback smoother used seven temporal samples and three scales at 1 kHz. The nested 300-pair short-window bank and fresh check pairs were completed before this revision. Thresholds on temporal medians were not interpreted as local-pixel 5% thresholds. The supplied script was not assumed to reproduce the exact historical execution of the author's human article.

## S6. Matched-resolution implementation

The final 20/40-Hz diagnostic used saved interference EMGs at 500 Hz. The Gaussian envelope was $w_G(t)=\exp[-t^2/(2\sigma^2)]$ with $\sigma=0.18806319519685974$ s and support extending to $\lceil6\sigma f_s\rceil$ samples on each side. The periodic 500-sample Hann window occupied lags -250 through 249. Each envelope was normalized by its discrete sum. ENBW was defined by $f_s\sum w_n^2/(\sum w_n)^2$ and was 1.5 Hz for both windows. The Gaussian choice followed Hann ENBW deterministically and was not fitted to outcome or calibration scores.

For useful duration $U$, epoch centers relative to the useful interval were 0.5, 1.5, and subsequent one-second centers, with a final 4.0-s center added for $U=4.5$ s. The stored buffered segment included the surrounding context required by the Gaussian support. Hann coefficients subtracted an epoch mean in the original implementation; the matched coefficient calculation centered the buffered signal globally. Their nonzero integer-Hz Hann coefficients agreed because the periodic window's constant contribution vanished at the evaluated bins, as confirmed by the archived parity checks. No such epoch-demeaning identity was assumed for an arbitrary frequency/window combination.

Both matched methods averaged complex cross-spectra and auto-spectra over these equally weighted centers before coherence normalization. There was no scale smoothing. Morlet parameters were $2\pi f\sigma$, giving 23.632718097643114 at 20 Hz and 47.26543619528623 at 40 Hz. This fixed-absolute-resolution bank changed the original constant-Q estimator. Gaussian-window Fourier coefficients and convolution with the same Morlet atom supplied an identity check expected by construction.

Saved window-response QC gave spectral power FWHM of 1.4405826611 Hz for Hann and 1.4091560482 Hz for Gaussian, and time-energy RMS of 0.1414482 and 0.13298076 s. Shapes therefore remained different. The maximum effective-average difference was approximately 0.0555%, at 4.5 s; the archived counts there were 4.945054945 and 4.942310208. The white-noise checks used 4,096 proper-complex pairs per duration and window Gram matrices. These existing checks characterize averaging and implementation, not physiological validity. Significant wavelet area was not recomputed under this matched bank.

## S7. EEG current observer and background normalization

The passive two-compartment observation mapped M1 excitatory activity to dendritic excitatory conductance and inhibitory activity to somatic inhibitory conductance:

$$C_s\dot V_s=g_{Ls}(E_L-V_s)+g_c(V_d-V_s)+g_I(E_I-V_s),$$
$$C_d\dot V_d=g_{Ld}(E_L-V_d)+g_c(V_s-V_d)+g_E(E_E-V_d).$$

Capacitances were 200 pF (soma) and 250 pF (dendrite); both leak conductances were 10 nS and coupling conductance was 15 nS. Leak, excitatory and inhibitory reversal potentials were -70, 0 and -80 mV. Conductances were $g_E=1+20E$ nS and $g_I=1+20I$ nS. Initial voltages were the steady-state solution at the initial conductances. Implicit Euler updates were applied at 1 kHz. The axial dipole proxy was $q_{ax}=g_c(V_d-V_s)d$, with separation $d=300$ micrometers.

These are exposed engineering parameters, not recovered human cellular properties. The dipole was mapped through the preserved scalar C3 common-average coefficient of the historical 19-channel forward observation. It was not multiplied by a fitted number of synchronized cells. Subsequent component normalization removed an interpretation in calibrated scalp microvolts; the observer was not an EEG inverse solution. No direct PMRF scalp generator was introduced.

Independent aperiodic and alpha backgrounds were generated with the specified spectral shapes and filtered with the same 1-to-100-Hz observation processing. The aperiodic shape had exponent 1, and the alpha shape was centered at 10 Hz with SD 2 Hz. The scalar source and backgrounds were normalized once using the sum of one-second Hann spectral power over 1 to 100 Hz during seconds 4 to 24, then mixed using the square roots of the inherited power weights. Attenuation did not trigger renormalization. Pure-tone probes replaced the source component with the imposed sinusoid while preserving the background convention; they were not new solutions of the two-compartment or population equations.

## S8. Inference, provenance and scope

The statistical-family registry and selected diagnostic figures follow these Methods. Historical families were preserved. Evaluation contrasts used the archived exact joint-sign procedure where specified, conditional on sign symmetry, and pointwise paired-seed bootstrap intervals. Code inspection confirmed a two-half signed-sum counting implementation; no permutation distribution was reexecuted for this manuscript revision. Seed rows, shared calibration components, pixels and nested windows were not interchangeable replication units.

The baseline and c216 source files, geometry bank, v0.3 manuscript and previous result archives remain unchanged. This document adds operational description and provenance, not new empirical validation, numerical convergence results, parameter fitting or force/MVC calibration.



## Statistical-family registry

| Stage | Correction family | Replication and scope |
|---|---|---|
| Controlled source benchmark | Holm18 per seed/condition/window | 12 paired seeds, 3 profiles x 2 sources x 3 readouts |
| Observer diagnostic | Holm24 per bank/seed/condition | 12 paired seeds, banks corrected separately |
| Source attenuation | Holm300 | 30 paired seeds; null-relative scores |
| Source raw-area/AR1 | Holm372 | 30 paired seeds; raw matched-area changes |
| Observed signal pairs | Holm1152 | 1080 core + 72 sensitivity tests; 30 paired seeds |
| Tones 10/15/20 Hz | Holm2808 | 2700 core + 108 focused AR1 comparisons |
| 40-Hz extension and 20-Hz diagnostic | Holm1300 | 900 core + 400 diagnostic tests |
| 40-Hz smoothing | Holm400 | 280 association/zero + 120 direct comparisons |
| Matched ENBW/averaging | Holm240 | Two methods x four outcomes x two frequencies x two scopes x five windows, plus direct contrasts |

These are recorded stage-specific families. They do not form one global 5% family. Bootstrap intervals are pointwise and conditional on selected parameters and calibration. The correction labels encode family size, not sample size.

## Historical parameter provenance note

The population dynamics follow the excitatory-inhibitory modeling framework of Wilson and Cowan, but the exact M1/PMRF weights, biases, noise constants and source delays are preserved engineering choices. A framework citation is not an empirical validation of those individual values. The V4 adaptive-unit update, threshold endpoints, refractory/adaptation constants and noise profiles are defined by the frozen implementation and selection lock. c216 changes threshold rank and private-noise correlation; it is not an independent architecture. MyoGen uses its pinned native implementation, with a common external command and observer for this benchmark. Physiological source identifiability, unique parameter identification and calibrated human units remain unestablished.

The operational equations and constants are specified in Supplementary Methods S1 to S8 and the integrated Methods. The master specification and c216 lock are protected by provenance/PROTECTED_INPUTS.json. Source paths and hashes of copied derived evidence are in provenance/EVIDENCE_FILES.json. No raw human recordings are included.

## Selected supplementary figures

These supplementary panels were rendered from the completed stages' saved derived results with English labels and captions. The plotting code changed presentation only; coherence, thresholds, confidence intervals and statistical tests were not recomputed.

### Supplementary Figure S1

![Supplementary Figure S1](../figures/supplement/S1_operating_controls.png)

Operating controls. The original operating points are retained as reference; the benchmark controls recruitment and mean rate while discharge variability remains different. Seed-level descriptives, not an additional inferential family.

### Supplementary Figure S2

![Supplementary Figure S2](../figures/supplement/S2_duration_PMRF.png)

PMRF detection across nested 20-, 50- and 110-second windows, 12 paired seeds per profile, with historic Holm18 corrections. Windows are not independent collections.

### Supplementary Figure S3

![Supplementary Figure S3](../figures/supplement/S3_observed_association.png)

Observed-pair association relative to unique independent-intention donors. The clean cortical proxy is secondary. All decisions belong to Holm1152.

### Supplementary Figure S4

![Supplementary Figure S4](../figures/supplement/S4_null_pixel_coverage.png)

Independent-donor local-pixel coverage. Gaussian-calibrated area spans all five windows; uniform and AR1 sensitivities are restricted to 9 seconds. Pixel coverage is distinct from cohort-level zero-repeat rejection.

### Supplementary Figure S5

![Supplementary Figure S5](../figures/supplement/S5_tone_association.png)

Focused 10-, 15- and 20-Hz association matrix. Target-tone removal retains tonic activation. Holm2808, with 30 seed rows per contrast. Rectification has rare Fourier associations but no detected small attenuation in this tone stage.

### Supplementary Figure S6

![Supplementary Figure S6](../figures/supplement/S6_tone_scope.png)

Broad and narrow target summaries in the original tone experiment, using its unchanged Holm2808 family. An off-tone broad-band change cannot establish detection at the tone frequency.

### Supplementary Figure S7

![Supplementary Figure S7](../figures/supplement/S7_20Hz_smoothing.png)

Descriptive spectra for seven analysis variants applied to the same 20-Hz records. No tests by frequency are represented by the curves. The tone lies inside the shaded range even when the original local coherence increase lies below it. Related diagnostic decisions belong to Holm1300.

### Supplementary Figure S8

![Supplementary Figure S8](../figures/supplement/S8_40Hz_smoothing.png)

The seven local-wavelet variants at 40 Hz did not recover positive association in the tested windows or scopes. Archived pointwise intervals and Holm400 decisions, with 30 paired seeds per contrast.

### Supplementary Figure S9

![Supplementary Figure S9](../figures/supplement/S9_matched_resolution.png)

Deterministic 1.5-Hz ENBW matching. Hann and Gaussian responses have different shapes; their spectral FWHM and temporal energy spreads are similar, not identical. This is a resolution control, not a fitted physiological parameter.

### Supplementary Figure S10

![Supplementary Figure S10](../figures/supplement/S10_matched_decisions.png)

Matched-estimator narrow-band association and smallest detected reduction. All decisions use the new Holm240 family. Historical Fourier values were reused, while the new correction family can change a decision relative to an earlier family.

### Supplementary Figure S11

![Supplementary Figure S11](../figures/supplement/S11_direct_methods.png)

Descriptive seed-level concordance and archived direct method effects at 108 seconds. Two narrow-band association differences survived Holm240; no attenuation-sensitivity advantage survived. Points across scopes are not new independent seed rows.

### Supplementary Figure S12

![Supplementary Figure S12](../figures/supplement/S12_averaging_controls.png)

Saved effective-average and white-noise checks for the matched estimators. The same-kernel Gaussian Fourier/Morlet identity is expected by construction and is not an independent biological validation.

## Software attribution and publication metadata

Author-supplied wavelet functions and the AR1 script are retained as methodological inputs. Their connection to the related EMG framework, DOI [10.1016/j.cmpb.2026.109657](https://doi.org/10.1016/j.cmpb.2026.109657), is documented in the reference verification report. The paper was available online on 25 September 2026 and is assigned to the January 2027 issue; the bibliography uses the issue year and records the online date explicitly. The supplied AR1 code is a sensitivity implementation and is not claimed to reproduce the exact execution in the human paper. The exact supplied-file provenance and the associated article/software citations are recorded; blanket licensing and publication of the new V4 release remain separate tasks.


## References

::: {#refs}
:::
