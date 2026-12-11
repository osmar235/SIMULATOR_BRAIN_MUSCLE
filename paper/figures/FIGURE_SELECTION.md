# Seleção de figuras do draft v0.4

Cinco figuras principais em inglês, redesenhadas exclusivamente a partir dos derivados salvos. PNG 300 dpi e SVG. Não foram recalculados testes, intervalos ou simulações.

## Figura 1: Controlled sources and observed signals

![Figura 1](main/Figure1_architecture_signals.png)

The upper diagram summarizes the observed-pair experiment. M1 and PMRF population outputs supply the descending command; the scalp observation is an M1 current mapping plus independent backgrounds, without a direct PMRF generator. A fixed native-source baseline example (seed 65, seconds 4 to 9) shows the common command, weighted cortical component, observed EEG, and interference and aggregate-rectified EMG from two equally parameterized pools with independent private noise. These are not the later pure-tone probes. EMG amplitudes are uncalibrated observer units; rectification precedes resampling.

## Figura 2: Known-source detection under operating controls

![Figura 2](main/Figure2_source_detection.png)

Counts are detections across 12 paired simulation seeds with both sources present and 110 seconds analyzed. Partial Fourier coherence conditions on the other source, with Holm18 correction per seed, condition and window. Each cell has denominator 12. V4 and c216 share an architecture; MyoGen72 is the second architecture. Recruitment and mean rates were controlled, with a common action-potential observer throughout. The count is not a participant success rate or a test of global physiological superiority.

## Figura 3: Rectification order changes observability

![Figura 3](main/Figure3_observer_rectification.png)

The same saved discharges were passed through heterogeneous waveforms (H), identical copies (C), and common-shape waveforms scaled to the original prefilter unit L2 norms (W). Points and intervals are archived PMRF-on minus PMRF-off changes in excess coherence, with M1 present, over 12 paired seeds at 110 seconds. Intervals are pointwise 95% paired bootstrap intervals. The sum of individually rectified contributions is a counterfactual unit-access control. Detection counts in the text use separate Holm24 families per bank; the intervals themselves are not globally corrected and the banks do not form one globally controlled 5% family.

## Figura 4: Smallest detected change within the tested grid

![Figura 4](main/Figure4_observed_sensitivity.png)

Entries are the smallest detected amplitude reduction among 2.5% and 5% for the observed EEG-EMG and EMG-EMG comparisons, across five useful durations. Each contrast uses 30 paired seed rows. All displayed decisions belong to the original Holm1152 family. ND means no corrected positive attenuation effect, not equivalence or a physiological detection limit. Gaussian-calibrated significant area is the principal area measure; its per-condition pixel cutoffs use the separate synthetic calibration set. EEG is never rectified, and the rectified EMG-EMG arm rectifies both EMGs.

## Figura 5: Comparable resolution and averaging at 20 and 40 Hz

![Figura 5](main/Figure5_matched_estimators.png)

Left panels show mean saved interference EMG-EMG coherence spectra over 30 seeds at 108 seconds, with both tones present (solid) or the target tone removed while retaining tonic activation (dotted). Shading marks the narrow target range; the original local Morlet-6 curve is descriptive context, not a matched-resolution result. Right panels show archived narrow-band association effects across useful durations and pointwise 95% paired bootstrap intervals. Hann Fourier and the custom Gaussian-Morlet bank have 1.5-Hz ENBW, common averaging centers and weights, and average spectra before normalization. The custom bank is not the original constant-Q wavelet. Inferential decisions belong to Holm240; significant area was not recomputed. Joint changes of bandwidth and averaging prevent attributing the outcome to either factor alone.

## Suplemento

Doze painéis selecionados: controles de estado, duração, associação, nulos/AR1, tons, suavização, resolução, decisões e contrastes diretos. Veja [suplemento](../manuscript/SUPPLEMENT_v0_4.md). Os originais permanecem intactos.

Os doze painéis suplementares foram renderizados com rótulos em inglês a partir dos derivados anteriores. Não foram refeitos testes, intervalos, limiares ou sinais neurais.
