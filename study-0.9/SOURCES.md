# Provenance, access and interpretation

## Synthetic observations

New BrainEMG software and its synthetic derivatives retain the MIT terms and notices in the repository root. See LICENSE_STATUS.md and THIRD_PARTY_NOTICES.md. The archive contains numerical results of comparisons with MyoGen. Obtain the solver and its dependencies from their authors under their original terms. No source or binary from that solver is included.

* In the coordinate tables, original or fdi denotes the isotropic recording model. The equal and fixed alternatives are two MyoGen propagation geometries. Distances are in mm and durations in seconds. Interpret labels in their script context. In the direction data, fixed and other refer to noise, not propagation geometry. Signed interference EMG and full-wave rectified EMG are denoted I and R in processing.csv. In that file control 0 means paired input and 1 means a donor. The 30 synthetic root and donor labels are in processing_seeds.csv.
* Each alpha/pairNN.npz represents seed 700 + NN, with one reference at 1 kHz and two event arrays indexed by unit and time sample at 5 kHz. A withholds the external alpha input and B adds it to the motor pool. BA means B minus A. Data from 2 to 62 s are split into sixty 1 s periodic Hann windows. The time-domain control uses responses.npy. The spectral decomposition uses complex bipolar transfer coefficients in the ordered bank files, indexed by index.csv, unit 0–71 and frequencies 8–13 and 98–103 Hz in ascending order. They correspond to archived waveforms evaluated at these bins. The original waveform banks for all geometries are not distributed.
* In the resulting subset array, axes are configuration, paired record (alternating A and B), mask and outcome. Bits 1, 2, 4 and 8 add common response, unit weight, relative polarity and residual waveform. D is the log power ratio in dB. MSC averages six alpha coherence bins. The sign axis uses 10 Hz. An alternate convention compares each unit with the first across alpha. P22 indexes the three principal models across 48 shared anatomies, P33 and P35 index geometry variants including repeated base conditions, and P44 adds a two-cluster comparison. Configurations are not independent participants.
* The event series have 30 roots and 40 trials per root. The first 12 roots in event_seeds.csv supply threshold calibration. Accuracy summaries use the other 18. Trial subsets reuse these roots. The curve in Figure 8 uses ±10%. Figure 7 uses 5% attenuation.

## Human sources

Only study-level statistics are public here. No new license for human recordings, linked human data or third-party content is implied by the software license. Cite the original resources and comply with their access terms. The following links identify the input studies, not replacement files for the overlay.

* Figures 6, S4 and S5 and Tables S10–11 use [Darendeli et al.](https://doi.org/10.6084/m9.figshare.32509461.v1) for FDI and cumulative discharge comparisons where applicable. Tibialis anterior comparisons with EEG in Figures 6 and S4 use [HybridNeuro London](https://dk.um.si/IzpisGradiva.php?id=96397&lang=eng). Different muscles, references and recording durations prevent treating these as matched replications.
* Figure S6 uses the [Lomele et al. NEMAR release 1.0.1](https://doi.org/10.82901/nemar.nm001341), also distributed on [OSF](https://doi.org/10.17605/OSF.IO/RSV4Z). These are the same recordings.
* Figure S13 uses [WAY-EEG-GAL](https://doi.org/10.6084/m9.figshare.988376) and the discharge summaries of [Cabral](https://doi.org/10.6084/m9.figshare.23703804.v4), [Pourreza](https://doi.org/10.6084/m9.figshare.31971636.v1) and Darendeli. The local WAY export is linked at collection level. Pourreza counts exported labels whose identity across files remains uncertain.

## Optional private overlay

CSV headers below describe the fields used by the plotting code. A new export must preserve the original observation order for the exact rendering check. Use only authorised, locally derived values.

| File | Required columns | Use |
|---|---|---|
| source/people.csv | metric, method, rep, band, source, span, cG, fG | Paired central and outer values in Fig. 6 |
| source/matched.csv | span, subject, rep, D | FDI plateaus in Fig. S4 |
| source/joint.csv | sec, model, span, Ad, D | Paired alignment and coherence in Fig. S5 for human rows. Model rows are provided separately |
| inputs/EEG.csv | original_EEG_loss, candidate_EEG_loss | Paired spectral losses in Fig. S13 |

D in the spatial summaries is the outer minus central contrast. This differs from D in the alpha power analysis. The program does not fetch, identify or infer missing records.
