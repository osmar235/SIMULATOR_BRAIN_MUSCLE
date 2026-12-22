# BrainEMG | Source Data for manuscript 0.20

Start with By_item/INDEX.csv. It points to 60 individual text files, one per figure or supplementary table. Each file contains labeled blocks with tab-separated columns. Read By_item/README.md for the data conventions.

The separate root INDEX.csv maps 38 figures and 22 supplementary tables to the shared inputs used for reproduction. For study-0.9 paths, use the [BrainEMG 1.0.0 archive](https://doi.org/10.5281/zenodo.25402453). Run python replay.py figures-out in study-0.9 and read its Fig7 as FigS18. For companion paths, use the present folder. The two sources together support figure reproduction from stored observations. They do not regenerate every simulation or preprocess original participant recordings.

## Seventeen companion figures

Use Python 3.14 with python -m pip install -r requirements.txt and run the following in the extracted directory without optimization. Work on a copy because evaluation replaces derived tables. Check SHA256SUMS.txt before evaluation.

1. python plots.py renders Fig. 6 and Supplementary Figs. 4, 5 and 13 from data/.
2. python beta/verify.py checks individual synthetic contrasts and intervals against saved spectral products.
3. python beta/plot_beta.py renders Supplementary Figs. 19 and 20 using the checked summaries.
4. python fidelity/plot.py renders Fig. 7 and Supplementary Figs. 21 and 22.

5. Run `python selective/test/evaluate.py` in a working copy to recompute the classification tables. Then run `python selective/plot.py`. This renders Fig. 9 and Supplementary Figs. 23 and 24. See selective/README.md for inputs to Supplementary Table 20.

6. Run `python mix/evaluate_mix.py` to recalculate the mixture results. Then run `python mix/plot.py`. This renders Fig. 10 and Supplementary Fig. 25. See mix/README.md for the classification tables, Supplementary Table 21 and the recalculation from saved coherences.

7. python multiband/plot.py renders Supplementary Figs. 26 to 28. The multiband folder also includes the data for Supplementary Table 22 and scripts for reproducing the decisions from coherence changes.

The figures directory receives both PDF and PNG files. See captions.md for the seventeen legends. No individual human observations are included.

## Estimating command amplitude

The earlier single attenuation comparison now appears as Supplementary Fig. 20. Its sign convention differs from the change since baseline in Fig. 7. For the five-level experiment, the folder fidelity includes synthetic coherence estimates and scripts. Run python fidelity/position_metrics.py and python fidelity/checks.py in a working copy to recalculate tables from saved estimates. These commands write CSV files. No neural simulation is required. The two NPZ files contain no participant data.

In msc.npz each key identifies the band, recording pair (EEG means EEG-EMG and EMG means EMG-EMG) and manipulation. The array dimensions are command realization, change in percent (−10, −5, 0, +5, +10), EMG representation (interference, rectified) and noise combination. For EEG-EMG, combinations index four motor streams with four backgrounds, ordered by motor stream first. For EMG-EMG, they index the six unordered pairs of four motor streams in lexicographic order. The spatial.npz arrays insert a position axis after the change axis (−16, 0, +16 mm). The labels alpha and beta mean 5 to below 13 and 13 to below 30 Hz. The spatial experiment used beta.

For curves.csv, relative_pct is 100 times the fractional change in the mean. For metrics.csv, I and R identify interference and rectified EMG. In spatial_metrics.csv only the rows labeled selection compare the selected signal with always using interference instead. Prediction errors use percentage points of command amplitude. A correct decision requires the correct sign as well as crossing the threshold. The column correct_pct in decisions.csv is zero by definition at zero change. Use any_pct for false alarms. The threshold and the regression are learned separately from the other 29 realizations. The conditional analysis uses new streams for selection and holds noise fixed within the test series.

## Two projections

For the 30 seeds in beta/analysis.json, beta/spectra.npz contains the spectral matrices for integer frequencies from 13 through 29 Hz. The 18 channels are the original and attenuated cortical projections, two pairs of aperiodic and alpha backgrounds, then three conditions each for interference A, rectified A, interference B and rectified B. Each triplet is ordered original, attenuated command, new private noise without attenuation. The same matrix supports both sets of weights. The weighted background is a sum of two channels.

In beta/by_seed.csv, the four C columns contain coherence with no attenuation, command only, cortical contribution only or joint attenuation. Each decrease equals reference minus the specified C. In the archived study-0.9/inputs/by_seed.csv, D0 uses the opposite subtraction for the control. The pairing matters when comparing signs. Files summary.csv, power.csv, weights_delta.csv and paired_signs.csv give pooled estimates, component power, paired differences and sign transitions. Values are in original coherence units until plotted. The six-person EEG comparison in spectral_group.json contains only group results. The independent numerical check in solver.csv concerns PMRF source integration for Fig. 3 and has 12 paired cases.

## Aggregate figure fields

* Fig6.csv contains the group means of G at the center and outer positions, the paired mean difference D, its descriptive 95% limits, the positive count and the predicted reversal count (flip). D_n gives participants per spacing. Source refers to muscle. Span is contact spacing in mm.
* FigS4.csv contains the four frequency bands for the local center analysis and matched-site contrasts (repeat) for both plateaus (rep). Codes 10, 20, 40 mean 9 to 11, 19 to 21 and 39 to 41 Hz. Beta means 15 to 30 Hz. Rho refers to the same between-plateau comparison in the two rows per spacing.
* The summary block of FigS5.csv contains Spearman correlations, sample sizes and leave-one-out extrema (rmin, rmax). Model codes fdi and myo denote synthetic isotropic and MyoGen computations. Only human denotes the FDI cohort. Ad is spatial change in alignment. D is the spatial contrast in the effect of rectification. The ranges are sensitivity summaries, not confidence limits.
* Block b of FigS13.csv contains the two reported means and a single paired improvement count. Block c of FigS13.csv contains study-level changes and intervals expressed as fractions. Plotting multiplies them by 100.

Rows in different blocks use different fields. Empty cells are inapplicable. Sec is duration in seconds. G is coherence with interference EMG minus coherence with rectified EMG. D is the mean outer G minus central G. For the human grids both coherences have the time-shift control removed. Fig. 6 and Supplementary Fig. 4 give pointwise t intervals across participants. Supplementary Fig. 5 has 88 sites in nine participants for the FDI, compared with 70 sites for the repeated-plateau subset of Supplementary Fig. 4. The synthetic block has one row per simulated realization per model and spacing. Fig. S13c gives pointwise bootstrap intervals. Independent identity across the 16 Pourreza labels is unresolved. The intervals assume independent labels.

## Sources and changes

Human observations were summarized across participants for display. Cite the original repositories and retain applicable attribution and license terms. This companion contains group summaries, simulated data and plotting materials. Use it alongside the BrainEMG 1.0.0 archive for the 21 other figures. Further use of third-party data remains subject to the original terms.

- Darendeli, Soto, Tunik and Yarossi, 2026. [Common inputs to motor units are modulated by force profile and muscle length](https://doi.org/10.6084/m9.figshare.32509461.v1). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). FDI site selection, coherence, alignment, discharge summaries and contrasts.
- Zicher, McGeady, Farina, Murks and Divjak, 2025. [HybridNeuro London](https://dk.um.si/IzpisGradiva.php?id=96397&lang=eng). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Tibialis anterior recordings, site selection and coherence summaries.
- Luciw, Jarocka and Edin, 2014. [WAY-EEG-GAL](https://doi.org/10.6084/m9.figshare.c.988376.v2). [Study](https://doi.org/10.1038/sdata.2014.47). Group summaries of spectral comparisons. The collection metadata and paper specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Individual repository items indicate CC0. The information sheet specifies group reporting.
- [Cabral](https://doi.org/10.6084/m9.figshare.23703804.v4), [Pourreza](https://doi.org/10.6084/m9.figshare.31971636.v1) and Darendeli ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Study-level discharge comparisons as in the [BrainEMG archive](https://doi.org/10.5281/zenodo.25402453). See its source and license notices.

## Scope of reuse

The MIT notice in LICENSE applies to the new BrainEMG plotting code and synthetic numerical derivatives. It does not grant rights to human data, text from the article or third-party software. Preserve source attributions and notices. The coefficients and counts from human recordings are secondary group summaries. They are supplied separately from the original data. Consult the original terms listed above. Do not treat the software license as a license for this entire collection.
