# Relative power of the descending projections

These tables accompany Figure 10, Supplementary Figure 25 and Supplementary Table 21. All observations are synthetic. The two EMGs are from ipsilateral agonists. This experiment used no participant recordings.

## Reproduction

From the root of a working copy of Source Data, run these commands in order. Evaluation overwrites derived summaries and predictions from the original coherence and power measurements. It preserves the training means and resampling seed.

    python -B mix/evaluate_mix.py
    python -B mix/plot.py

For Fig. 10e, both classifiers use the same interference EMG test observations. Original (transfer) keeps the means for the 10% comparison in Fig. 9c, including the midpoint −0.017126 and its orientation. The original inputs differ from the 90/10 mixture. Mixture (M1_PMRF) uses labelled training examples for the indicated ratio. Both methods assign each change from reference to the closer training mean, giving half credit for ties. The 30 training commands and the 30 independent test commands are shared across all five ratios. Repetitions stay together in resampling. Holm correction covers the three tests at equal power. Transfer is descriptive. Supplementary Fig. 25d reports interference minus rectified accuracy in percentage points.

The train.csv and test.csv tables each represent 30 commands in five mixtures. Each command supplies a distinct reference per mixture. The two repetitions use different private noise from the reference. Noise within each repetition is shared by the conditions. Training command identifiers are shared with Fig. 9. Test identifiers are distinct from both sets used for Fig. 9. The seed is the statistical unit. sample.json identifies these sets. rules.json records the two training means, midpoint and direction for each decision, plus checksums for the training file and original project inventory. Only the inventory checksum is retained for provenance. The portable analysis omits the check that needs this private inventory. Use the distributed SHA256SUMS.txt to verify the included files. reference_rules.json is identical to selective/test/rules.json. The original threshold and direction for the nominal 10% comparison were applied unchanged to assess transfer.

## Columns

The m1 column is 100 times the fraction of the sum of the individual beta powers assigned to the cortical projection. PMRF supplies the remainder. The source column identifies the attenuated projection. Zero indicates an unaltered repetition. The emg column uses I for interference or R for full-wave rectification of both signals. Reference and coherence are magnitude-squared coherences. Delta is the latter minus the former. D is the difference between deltas for M1 and PMRF. Multiply by 1,000 for change axes. seed_changes.csv averages two repetitions per command. The horizontal jitter in Supplementary Fig. 25a is for display only.

In test_power.csv and train_power.csv, loss is the percent of combined beta power removed over 121 s. Expected_pct is the value calculated from the individual powers and the cross term. Crop_loss uses the 108 s analysis interval. Cross_pct is the cross term as a percentage of initial combined power. Orig_m1 describes the original fraction. Gain_m1 and gain_pmrf are amplitude multipliers before perturbation. Err is the relative maximum spectral error outside beta. Motor.csv and motor_summary.csv report the number of units with at least 110 discharges in 110 s and the mean rate in Hz across 72 units. Source base is the reference.

M1_zero and PMRF_zero compare the specified reduction with no change. M1_PMRF distinguishes two reductions assuming one occurred. Transfer uses the original classifier from Fig. 9. Class1 and class2 are the percentages correctly assigned in the order given by the task label. Hit records a correct classification as 1, a tie as 0.5 and an incorrect decision as 0. Accuracy is balanced accuracy in percent. I_minus_R uses percentage points. The three one-sided tests at equal individual powers are given in p and p_holm. Other empty probability fields indicate descriptive results. Lo and hi are pointwise 95% percentile bounds. Joint_lo and joint_hi apply to D for interference EMG at the extremes. They are the 97.5% intervals used for the Bonferroni criterion. Resampling was by test command conditional on the training means. See Supplementary Methods, section 12.

Figure 10e uses interference EMG rows for transfer and M1_PMRF in accuracy.csv. Supplementary Figure 25d uses M1_PMRF in I_minus_R.csv. Both comparisons are descriptive.
