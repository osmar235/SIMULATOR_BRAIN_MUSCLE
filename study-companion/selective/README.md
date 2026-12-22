# Selective projections

The exploration folder contains numerical results from 30 simulated commands used for selecting the measure. The original 30 commands form the training set for the subsequent beta comparison. The test folder contains the training and test tables in separate files. The 30 test commands were unseen when the classifier was fixed. All observations here are synthetic. The simulator is version 1.0.0. These analyses form part of study materials 1.0.2.

In a working copy of the Source Data directory, recalculate the derived tables before rendering the plots. The first command overwrites derived tables and checks the training inputs and saved classification parameters. The inventory behind the frozen field of training_lock.json is local to the original project. Supplementary Fig. 23 uses the exploratory estimates directly.

    python -B selective/test/evaluate.py
    python -B selective/plot.py

## Reading Figure 9

Subtract the reference coherence from the observed coherence. For each condition, average the two repetitions within a training command, then average the 30 command means with equal weights. Assign each test change to the closer of the two training means. Ties receive half credit. The three binary comparisons are M1 versus control, PMRF versus control and M1 versus PMRF assuming one reduction occurred. Each decision uses one change only.

For the two 10% reductions with interference EMG, the training means were −0.03445 and +0.00020. Their midpoint, calculated before rounding, was approximately −0.017126. In Fig. 9a the vertical line is at −17.13 on the axis in thousandths. Smaller values favor M1 and larger values favor PMRF. Controls are excluded from this comparison. The pooled boundary of −0.012957 in Supplementary Fig. 24d combines doses and is never transferred to Fig. 10e.

The threshold field stores the midpoint and sign records orientation. The classifier parameters are in rules.json. Holm correction applies separately to the two families of six tests. Resampling and label exchanges retain both repetitions within each command. The scalar explanation applies to the single coherence measure in Figs. 9 and 10.

## Reading the columns

The two simulated channels are ipsilateral agonists. I indicates interference EMG and R indicates full-wave rectification of both signals. In the exploratory EEG comparison only the EMG is rectified. Low indicates 5 through 10 Hz and beta indicates 13 through 29 Hz. Changes are in absolute coherence units. The two repetitions in test/test.csv use independent private noise relative to the same reference. Both classes use the same noise in a given repetition. The zero-change control (sham) is shared across conditions. Do not count repeated rows of the control as independent observations. One seed denotes one command. The idx field selects a simulated signal and is not a participant identifier.

M1 and PMRF indicate the affected descending projection. Dose is the nominal reduction in percent. Reduced_pct gives the actual reduction and power_loss_pct is the loss of mixed command power. Matched conditions retain the smaller of the two losses. A source classification distinguishes M1 from PMRF. In M1_zero and PMRF_zero the second class is an unaltered repetition. Pooled means a common boundary learned across reductions. The sham task compares unaltered repetitions assigned opposite labels by noise realization. Sensitivity and specificity are the two class accuracies in this order. A prediction with truth=0 corresponds to the first alternative. The nominal comparison is distinct from the matched comparison. Rates and intervals in classification.csv are in percent. Thresholds use unscaled changes in coherence.

For the exploratory files, 5pct denotes a reduction in each alternative and equal denotes a matched power loss. Features all combines the four coherence measures. EEG_I and EEG_R use scalp EEG. EMG_I and EMG_R use two muscles. A fixed noise condition uses identical noise in each paired recording. New means renewed private noise and, for EEG, renewed scalp background. Null025 and null975 are permutation quantiles. See Supplementary Methods, section 11, for the inferential units.
