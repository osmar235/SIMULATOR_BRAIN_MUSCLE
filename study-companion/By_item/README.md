# BrainEMG | Source Data by figure and table

Start with INDEX.csv in this folder. Fig01–Fig10 refer to the article. FigS01–FigS28 and TableS01–TableS22 follow the Supplementary Information. One text file contains all quantitative panels for each item. Schematics and diagrams of study design have no numerical observations.

Open a file as UTF-8 text. Lines beginning with # describe the item or identify the next block. Each block begins with its own tab-separated column names. Read blocks separately because they can have different columns. Decimal points follow English usage. A blank field indicates an unavailable or inapplicable value. The reported table blocks preserve rounding, mathematical notation and the Unicode minus sign of the paper. Supplementary Table 12 has two reported blocks. Tables 18 to 22 also give the underlying numerical estimates. Different rows and blocks can represent the same observations.

## Interpretation

Coherence is magnitude squared unless specified in the corresponding legend. I and raw denote interference EMG, R denotes full-wave rectified EMG. EEG_EMG denotes corticomuscular coherence and EMG_EMG denotes intermuscular coherence. CST is the cumulative spike train. Distances, spans, gaps and offsets are in millimetres, frequencies in Hz and durations in seconds unless labeled otherwise. The original, matched and fixed surface models denote BrainEMG and MyoGen with equal branches and fixed ends, respectively. A seed, root, index or anatomy in synthetic data identifies a simulated realization. Read lo and hi as lower and upper limits for the named estimate. Interval methods, denominators and control definitions follow each legend and Supplementary Methods. Percentages are on a 0–100 scale and fractions on a 0–1 scale.

In Supplementary Figs. 19 and 20 a decrease is reference minus intervention coherence. Positive values indicate a decrease. The files report coherence units. Multiply by 1000 for axes labeled × 10⁻³. Figure 7 and Supplementary Fig. 21 use change from baseline, with positive values for increases. The scalp intervention changes the cortical signal projected to the EEG. The motor intervention changes the combined descending command. Neither estimates an isolated brainstem effect.

## Provenance

The parent INDEX.csv connects each item to its original inputs and code. The historical study-0.9 directory is included with [study materials 1.0.2](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/tree/1.0.2/study-0.9). Its Fig7 is Supplementary Fig. 18 here. The parent README.md describes plotting and use of the archive. The text files are views of the numerical results. For exact figure rendering, use the original arrays, scripts and environment described there. Human results are group summaries. See the parent README.md for attribution and access conditions. The MIT license does not cover original human data or manuscript text.

In Fig. 9 and Supplementary Figs. 23 and 24 the change is intervention minus reference. Percentages in the dose column specify the nominal amplitude reduction. See ../selective/README.md for the matching rule and class labels.

Fig. 10, Supplementary Fig. 25 and Supplementary Table 21 use the same 30 test commands. These differ from the 30 test commands in Fig. 9. See ../mix/README.md. In particular, D is the paired difference in the change in coherence, M1 minus PMRF, for this experiment only.

Supplementary Figs. 26 to 28 and Supplementary Table 22 share a new set of 30 test commands and the same training commands as Figs. 9 and 10. See ../multiband/README.md for column names, paired conditions and statistical units.
