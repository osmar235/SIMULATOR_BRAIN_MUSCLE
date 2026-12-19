# BrainEMG study companion 0.9

[Figure index](INDEX.csv) · [Supplementary tables](tables/INDEX.csv) · [File inventory](FILES.csv) · [Sources and access](SOURCES.md)

Start here to inspect the evidence behind *A brain-to-muscle simulator for tracing descending inputs in motor unit discharges and surface recordings*. The simulator and interactive notebook are in the repository root. Study numbering here follows manuscript 0.9. Earlier examples distributed with the wheel retain their original numbering.

## Reproduce the results from saved observations

Use Python 3.14 in a fresh environment. From this directory run the following commands with a new destination for each output. The pinned versions were used on Windows. An offline installation with those libraries already available can skip pip. No simulator, network access, participant files or external solver is needed for the public checks.

```sh
python -m pip install -r requirements.txt
python audit.py
python replay.py ../figure-run
python alpha/polarity.py ../polarity-run
python alpha/decompose.py ../shapley-run
```

* **audit.py** checks the summation control, endpoint averages by anatomy, the eight effects and beta directions in Figure 7, trial results by root and ten paired contrasts with Holm correction in Figure 8. It checks both blocks of Table S12 and all rows of S16 at reported precision.
* **replay.py** verifies file digests and writes 21 complete PNG/PDF figure pairs under `figures` in the output directory. It checks RGBA digests against the reference render. A difference in fonts or rendering libraries can affect this strict check. The four remaining figures are explained below.
* **alpha/polarity.py** reconstructs two sign groups from saved discharge events and a zero-padded response bank, then checks spectra and scores for all 24 pairs in Figure S15. The signed sum and the sign-aligned control use identical events.
* **alpha/decompose.py** calculates the 16 subsets and four Shapley contributions per record from events and frequency responses for 7,345 configurations, including the reference bank. It checks additivity, reaggregates the summaries for Figures 5, S16 and S17, and verifies all 30 numerical entries in Table S17. Allow several GB of memory and at least 0.5 GB of free disk space.

## Read the archive

CSV files in inputs and source hold plotted estimates and selected lower-level observations. NPZ files are NumPy arrays readable with `numpy.load(path, allow_pickle=False)`. Figure 1 and 2 traces cover two seconds of seed 65. M1 and PMRF use 1 kHz, spikes 5 kHz and the displayed EEG and EMG channels 500 Hz. Figure 3 uses 300 samples at 1 kHz. Its individual control sums absolute values before cancellation. The table files transcribe displayed values at publication precision. Table S12 has two blocks, in order ±10% and ±5%. Unicode minus signs and mathematical notation are preserved. FILES.csv records array keys, shapes and column names.

The public plots for Figures 6, S4, S5 and S13 require additional linked individual summaries for complete reproduction. Only their code and non-identifying summaries are provided. After authorised local preparation, the optional command `python replay.py ../local-run --overlay /path/to/private-inputs` uses the four CSV files described in SOURCES.md. The output directory then also contains individual values and must remain private. Never put that directory inside a public checkout.

The archive starts at saved observations, estimates or reported numbers as indicated in INDEX.csv. It does not reproduce all simulation campaigns, all uncertainty intervals, human preprocessing, motor unit decomposition or the MyoGen solver. The presence of a table CSV alone does not constitute an independent test of its values. The known alpha input bypasses cortex. Its coherence is a mechanistic control, distinct from measured EEG–EMG or ipsilateral EMG–EMG. Force and MVC remain experimental.
