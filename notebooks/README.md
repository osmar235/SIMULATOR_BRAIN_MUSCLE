# BrainEMG 1.0.0 · Interactive laboratory

[Guia em português](LEIA_ME.md) · [Open the notebook file](BrainEMG.ipynb)

Generate paired surface EMG and scalp EEG, then examine which features survive a change in input, electrode signal processing or observation noise. The interactive notebook uses the original verified 1.0.0 wheel. No human data or API credentials are needed.

## Google Colab

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb)

1. [Open BrainEMG in Colab](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb) in a fresh CPU runtime. Select **Runtime → Run all**. Leave **UPLOAD_IN_COLAB** unchecked. The notebook downloads the 1.0.0 wheel, checks its SHA-256 and verifies the installation.
2. Wait for **BrainEMG 1.0.0 | PASS** and scroll to **Experiment**. The first recording is 24 s long. Change parameters, press **Run / update**, then **Export ZIP**.
3. If GitHub is blocked, use the [notebook kit](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/BrainEMG_Notebook_1.0.0.zip) or the [wheel](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/brain_emg_research-1.0.0-py3-none-any.whl). Enable **UPLOAD_IN_COLAB** in cell 1, run all again and select one file. The simulator source archive does not contain the wheel. Restart the runtime if a previously loaded dependency has changed.

**Export ZIP** creates an archive on the runtime and requests a browser download. Check your downloads. If the browser blocks the transfer, open the Colab **Files** sidebar, refresh it and download the ZIP by the name shown below the button. You do not need to allow automatic downloads. Changing a setting clears the previous export notice. The earlier archive remains on the runtime until the session is discarded.

## Local JupyterLab

For the instructions below, download and extract the [notebook kit](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/BrainEMG_Notebook_1.0.0.zip).

Use a writable, extracted folder and an isolated Python environment. From the kit directory in Windows PowerShell run the following commands.

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install jupyterlab "ipywidgets>=8,<9"
.\.venv\Scripts\python.exe -m jupyterlab BrainEMG.ipynb
```

Keep the wheel beside the notebook. Choose the kernel belonging to this environment. Run all cells in order. Downloading dependencies during installation may require internet access. To keep everything local, avoid uploading the kit to a remote notebook provider.

- If the controls are blank, set `manual_run = True` in the **Manual experiment** cell and execute it. Use `save_zip = True` to save the output. Manual parameters are independent of the panel.
- If the simulator is already installed without plotting support, install `matplotlib>=3.9,<4` and `ipywidgets>=8,<9` into the same kernel and restart.
- A verification error indicates a different installation or wheel. Use a clean environment with the matching kit. A local wheel will never be fetched from the earlier public repository.
- First use may take longer while Numba compiles. A 120 s recording requires more time and memory than the default. Keep the 24 s preset for initial exploration.

## Read the displays

![One-second excerpt from the default simulation](traces.png)

The top references are available inside the model. The last three rows are surface observations. Scrolling changes the one-second excerpt. The scoring interval starts at 5 s regardless of the excerpt. Independent scales preserve waveform detail.

![Default coherence spectra and means](results.png)

The EEG always remains signed. The rectified intermuscular pair uses both EMGs after separate full-wave rectification. The EMG display toggle leaves the four analyses unchanged. The selected frequency range is shaded. Area fraction requires the calibrated design described in the notebook. A dash means unavailable.

The 120 s preset gives a 108 s analysis window and restores the study operating point. Hold drive, profile, noise, duration and seed fixed to isolate the effect of changing input amplitude. The results of a single realization do not establish sensitivity. Synthetic amplitudes have no force or MVC interpretation.

## Saving and reuse

The ZIP contains two PNG figures, a compressed NumPy recording, settings, and three CSV tables. Times are in seconds. The CSV channels have a common 500 Hz sampling rate. Export each result before changing inputs. When changing only the frequency band or time window, the dashboard reuses the existing recording. The notebook includes no human datasets or external comparator implementation.

Retain [license terms](../LICENSE) and [third-party notices](../THIRD_PARTY_NOTICES.md). See [CITATION.cff](../CITATION.cff) for software and source attribution.
