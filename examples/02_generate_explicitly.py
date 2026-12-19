"""Native c216, one muscle and no scalp EEG. Use example 03 for paired analysis."""
import argparse
from pathlib import Path

from brain_emg.cli import main


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("example.npz"), help="New NPZ filename")
    path = parser.parse_args().output
    if path.exists() or path.with_suffix(".json").exists():
        parser.error("Keep the original result and choose another name, e.g. --output single_02.npz.")
    print("Generating one 30 s recording with native_c216. This file is for single-muscle use.", flush=True)
    main(["simulate", "--configuration", "native_c216", "--seed", "65",
          "--duration", "30", "--condition", "both", "--output", str(path)])
    print("Read time_s, interference and rectified at 1 kHz with numpy.load.")
    print("For the analyze command, use signals.npz from example 03.")
