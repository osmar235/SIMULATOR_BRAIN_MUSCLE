"""Reopen a paired recording, score another band and optionally export aligned samples."""
import argparse
import csv
from pathlib import Path

import brain_emg as sim


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=Path("first_recording/signals.npz"),
                        help="Paired NPZ from example 03 or the record command")
    parser.add_argument("--band", choices=("alpha", "beta", "gamma"), default="alpha")
    parser.add_argument("--start", type=float, default=5, help="Start in seconds (default 5)")
    parser.add_argument("--seconds", type=float, default=18, help="Whole seconds or 4.5 (default 18)")
    parser.add_argument("--csv", type=Path, help="New CSV path for all 500 Hz observations")
    args = parser.parse_args()
    if not args.path.is_file():
        parser.error(f"Cannot find {args.path}. Run example 03 first or pass the path to signals.npz.")
    if args.csv and (args.csv.suffix.lower() != ".csv" or not args.csv.parent.is_dir()
                     or args.csv.exists() or args.csv.resolve() == args.path.resolve()):
        parser.error("Choose an unused .csv name inside an existing folder.")

    try:
        rec = sim.load_recording(args.path)
        meta = rec["metadata"]
        if meta["muscles"] != 2:
            parser.error("Use a paired signals.npz from example 03.")
        scores = sim.four_pairs(rec, band=args.band, start=args.start, seconds=args.seconds)
    except (KeyError, TypeError, AttributeError):
        parser.error("Expected paired signals.npz from example 03. Example 02 saves one muscle.")
    except (ValueError, OverflowError, OSError) as exc:
        parser.error(f"{exc}. Check the file and interval. The first example uses --start 5 --seconds 18.")

    print(f"Loaded {args.path} | seed {meta['seed']} | {meta['configuration']['name']} | "
          f"{meta['duration_s']} s | no simulation")
    print(f"Mean Fourier coherence in {args.band} from {args.start:g} to {args.start + args.seconds:g} s")
    print("Pair         Interference   Rectified EMG")
    for pair, values in scores.items():
        print(f"{pair:<12} {values['interference']:>12.6f} {values['rectified']:>15.6f}")

    if args.csv:
        # Keep the stored rectified channels. Rectification preceded resampling.
        keys = ("time_s", "eeg_500", "A_interference_500", "B_interference_500",
                "A_rectified_500", "B_rectified_500")
        try:
            with args.csv.open("x", encoding="utf8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(keys)
                writer.writerows(zip(*(rec[key] for key in keys), strict=True))
        except OSError as exc:
            parser.error(f"Could not export CSV. {exc}")
        print(f"Saved all {len(rec['time_s'])} samples at 500 Hz to {args.csv.resolve()}.")
        print("Time in seconds. Amplitudes in synthetic units. No band filter was applied to the CSV.")


if __name__ == "__main__":
    main()
