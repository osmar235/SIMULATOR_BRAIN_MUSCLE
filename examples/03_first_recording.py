"""Generate a paired synthetic recording, plot aligned traces and print all four scores."""
import argparse
from pathlib import Path
import json
import numpy as np
import brain_emg as sim


def preview(rec, path):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    colors=["#2353a1","#b55129","#2353a1","#08766c","#71468b"]
    labels=["M1 projection","PMRF projection","Scalp EEG · C3","EMG · muscle A","EMG · muscle B"]
    keys=["m1_ref_1k","pmrf_ref_1k","eeg_500","A_interference_500","B_interference_500"]
    fig,axes=plt.subplots(5,1,sharex=True,figsize=(11,6.6))
    fig.subplots_adjust(top=.82,bottom=.12,left=.20,right=.96,hspace=.24)
    fig.text(.035,.931,"BrainEMG   /   From descending inputs to surface recordings",size=17,weight='bold',color='#14344a')
    seed = rec["metadata"]["seed"]
    fig.text(.035,.877,f"Synthetic example   ·   seed {seed}   ·   5–6 s   ·   independently scaled traces",size=11,color='#48647a')
    for ax,key,c,label in zip(axes,keys,colors,labels):
        fs=1000 if key.endswith("1k") else 500
        a=rec[key][5*fs:6*fs]
        ax.plot(np.arange(len(a))/fs,a-a.mean(),lw=1.05,color=c)
        ax.axhline(0,color='#d7e1eb',lw=.6,zorder=0)
        ax.set_xlim(0,1)
        ax.set_yticks([])
        ax.set_xticks(np.arange(0,1.01,.2))
        ax.grid(axis='x',color='#e1e8ef')
        ax.tick_params(length=0,labelcolor='#496277')
        ax.spines[:].set_visible(False)
        ax.text(-.03,.5,label,ha="right",va="center",transform=ax.transAxes,color=c,weight='bold')
    axes[-1].set_xlabel("Time from start of excerpt (s)",labelpad=9)
    with path.open('xb') as stream:
        fig.savefig(stream,format="png",dpi=160)
    plt.close(fig)


def new_folder(requested):
    """Reserve a fresh directory even if another run starts simultaneously."""
    if requested is not None:
        requested.mkdir(parents=True, exist_ok=False)
        return requested
    index = 1
    while True:
        folder = Path("first_recording" if index == 1 else f"first_recording_{index:02d}")
        try:
            folder.mkdir()
            return folder
        except FileExistsError:
            index += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=65, help="Nonnegative integer (default 65)")
    parser.add_argument("--output", type=Path, help="New directory. By default, number repeated runs.")
    args = parser.parse_args()
    if args.seed < 0:
        parser.error("Choose a nonnegative seed, e.g. --seed 65.")
    try:
        folder = new_folder(args.output)
    except FileExistsError:
        parser.error(f"{args.output} already exists. Omit --output to create a new folder automatically.")
    except OSError as exc:
        parser.error(f"Choose a writable output directory. {exc}")

    print(f"Generating 24 s with benchmark_c216, seed {args.seed}. First use may compile code.", flush=True)
    rec = sim.record(duration_s=24, seed=args.seed)
    sim.save_recording(folder / "signals.npz", rec)
    scores = sim.four_pairs(rec, band="beta")
    (folder / "beta.json").write_text(json.dumps(scores, indent=2) + "\n", encoding="utf8")
    print("\nMean Fourier coherence | 13-29 Hz | 5 to 23 s")
    print("Pair         Interference   Rectified EMG")
    for pair, values in scores.items():
        print(f"{pair:<12} {values['interference']:>12.6f} {values['rectified']:>15.6f}")
    print("EEG stays signed. EMG_EMG rectifies both EMGs in the last column.")
    print("One synthetic recording. These values are descriptive.\n")
    print("Saved signals.npz and beta.json in", folder.resolve())
    try:
        preview(rec, folder / "preview.png")
    except ImportError:
        print("No preview. Install the plot extra for a figure on your next run.")
    else:
        print("Open", (folder / "preview.png").resolve())
    print(f'Next, from the source directory, run examples/09_reuse.py "{(folder / "signals.npz").resolve()}" with this Python.')


if __name__ == "__main__":
    main()
