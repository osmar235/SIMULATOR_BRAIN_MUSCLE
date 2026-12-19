"""One 5% beta decrease, three 120 s simulations, then a separate archived result."""
import brain_emg as sim


if __name__ == "__main__":
    print("Running three recordings for seed 65. This takes longer than example 03.", flush=True)
    scores = sim.attenuation(65, band="beta", gain=.95)
    print("Fourier coherence, original minus attenuated. Positive means lower after attenuation.")
    print("Pair       EMG              Same noise   Fresh reference noise")
    for pair, reps in scores["fixed"].items():
        for rep, value in reps.items():
            print(f"{pair:<10} {rep:<16} {value:>10.6f} {scores['other'][pair][rep]:>23.6f}")

    rows = sim.article_rows("direction", pair="EMG_EMG", scope="band", stim="beta",
                            seconds=108.0, emg="interference", method="Fourier",
                            loss_pct=5, noise="other", subset="all30")
    row, = rows
    print(f"Archived result, EMG_EMG interference with fresh noise, {row['down']}/{row['n']} decreases.")
    print("The counts above were read from the study table. This example generated one seed.")
