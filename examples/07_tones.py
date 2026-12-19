"""Two ipsilateral agonists, unequal drive, 6/9 ms delays and FDI-like geometry."""
import brain_emg as sim


if __name__ == "__main__":
    print("Three tone simulations | 16 mm spacing | 48 s | mean coherence at f-1, f and f+1 Hz")
    print("Tone     Representation       EEG_EMG       EMG_EMG", flush=True)
    for f in (10, 20, 40):
        rec = sim.tone_pair(index=0, frequency=f, spacing_mm=16, center="estimated")
        for rep, v in sim.tone_scores(rec, f, seconds=48).items():
            print(f"{f:>2} Hz    {rep:<16} {v['EEG_EMG']:>11.6f} {v['EMG_EMG']:>13.6f}", flush=True)
    print("One anatomy. Establishing detection also requires a control without the tone.")
