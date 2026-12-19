"""Continuous beta design with empirical calibration. The area fraction is not a p-value."""
import brain_emg as sim


if __name__ == "__main__":
    print("Generating 120 s. Analyzing 108 s of beta with the study calibration.", flush=True)
    rec = sim.record(duration_s=120, keep_spikes=False)
    print("Pair       EMG             Fourier   Morlet   Area frac   EEG beta MSC   Hilbert r    RMS r")
    for pair in ("EEG_EMG", "EMG_EMG"):
        for rep in ("interference", "rectified"):
            s = sim.compare(rec, pair, rep, seconds=108, calibration="required")
            p = sim.processing(rec, pair, rep)
            filtered = f"{p['EEG_band_MSC']:.5f}" if pair == "EEG_EMG" else "n/a"
            print(f"{pair:<10} {rep:<14} {s['fourier']:>8.5f} {s['wavelet_mean']:>8.5f} "
                  f"{s['area_fraction']:>11.5f} {filtered:>14} {p['hilbert']:>11.5f} {p['rms']:>8.5f}")
    print("Area frac is the fraction of time-scale samples above cutoff.")
    print("Hilbert and RMS are envelope correlations. Larger values across methods do not rank sensitivity.")
