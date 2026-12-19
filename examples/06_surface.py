"""Keep discharges fixed and move the electrodes. Reference is internal M1."""
import brain_emg as sim


if __name__ == "__main__":
    motor = sim.spatial_pool(index=0, family="gain")
    print("M1 to EMG | model reference | G = interference minus rectified coherence")
    print("Offset     Mode      Interference   Rectified         G    Alignment  Cancellation")
    for offset, mode in [(0, "common"), (12, "common"), (12, "mixed")]:
        s = sim.spatial_scores(motor, offset_mm=offset, mode=mode)
        print(f"{offset:>4} mm    {mode:<8} {s['interference']:>12.6f} {s['rectified']:>11.6f} "
              f"{s['G']:>10.6f} {s['alignment']:>11.6f} {s['cancellation']:>12.6f}")
    print("The mixed arrangement is a virtual control. These scores use a latent M1 reference.")
