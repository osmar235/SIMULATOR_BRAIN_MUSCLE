"""Pool task-locked beta events for signed EEG and interference EMG only."""
import brain_emg as sim


if __name__ == "__main__":
    print("Running five independent trials, 5 s events, +10% beta input.", flush=True)
    result = sim.task_series(2026120501, 5, duration=5, change_pct=10)
    print("EEG_EMG | interference | difference = event minus before")
    print("Method            Before     Event    Change    Cutoff    Decision")
    for method, diff in result["difference"].items():
        print(f"{method:<15} {result['before'][method]:>8.5f} {result['event'][method]:>9.5f} "
              f"{diff:>9.5f} {result['threshold'][method]:>9.5f}    {result['decision'][method]}")
    print("Inconclusive means the change did not cross the method's cutoff.")
    print("This is one subset of trials for one root. The paper aggregates many subsets.")
