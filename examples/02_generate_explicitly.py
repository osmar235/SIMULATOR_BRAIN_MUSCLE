"""Opt-in generation example. Not executed during this release verification."""
from brain_emg.cli import main

if __name__=='__main__':
    raise SystemExit(main(['simulate','--configuration','native_c216',
                          '--seed','65','--duration','30','--condition','both',
                          '--output','example.npz']))
