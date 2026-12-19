"""Check the installation and list operating points without running a simulation."""
from brain_emg import configuration, list_configurations
from brain_emg.verification import verify_installation


if __name__ == "__main__":
    status = verify_installation()
    version = status["versions"]["brain-emg-research"]
    print(f"BrainEMG {version} | Python {status['python']} | {status['status']}")
    print("Configuration           Tonic input   Usage")
    for name in list_configurations():
        cfg = configuration(name)
        print(f"{name:<23} {cfg['tonic']:>11.6f}   {cfg['role']}")
    print("Tonic input is dimensionless. It does not specify %MVC.")
    print("Start with example 03 for EEG and two EMGs. Example 02 generates one muscle.")
