"""Read-only example: no new signals, coherence or inference."""
import json
from brain_emg import configuration, list_configurations
from brain_emg.evidence import archived_summary
from brain_emg.verification import verify_installation

if __name__=='__main__':
    print(json.dumps(verify_installation(),indent=2))
    print(json.dumps([configuration(n) for n in list_configurations()],indent=2))
    print(json.dumps(archived_summary(),indent=2))
