"""Read archived synthetic evidence. No inference, filtering or simulation."""
from importlib.resources import files
from pathlib import Path
import hashlib,json


def evidence_index():
    return json.loads(files('brain_emg').joinpath('data/evidence_index.json').read_text(encoding='utf-8'))


def evidence_bytes(name):
    """Read one allowlisted asset and check its archived checksum."""
    index = evidence_index()['files']
    if name not in index:
        raise ValueError('Unknown evidence asset: ' + name)
    data = files('brain_emg').joinpath('data/evidence', name).read_bytes()
    if hashlib.sha256(data).hexdigest() != index[name]['sha256']:
        raise ValueError('Evidence integrity failure: ' + name)
    return data


def archived_summary():
    """Return the stored matched-stage summary, without recalculating results."""
    return json.loads(evidence_bytes('matched_ledger.json'))['summary']


def export_evidence(destination):
    """Copy allowlisted assets to a new directory, refusing overwrite."""
    dest = Path(destination)
    # Verify all inputs before creating or writing the output directory.
    contents = {name: evidence_bytes(name) for name in evidence_index()['files']}
    dest.mkdir(parents=True, exist_ok=False)
    for name, data in contents.items():
        (dest/name).write_bytes(data)
    (dest/'EVIDENCE_INDEX.json').write_text(json.dumps(evidence_index(),indent=2)+'\n',encoding='utf-8')
    return len(contents)
