"""Installation integrity checks only, without running model equations."""
from importlib.resources import files
import hashlib,importlib.metadata as metadata,json,sys


def verify_installation():
    root = files('brain_emg')
    manifest = json.loads(root.joinpath('data/package_integrity.json').read_text(encoding='utf-8'))
    for name, expected in manifest['files'].items():
        actual = hashlib.sha256(root.joinpath(name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError('Installed package file differs: ' + name)
    distribution = metadata.distribution('brain-emg-research')
    for basename, expected in manifest['license_notices'].items():
        matches = [p for p in distribution.files
                   if p.name == basename and any(part.endswith('.dist-info') for part in p.parts)]
        if len(matches) != 1:
            raise ValueError('Missing or ambiguous installed license notice: ' + basename)
        actual = hashlib.sha256(distribution.locate_file(matches[0]).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError('Installed license notice differs: ' + basename)
    versions = {}
    for name in ['brain-emg-research','numpy','scipy','numba','llvmlite','pycwt']:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    return {'status':'PASS','files_checked':len(manifest['files']),
            'license_notices_checked':len(manifest['license_notices']),
            'python':sys.version.split()[0],'versions':versions,
            'scientific_execution':False,'force_MVC':'experimental',
            'license':'MIT','license_status':'author-authorized MIT; existing component notices preserved'}
