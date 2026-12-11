from pathlib import Path
import sys,json,importlib.metadata as metadata
out=Path(__file__).resolve().parent;root=out.parent
sys.path.insert(0,str(root/'V4_MYOGEN_BENCHMARK_2026-12-01'))
import portable_env
from neuron import h
versions={}
for package in ['numpy','scipy','numba','quantities','neo','myogen']:
 try:versions[package]=metadata.version(package)
 except metadata.PackageNotFoundError:versions[package]='source_or_portable_dependency'
data={'python':sys.version,'executable':sys.executable,'versions':versions,'NEURON':h.nrnversion(),'portable_source_path':str(portable_env.SOURCE),'no_dynamic_simulation':True}
(out/'MYOGEN_RUNTIME.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
print('MYOGEN_RUNTIME_RECORDED',flush=True)
