"""Render the v0.9 plots in a new output directory. No simulation calls."""
from pathlib import Path
import hashlib, argparse, os, subprocess, sys, shutil, json
from PIL import Image
p=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def pixels(f):
 with Image.open(f) as im:return hashlib.sha256(im.convert("RGBA").tobytes()).hexdigest()
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run without -O to retain the integrity checks')
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('output',type=Path)
 a.add_argument('--overlay',type=Path,help='Local, authorised individual summaries only')
 args=a.parse_args()
 d=args.output.resolve()
 d.mkdir(parents=True,exist_ok=False)
 if (p/'SHA256SUMS.txt').exists():
  for row in (p/'SHA256SUMS.txt').read_text().splitlines():
   h,name=row.split('  ',1)
   assert sha(p/name)==h,name
 for folder in ('inputs','source','scripts'):shutil.copytree(p/folder,d/folder)
 for folder in ('cache','figures','output','review'):(d/folder).mkdir()
 if args.overlay:
  for f in ('inputs/EEG.csv','source/matched.csv','source/joint.csv','source/people.csv'):
   shutil.copyfile(args.overlay/f,d/f)
 for name in ['panels','summation','other','panels_1','panels_2','plots','polarity','shapley_plots']+(['evaluation'] if args.overlay else []):
  print(name,flush=True)
  subprocess.run([sys.executable,'-B','-X','utf8',str(d/'scripts'/f'{name}.py')],cwd=d,check=True,env=dict(os.environ,MPLBACKEND='Agg'))
 checks={f.stem:pixels(f) for f in sorted((d/'figures').glob('*.png'))}
 (d/'pixels.json').write_text(json.dumps(checks,indent=2))
 if (p/'pixels.json').exists():
  ref=json.loads((p/'pixels.json').read_text())
  skip=set() if args.overlay else {'Fig6','FigS4','FigS5','FigS13'}
  assert set(checks)==set(ref)-skip
  changed=[f for f,h in checks.items() if h!=ref[f]]
  print('Different RGBA hashes (fonts and rendering libraries can affect this):',changed)
  if changed:sys.exit(1)
 print('Rendered',len(checks),'PNG/PDF pairs.')
