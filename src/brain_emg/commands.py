"""New research workflows alongside the original single-muscle CLI."""
from pathlib import Path
from .recording import record,PAIRS,REPRESENTATIONS
from .measures import compare
from .protocols import save_recording,load_recording,task_series,article_rows


def register(sub):
    rec=sub.add_parser('record', help='Generate a scalp recording and two ipsilateral EMGs')
    rec.add_argument('--seed',type=int,default=65)
    rec.add_argument('--duration',type=int,default=24)
    rec.add_argument('--configuration',default='benchmark_c216')
    rec.add_argument('--condition',choices=['off','m1','pmrf','both'],default='both')
    rec.add_argument('--band',choices=['alpha','beta','gamma'],default='beta')
    rec.add_argument('--gain',type=float,default=1.)
    rec.add_argument('--event',type=float,nargs=2,metavar=('ONSET','LENGTH'))
    rec.add_argument('--background-scale',type=float,default=1.)
    rec.add_argument('--output',required=True)
    study=sub.add_parser('analyze',help='Score all four pairings from a paired recording',
                         description='Use the record command or example 03. Leave one extra second on each side.')
    study.add_argument('path',help='Paired NPZ, e.g. first_recording/signals.npz')
    study.add_argument('--band',choices=['alpha','beta','gamma'],default='beta')
    study.add_argument('--seconds',type=float,default=18,help='Whole seconds or 4.5 (default 18)')
    study.add_argument('--start',type=float,default=5,help='Start in seconds (default 5)')
    task=sub.add_parser('task',help='Simulate and pool EEG with interference EMG in beta')
    task.add_argument('--root',type=int,default=2026120501)
    task.add_argument('--trials',type=int,default=1)
    task.add_argument('--duration',type=int,choices=(2,5),default=5)
    task.add_argument('--change',type=int,choices=(-10,-5,0,5,10),default=10)
    sub.add_parser('article',help='Read the archived 108 s beta direction counts')


def execute(args):
    if args.command=='record':
        path=Path(args.output)
        if path.suffix!='.npz' or path.exists() or not path.parent.is_dir():
            raise ValueError('Use a new .npz path in an existing directory')
        x=record(seed=args.seed,duration_s=args.duration,configuration_name=args.configuration,
                 condition=args.condition,band=args.band,gain=args.gain,event=args.event,
                 background_scale=args.background_scale)
        save_recording(path,x)
        return {'output':str(path),**x['metadata']}
    if args.command=='analyze':
        x=load_recording(args.path)
        if 'B_interference_500' not in x or 'metadata' not in x or 'time_s' not in x:
            raise ValueError('Use a paired NPZ from record or example 03. The simulate command and example 02 save only one muscle.')
        length=len(x['time_s'])/500
        if not (args.start>=1 and args.seconds>0 and args.start+args.seconds+1<=length):
            raise ValueError(f'The {length:g} s recording needs 1 s on each side of the analysis. '
                             f'Use a start of at least 1 s and end by {length-1:g} s.')
        return {p:{r:compare(x,p,r,band=args.band,seconds=args.seconds,start=args.start)
                   for r in REPRESENTATIONS} for p in PAIRS}
    if args.command=='task':
        return task_series(args.root,args.trials,duration=args.duration,change_pct=args.change)
    rows=article_rows('direction',scope='band',stim='beta',seconds=108.0,
                      method='Fourier',loss_pct=5,subset='all30')
    return [{k:r[k] for k in ('pair','emg','noise','down','up','n')}
            for r in rows if r['pair'] in PAIRS]
