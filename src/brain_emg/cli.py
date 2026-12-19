"""Default commands inspect installation and saved evidence, never simulate."""
import argparse,json


def main(argv=None):
    parser = argparse.ArgumentParser(description='BrainEMG simulator and research tools')
    parser.add_argument('--version',action='version',version='1.0.0')
    sub = parser.add_subparsers(dest='command',required=True)
    sub.add_parser('verify',help='Check installed file hashes; no scientific execution')
    sub.add_parser('configurations',help='List explicit native and controlled operating points')
    sub.add_parser('results',help='Read the archived matched-stage summary without recalculation')
    sub.add_parser('evidence',help='List archived evidence and hashes')
    export = sub.add_parser('export-evidence',help='Copy saved evidence to a new directory')
    export.add_argument('destination')
    sim = sub.add_parser('simulate',help='Opt in to NEW simulation; not part of installation verification')
    sim.add_argument('--configuration',required=True)
    sim.add_argument('--seed',type=int,default=65)
    sim.add_argument('--duration',type=int,default=30)
    sim.add_argument('--condition',choices=['off','m1','pmrf','both'],default='both')
    sim.add_argument('--output',required=True)
    from .commands import register,execute
    register(sub)
    args = parser.parse_args(argv)
    try:
        if args.command in ('record','analyze','task','article'):
            result=execute(args)
        elif args.command=='verify':
            from .verification import verify_installation
            result=verify_installation()
        elif args.command=='configurations':
            from .configurations import list_configurations,configuration
            result=[configuration(n) for n in list_configurations()]
        elif args.command=='results':
            from .evidence import archived_summary
            result=archived_summary()
        elif args.command=='evidence':
            from .evidence import evidence_index
            result=evidence_index()
        elif args.command=='export-evidence':
            from .evidence import export_evidence
            result={'files_exported':export_evidence(args.destination),'recalculation':False}
        else:
            from pathlib import Path
            from .configurations import simulate_configuration
            import numpy as np
            path=Path(args.output)
            if path.exists() or path.with_suffix('.json').exists():
                raise FileExistsError('Refusing to overwrite simulation output')
            if path.suffix.lower()!='.npz':
                raise ValueError('Output must end in .npz')
            if not path.parent.is_dir():
                raise FileNotFoundError('Create the output parent directory first')
            out=simulate_configuration(args.configuration,seed=args.seed,duration_s=args.duration,condition=args.condition)
            config=out.pop('configuration')
            np.savez_compressed(path,**out)
            result={'configuration':config,'seed':args.seed,'duration_s':args.duration,
                    'condition':args.condition,'new_simulation':True,'output':str(path)}
            path.with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print(json.dumps(result,indent=2))
    except (ValueError,FileExistsError,FileNotFoundError) as exc:
        parser.exit(2,str(exc)+'\n')
    return 0
