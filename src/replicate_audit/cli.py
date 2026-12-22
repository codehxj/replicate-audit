"""Command-line interface."""
import argparse,hashlib,sys
from pathlib import Path
from importlib.resources import as_file,files
from . import __version__,read_csv,audit,export


def run(path,options):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    frame=read_csv(path)
    if digest!=hashlib.sha256(path.read_bytes()).hexdigest():
        raise ValueError('input changed during reading')
    r=audit(frame,candidate=options.candidate,reference=options.reference,draws=options.draws,
            seed=options.seed,tolerance=options.tolerance,enumerate_blocks=not options.no_patterns)
    dest=export(r,options.out,input_sha256=digest)
    s=r['summary']
    print(f"Reference minus candidate: same {s['same']:.8g}, crossed {s['cross']:.8g}.")
    print(f"Strict reversal: {s['reversal']}. Report: {dest/'report.html'}")


def entry(argv=None):
    cli=argparse.ArgumentParser(prog='replicate-audit',description='Calibrate virtual cell predictions and audit replicate matching.')
    cli.add_argument('--version',action='version',version=__version__)
    cmds=cli.add_subparsers(dest='action',required=True)
    for action in ('demo','run'):
        p=cmds.add_parser(action,help='Bundled SciPlex3 audit' if action=='demo' else 'Audit a loss CSV')
        if action=='run':
            p.add_argument('input',type=Path)
        p.add_argument('--out',type=Path,required=True,help='New output directory')
        p.add_argument('--reference',required=action=='run',default='source_residual')
        p.add_argument('--candidate',required=action=='run',default='gene2vec_split')
        p.add_argument('--draws',type=int,default=10000,help='Paired drug bootstrap resamples (0 to skip)')
        p.add_argument('--seed',type=int,default=20261216)
        p.add_argument('--tolerance',type=float,default=1e-12,help='Absolute tolerance in loss units for ties')
        p.add_argument('--no-patterns',action='store_true',help='Skip exhaustive binary block masks')
    from .workflow import commands, workflow
    commands(cmds)
    options=cli.parse_args(argv)
    try:
        if options.action not in ('demo','run'):
            return workflow(options)
        if options.action=='demo':
            with as_file(files(__package__).joinpath('demo.csv')) as p:
                run(p,options)
        else:
            run(options.input,options)
    except (OSError,ValueError,TypeError,KeyError,FloatingPointError) as ex:
        cli.error(str(ex))
