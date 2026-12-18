"""Command-line entry point for an offline LIHC signature audit."""
import argparse
import os
import platform
import re
import sys
import tempfile
import time
from pathlib import Path
from importlib.metadata import version
__version__ = '1.0.0'

def safe_name(stem,n):
    return stem if re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,27}',stem) else str(n)+'-gene panel'

def parser():
    p=argparse.ArgumentParser(prog='audit-signature',description=__doc__)
    p.add_argument('--version',action='version',version='%(prog)s '+__version__)
    p.add_argument('--genes',required=True,type=Path,help='UTF-8 text file, one symbol per line')
    p.add_argument('--outdir',required=True,type=Path,help='New or empty output directory')
    p.add_argument('--reference', type=Path, help='Folder containing reference.json (defaults to script folder)')
    return p

def execute(gene_path,outdir,reference=None):
    start=time.perf_counter()
    from importlib import import_module

    _audit_reference = import_module("04_audit_reference")
    find_reference = _audit_reference.find_reference
    load_reference = _audit_reference.load_reference
    parse_genes = _audit_reference.parse_genes
    need = _audit_reference.need
    sha = _audit_reference.sha
    write_json = _audit_reference.write_json
    _audit_pipeline = import_module("07_audit_pipeline")
    run = _audit_pipeline.run
    _audit_report = import_module("08_audit_report")
    markdown = _audit_report.markdown
    _audit_plot = import_module("09_audit_plot")
    diagnostic = _audit_plot.diagnostic
    from threadpoolctl import threadpool_limits
    path=Path(gene_path).expanduser().resolve()
    need(path.is_file(),'The supplied gene file was not found')
    out=Path(outdir).expanduser().resolve()
    need(not out.exists() or (out.is_dir() and not any(out.iterdir())),'Output directory must be new or empty')
    root=find_reference(reference,path)
    need(not out.is_relative_to(root.resolve()),'The reference is read-only. Choose a different output path.')
    data=load_reference(root)
    genes,mapping=parse_genes(path,data['reg'])
    label='Full27' if set(genes)==set(data['info']['targets']) else safe_name(path.stem,len(genes))
    out.parent.mkdir(parents=True,exist_ok=True)
    with threadpool_limits(limits=2),tempfile.TemporaryDirectory(prefix='.sig-',dir=out.parent) as work:
        base=Path(work);stage=base/'audit';stage.mkdir()
        tables,matching,durations=run(data,genes)
        tables['gene_mapping']=mapping
        for name,table in tables.items():
            table.to_csv(stage/(name+'.csv'),index=False,encoding='utf-8-sig',lineterminator='\n')
        write_json(stage/'matching.json',matching)
        old=os.environ.get('MPLCONFIGDIR')
        try:
            if old is None:os.environ['MPLCONFIGDIR']=str(base/'mpl')
            diagnostic(stage,tables,label)
        finally:
            if old is None:os.environ.pop('MPLCONFIGDIR',None)
        markdown(stage,tables,genes,label,data['ref_hash'],matching)
        elapsed=time.perf_counter()-start
        obj=dict(status='PASS',version=__version__,python=platform.python_version(),
            dependencies={k:version(k) for k in ['numpy','pandas','pyarrow','scipy','matplotlib','threadpoolctl']},
            n_genes=len(genes),input_sha256=sha(path),reference_sha256=data['ref_hash'],
            package_sources={q.name:sha(q) for q in sorted(Path(__file__).resolve().parent.glob('*.py'))},
            reference_origin=data['info']['origin'],seeds={'proxy':[106109,106110],
            'checkpoint':list(range(107011,107017)),'shared':107011,'null':list(range(111104,111108))},
            duration_seconds=elapsed,stage_seconds=durations,
            outputs={p.name:sha(p) for p in sorted(stage.iterdir())})
        write_json(stage/'run.json',obj)
        if not out.exists():stage.rename(out)
        else:
            need(not any(out.iterdir()),'Output changed during execution')
            for p in sorted(stage.iterdir(),key=lambda x:x.name=='run.json'):p.rename(out/p.name)
    return tables['summary'].iloc[0]

def main(argv=None):
    p=parser();args=p.parse_args(argv)
    try:
        r=execute(args.genes,args.outdir,args.reference)
    except (ValueError,OSError,KeyError,ArithmeticError,AssertionError,ImportError) as err:
        print('Audit stopped. '+str(err),file=sys.stderr)
        return 2
    print('PASS',r.rating,'genes',r.n_genes,'FWL max error',f'{r.FWL_max_abs_error:.3e}')
    print(args.outdir/'audit_report.md')
    return 0
if __name__=='__main__':sys.exit(main())
