"""Self-contained, offline results with no network requests."""
from . import __version__
from pathlib import Path
from importlib.resources import files
from tempfile import TemporaryDirectory
import hashlib, json, sys, platform
import numpy, pandas, scipy


def export(result, out, *, input_sha256=None):
    """Write to a fresh directory, without overwriting an earlier audit."""
    dest=Path(out)
    if dest.exists():
        raise FileExistsError(f'{dest} exists. Choose a new output directory.')
    dest.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        root=Path(temp)/'output'
        root.mkdir()
        summary=result['summary']
        for k in ['grid','drugs','blocks','patterns','budgets']:
            if result[k] is not None:
                result[k].to_csv(root/(k+'.csv'),index=k=='grid')
        (root/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        payload=dict(s=summary,blocks=result['blocks'].to_dict('records'),grid=result['grid'].values.tolist())
        content=json.dumps(payload,allow_nan=False).replace('<',r'\u003c').replace('>',r'\u003e').replace('&',r'\u0026')
        page=files(__package__).joinpath('report.html').read_text(encoding='utf-8')
        (root/'report.html').write_text(page.replace('@@DATA@@',content),encoding='utf-8')
        meta=dict(software='ReplicateAudit',version=__version__,python=platform.python_version(),
                  numpy=numpy.__version__,pandas=pandas.__version__,scipy=scipy.__version__,
                  input_sha256=input_sha256,
                  files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir())})
        (root/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
        root.rename(dest)
    return dest
