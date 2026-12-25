"""Recheck evidence from the named R14 investigation. No native/simulation runs."""
import argparse
from pathlib import Path
import json
import re
import sys
import zipfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.replay_r14 import require, sha
from gsrim.simulation import Simulation, ENGINE_REVISION

COUNTS={'replay':60,'foil-checked':2,'controls':20,'repeat-light':48}
CHANGED={'gsrim/'+k for k in ('__init__.py','simulation.py','project.py','cli.py','desktop.py',
                             'kernels/transport.cu','output.py','mcp_server.py')}
CHANGED.update(['build/check_markdown_docs.py','CHANGELOG.md','docs/README.md','README.md',
                'docs/NATIVE_DESKTOP.md','docs/MCP.md','tests/test_native_desktop.py'])
ADDED={'gsrim/diagnostics.py','tests/test_precision_r14.py','docs/PRECISION_R14_2026-12-23.md',
       'build/report_precision_r14.py'}
ADDED.update('build/'+s+'_r14.py' for s in ('replay','analyze','reference','audit','foil','controls',
                                             'repeat_light','figure','verify'))


def verify(base):
    require(ENGINE_REVISION==14,'unexpected revision')
    baseline=json.loads((base/'baseline.json').read_text(encoding='utf8'))
    for rel,digest in baseline['files'].items():
        require(sha(ROOT/rel)==digest,'changed reference '+rel)
    changed={rel for rel,digest in baseline['source'].items() if sha(ROOT/rel)!=digest}
    require(changed<=CHANGED,'unexpected R13 source changes '+str(changed-CHANGED))
    name='gsrim/kernels/transport.cu'
    archive,=[ROOT/k for k in baseline['files'] if k.endswith('source-r13.zip')]
    with zipfile.ZipFile(archive) as z:
        old=z.read(name).decode('utf8').splitlines()
    new=(ROOT/name).read_text(encoding='utf8')
    plain=re.sub(r'^#ifdef GSRIM_DIAGNOSTICS\n.*?^#endif\n','',new,flags=re.M|re.S)
    require(plain.replace('const double* moments\n    )','const double* moments)').splitlines()==old,
            'kernel changes outside observer')
    entries={}
    max_error=0.
    for case,n in COUNTS.items():
        paths=sorted((base/case).rglob('*.npz'))
        require(len(paths)==n,case+' count')
        for path in paths:
            s=Simulation.load_checkpoint(path)
            r=np.concatenate(s.records)
            log=s.primary_records()
            e=s.project['ion']['energy_kev']*1000.
            err=float(np.max(np.abs(r[:,4:10].sum(axis=1)/e-1.)))
            max_error=max(max_error,err)
            require(s.engine_revision==14 and s.stopping_signature and s.se_sources and
                    (log is None)==('off' in path.relative_to(base).parts) and
                    s.completed==len(r)==s.project['run']['ions']==(200000 if case=='foil-checked' else 10000)
                    and err<1.e-8 and np.array_equal(r[:,18],np.arange(len(r))) and
                    np.isin(r[:,0],[0,1,2]).all() and not r[:,[9,16,23]].any(),str(path))
            entries[path.relative_to(base).as_posix()]=dict(n=len(r),sha256=sha(path),logged=log is not None,
                max_relative_energy_error=err,signature=s.stopping_signature,source=s.se_sources[0],
                counts=np.bincount(r[:,0].astype(int),minlength=3).tolist())
        print(case,n,'checked',flush=True)
    files=sorted(set(baseline['source'])|ADDED)
    sources={name:sha(ROOT/name) for name in files}
    (base/'sha256-source.json').write_text(json.dumps(sources,indent=2),encoding='utf8')
    dest=base/'source-r14.zip'
    with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for f in files:
            z.write(ROOT/f,f)
        z.write(base/'sha256-source.json','sha256-source.json')
    with zipfile.ZipFile(dest) as z:
        require(z.testzip() is None,'source archive')
        import hashlib
        for f,v in sources.items():
            require(hashlib.sha256(z.read(f)).hexdigest()==v,'source hash '+f)
    artifacts={p.relative_to(base).as_posix():sha(p) for p in sorted(base.rglob('*')) if p.is_file()
               and p.relative_to(base).parts[0] not in ('smoke','foil') and p.suffix!='.npz'
               and p.name not in ('verified-r14.json','verify.log','doc-check.log','preview.png')}
    summary=dict(revision=14,checkpoints=len(entries),histories=sum(v['n'] for v in entries.values()),
                 max_energy_error_relative=max_error,kernel_matches_r13_without_logging=True,
                 source_files=len(sources),changed_r13_sources=sorted(changed),sha256=artifacts,entries=entries)
    (base/'verified-r14.json').write_text(json.dumps(summary,indent=2,allow_nan=False),encoding='utf8')
    print(len(entries),summary['histories'],max_error,len(sources))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    verify(ap.parse_args().base)
