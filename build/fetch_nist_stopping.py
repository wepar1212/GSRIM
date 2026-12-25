"""Download selected STAR tables using live option IDs and verified body labels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import hashlib
import html
import json
from pathlib import Path
import re
import sys
import urllib.parse
import urllib.request
import subprocess

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.nist_stopping import inspect_material, _parse_file, NIST_DIR, MATERIAL_TITLES, _ROW
from gsrim.compounds import ELEMENTS

OPTION_LABELS={'SiO2':'Silicon Dioxide','Water':'Water, Liquid','Water_vapor':'Water Vapor',
               'Nylon':'Nylon, type 6 and type 6/6','PVC':'Polyvinyl Chloride',
               'Polyethylene':'Polyethylene','Polypropylene':'Polypropylene',
               'Polystyrene':'Polystyrene','Teflon':'Polytetrafluoroethylene (Teflon',
               'Mylar':'Polyethylene Terephthalate (Mylar)'}
HEADERS={'User-Agent':'Mozilla/5.0','Content-Type':'application/x-www-form-urlencoded'}


def retrieve(url,data=None):
    request=urllib.request.Request(url,data=data,headers=HEADERS)
    try:
        return urllib.request.urlopen(request,timeout=25).read().decode('utf-8')
    except OSError:
        cmd = ['curl', '-fsSL', '--max-time', '35', '--retry', '2']
        if data is not None:
            cmd.extend(['--data',data.decode('ascii')])
        return subprocess.check_output([*cmd,url]).decode('utf8')


def fetch_one(job):
    program,tag,code,out=job
    url='https://physics.nist.gov/cgi-bin/Star/ap_table-t.pl'
    fields={'prog':program,'matno':code,'ShowDefault':'on'}
    body=urllib.parse.urlencode(fields).encode('ascii')
    text=retrieve(url,body)
    if 'STOP(e)' not in text:
        fields['Energies']=''
        text=retrieve(url,urllib.parse.urlencode(fields).encode('ascii'))
    path=out/f'{program}_{code}_{tag}.html'
    temporary=path.with_suffix('.html.candidate')
    temporary.write_text(text,encoding='utf-8')
    title=inspect_material(temporary,'H' if program=='PSTAR' else 'He',tag)
    parsed = _parse_file(temporary)
    if parsed is None:
        raise ValueError('No numeric stopping table: '+str(path))
    rows = [tuple(map(float, m.groups())) for m in _ROW.finditer(text)]
    if len(rows) != len(parsed[0]) or any(min(e, se, total, csda, rp) <= 0 or sn < 0
            or rp > csda*1.001 or (i and e <= rows[i-1][0]) or
            abs((se+sn)/total - 1) > .002 for i,(e,se,sn,total,csda,rp) in enumerate(rows)):
        raise ValueError('Inconsistent STAR energy, stopping or range columns: '+str(path))
    # Failed responses never overwrite a previously accepted table.
    temporary.replace(path)
    return {'file':str(path),'material_id':code,'verified_material_title':title,
            'n':len(rows),'max_relative_total_error':max(abs((r[1]+r[2])/r[3]-1) for r in rows),
            'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'url':url,
            'post_parameters':fields}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--materials',nargs='+',choices=sorted(OPTION_LABELS),default=['SiO2'])
    parser.add_argument('--output',type=Path,default=NIST_DIR)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--missing-elements',action='store_true',
                        help='Use live elemental entries absent from the local installation')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    args.manifest.parent.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for program in ['PSTAR','ASTAR']:
        url=f'https://physics.nist.gov/PhysRefData/Star/Text/{program}-t.html'
        text=retrieve(url)
        (args.manifest.parent/(program+'-official-material-options.html')).write_text(text,encoding='utf-8')
        options={html.unescape(label).strip():code for code,label in
                 re.findall(r'<option\s+value=[\"\']?(\d+)[\"\']?[^>]*>([^<]+)',text,re.I)}
        if args.missing_elements:
            for tag,element in ELEMENTS.items():
                code = f"{element['z']:03d}"
                if code not in options.values() or tag not in MATERIAL_TITLES:
                    continue
                filename = f'{program}_{code}_{tag}.html'
                if (NIST_DIR/filename).exists() or (args.output/filename).exists():
                    continue
                jobs.append((program,tag,code,args.output))
            continue
        for tag in args.materials:
            label=OPTION_LABELS[tag]
            if label not in options:
                raise ValueError('Official material option missing: '+label)
            jobs.append((program,tag,options[label],args.output))
    failures=[]
    records=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        work=[(job,pool.submit(fetch_one,job)) for job in jobs]
        for (program,tag,code,_),future in work:
            try:
                records.append(future.result())
            except (ValueError,OSError,subprocess.SubprocessError) as exc:
                failures.append(dict(program=program,tag=tag,code=code,error=str(exc)))
    args.manifest.write_text(json.dumps({'retrieved_utc':datetime.now(timezone.utc).isoformat(),
                                       'tables':records,'rejected':failures},ensure_ascii=False,indent=2),encoding='utf-8')
    for record in records:
        print(record['file'],record['verified_material_title'])
    if failures:
        raise SystemExit(f'{len(failures)} rejected STAR responses, see the manifest')


if __name__=='__main__':
    main()
