"""Build a portable 1000-ion input package; does not launch native SRIM."""
from pathlib import Path
import copy
import hashlib
import json
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.compounds import species_from_element,get_element
from gsrim.project import DEFAULT,validate


def layer(name,width_um,density,composition):
    return {'name':name,'phase':'solid','thickness_a':width_um*10000.,'density_g_cm3':density,
            'species':[{**species_from_element(s),'amount':n} for s,n in composition]}


def main():
    package=ROOT/'results/remote-srim-handoff-20261101/SRIM_Remote_Benchmark_2026-11-01_1000'
    if package.exists():raise SystemExit('Package exists: preserve it and use a new dated directory for a revision')
    package.mkdir(parents=True)
    partial=json.loads((ROOT/'results/release-0.5-20261101/native-partial-population-audit.json').read_text(encoding='utf-8'))
    reusable={r['name'].split('-')[0] for r in partial if r['first_1000_complete']}
    specs=[]
    def one(ident,ion,target,energy,width,density):
        specs.append((ident,ion,energy,0.,1,[layer(target,width,density,[(target,1)])]))
    for row in [('Q01','H','Si',1,1,2.329),('Q02','H','Si',1000,100,2.329),('Q03','He','Si',1,1,2.329),('Q04','He','Si',1000,100,2.329),('Q05','Ar','Si',1,1,2.329),('Q06','Ar','Si',10,1,2.329),('Q07','Xe','Si',10,1,2.329),('Q08','Xe','Si',100,10,2.329),('Q09','W','W',10,1,19.25),('Q10','Cu','Cu',10,1,8.96),('Q11','He','Sc',4,1,2.985),('Q12','He','Sc',100,10,2.985)]:one(*row)
    one('E01','H','Si',10000,2000,2.329);one('E02','He','Si',10000,1000,2.329)
    one('E03','Fe','Fe',1000,100,7.874);one('E04','Xe','W',1000,100,19.25)
    specs += [('E05','H',1,0.,1,[layer('SiO2',1,2.2,[('Si',1),('O',2)])]),
              ('E06','He',10,0.,1,[layer('SiC',1,3.21,[('Si',1),('C',1)])]),
              ('E07','He',1000,0.,1,[layer('UO2',100,10.97,[('U',1),('O',2)])]),
              ('E08','Ar',100,0.,1,[layer('GaAs',10,5.32,[('Ga',1),('As',1)])])]
    specs += [('G01','H',100,0.,1,[layer('Al',.1,2.7,[('Al',1)])]),
              ('G02','H',100,60.,1,[layer('Al',.1,2.7,[('Al',1)])]),
              ('G03','Ar',10,60.,1,[layer('Si',10,2.329,[('Si',1)])]),
              ('G04','He',100,0.,1,[layer('SiO2',.1,2.2,[('Si',1),('O',2)]),layer('Si',10,2.329,[('Si',1)])])]
    specs += [('C01','Ar',10,0.,2,[layer('Si',1,2.329,[('Si',1)])]),
              ('C02','Xe',100,0.,2,[layer('Si',10,2.329,[('Si',1)])]),
              ('C03','W',10,0.,2,[layer('W',1,19.25,[('W',1)])]),
              ('C04','Ar',100,0.,2,[layer('SiC',10,3.21,[('Si',1),('C',1)])])]
    for row in [('H01','H','Si',25000,10000,2.329),('H02','He','Si',100000,10000,2.329),('H03','Ar','Si',2000,100,2.329),('H04','Ar','Si',40000,100,2.329),('H05','Xe','Si',10000,100,2.329),('H06','Xe','Si',200000,100,2.329)]:one(*row)
    specs.sort(key=lambda x:({'Q':0,'E':1,'H':2,'G':3,'C':4}[x[0][0]],x[0]))
    base=Path('D:/SRIM-MCP/runs/5a8340807972/TRIM.IN').read_text(encoding='cp1252').splitlines()
    entries=[]
    for ident,ion,energy,angle,mode,layers in specs:
        p=copy.deepcopy(DEFAULT);meta=get_element(ion)
        if ion=='H':meta['mass_u']=1.007825
        if ion=='He':meta['mass_u']=4.002603
        p['name']=f'{ident}-{ion}-'+('-'.join(l['name'] for l in layers))+f'-{energy}keV'
        p['ion']={'symbol':ion,**meta,'energy_kev':energy,'angle_deg':angle};p['layers']=layers
        p['run'].update(ions=1000,batch_size=1000,seed=41421,bins=200,mode='cascades' if mode==2 else 'ions',cutoff_ev=1.,max_events=500000)
        p['physics'].update(stopping='auto',stopping_grid_nodes=320);validate(p)
        elements=list({s['symbol']:s for l in layers for s in l['species']}.values())
        n=len(elements);width=sum(l['thickness_a'] for l in layers)
        lines=base[:12]
        lines[2]=f"    {meta['z']:2d}   {meta['mass_u']:.12g}       {energy}       {angle:g}    1000        1     100"
        lines[4]=f'                      {mode}               41421       0'
        lines[6]=f'                          1       1           1       {1 if mode==2 else 0}               0                               0'
        lines[8]=f'"{p["name"]}"       {n}               {len(layers)}'
        lines[10]=f'       5                         0            {width:g}'
        lines += [f"Atom {i} = {s['symbol']:>2} =       {s['z']:2d}  {s['mass_u']:g}" for i,s in enumerate(elements,1)]
        lines += ['Layer   Layer Name /               Width Density    '+' '.join(f"{s['symbol']}({s['z']})" for s in elements), 'Numb.   Description                (Ang) (g/cm3)    Stoich']
        for i,l in enumerate(layers,1):
            amounts={s['symbol']:s['amount'] for s in l['species']}
            lines.append(f' {i}      "{l["name"]}"           {l["thickness_a"]:g}  {l["density_g_cm3"]:g}       '+' '.join(str(amounts.get(s['symbol'],0)) for s in elements))
        lines += ['0  Target layer phases (0=Solid, 1=Gas)',' '.join('0' for _ in layers),'Target Compound Corrections (Bragg)',' '.join('1' for _ in layers)]
        for title,key in [('displacement','displacement_ev'),('lattice binding','lattice_ev'),('surface binding','surface_ev')]:
            lines += [f'Individual target atom {title} energies (eV)','      '+' '.join(f'{s[key]:g}' for s in elements)]
        lines += ['Stopping Power Version (1=2011, 0=2011)',' 0']
        raw=('\r\n'.join(lines)+'\r\n').encode('ascii')
        folder=package/'inputs'/ident;folder.mkdir(parents=True)
        (folder/'TRIM.IN').write_bytes(raw)
        (folder/'project-reference.json').write_text(json.dumps(p,ensure_ascii=False,indent=2),encoding='utf-8')
        entries.append({'id':ident,'name':p['name'],'required_remote':ident not in reusable,'ions':1000,'mode':mode,
            'energy_total_kev':energy,'energy_kev_per_u':energy/meta['mass_u'],'ion':p['ion'],'layers':layers,
            'input_file':f'inputs/{ident}/TRIM.IN','input_sha256':hashlib.sha256(raw).hexdigest(),
            'existing_local_first_1000_complete':ident in reusable})
    assert len(entries)==34 and sum(x['required_remote'] for x in entries)==26
    manifest={'package_version':1,'date':'2026-11-01','target_native_version':'SRIM/TRIM 2013',
        'incident_ions_per_case':1000,'default_seed':41421,'cases':entries,
        'notes':['Total kinetic energies in keV, not keV/u. Widths in TRIM.IN are angstrom.',
                 'These are model-to-model development benchmarks, not independent experimental validation.',
                 'The project-reference max_events is an internal GSRIM budget; it is not a TRIM input and does not certify high-energy GSRIM completion.',
                 'Eight existing interrupted native runs have a verified complete 1..1000 output prefix; only remaining26 are selected by default.']}
    (package/'cases.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    runner=(ROOT/'build/remote_srim_runner.ps1').read_text(encoding='utf-8')
    (package/'run_remote.ps1').write_text(runner,encoding='utf-8-sig')
    (package/'START.cmd').write_bytes(b'@echo off\r\nsetlocal\r\nset /p "TASK_SRIM_DIR=SRIM folder (containing TRIM.exe): "\r\npowershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_remote.ps1" -SrimDirectory "%TASK_SRIM_DIR%"\r\npause\r\n')
    readme='''SRIM remote benchmark / 2026-11-01

This package contains inputs and a sequential runner, not SRIM itself.
Use another Windows PC with a working SRIM/TRIM 2013 installation.
Default: 26 remaining cases, 1000 incident ions each. All34 inputs are included.
Eight earlier local runs already have complete first1000 output histories and are skipped.

1. Extract this ZIP into a short writable path, e.g. D:\\SRIM_Benchmark.
2. Double-click START.cmd and enter the installed SRIM folder containing TRIM.exe.
3. The runner copies runtime files into isolated work folders and runs ONE case at a time.
   It requests hidden windows; SRIM may still show a single window on some installations.
4. Send back the generated SRIM_RESULTS-*.zip. It includes raw inputs, outputs and status.
   Do not send screenshots only. The returned ZIP excludes executables and SRIM Data files.
5. For a clean stop after the current case, create STOP_AFTER_CURRENT.txt beside START.cmd.
   An incomplete case stops the queue automatically; keep and return its files.

PowerShell options (optional):
 powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\\run_remote.ps1 -SrimDirectory D:\\SRIM -AllCases
 powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\\run_remote.ps1 -SrimDirectory D:\\SRIM -CaseId Q04

No administrator privileges or permanent execution-policy changes are required.
The installed SRIM folder is only read, never modified. Existing results are not deleted.
Do not run the same queue twice concurrently. A named mutex rejects a second runner.

The first1000 are for mean/width/CDF and initial model comparisons, not precise rare tails.
Quick mode is for incident ion distributions. Full Cascade cases are separate diagnostics.
TRIM vacancy output is not a final surviving-defect measurement.
All scalar and per-element settings, densities, masses and binding energies are in cases.json
and each inputs/<ID>/TRIM.IN. Preserve them rather than entering different defaults.
'''
    (package/'README.txt').write_text(readme,encoding='utf-8-sig')
    chinese='''先读我：SRIM外机计算包（2026-11-01，每组1000个入射离子）

1. 在另一台装好且能正常运行SRIM/TRIM 2013的Windows电脑上，解压到英文短路径，例如 D:\\SRIM_Benchmark。
2. 双击 START.cmd，输入那台电脑上含TRIM.exe的SRIM安装文件夹路径，然后回车。
3. 默认按顺序跑剩余26组，每次只有一个任务。另8组已有前1000条完整记录，默认跳过；全部34组输入都在inputs里。
4. 原SRIM安装目录只读取，不会被修改；每组输入和运行文件分开保存。窗口默认请求隐藏，旧SRIM在部分电脑上可能仍出现单个窗口。
5. 完成后，将新生成的 SRIM_RESULTS-时间.zip 原样带回来。不要只给截图，也不用把SRIM安装程序或Data目录打包。
6. 想跑完当前一组就停：在START.cmd旁新建空文件 STOP_AFTER_CURRENT.txt。某组中断/超时会自动停止后续队列，已有原始文件会保留。

无需管理员权限，不会永久更改系统脚本策略，不要同时打开两份运行脚本。
全跑34组：参见README.txt的-AllCases命令。想手动设置：参见TASK_LIST.txt、cases.json及inputs/<编号>/TRIM.IN，参数已经配好。
所有能量是单个入射离子的总动能keV，不是keV/u。1000个入射离子用于当前初步比较，不代表极小尾部概率已收敛。
这份包不包含SRIM本体，也没有在本机执行队列。只含输入、清单和顺序运行脚本。
'''
    (package/'先读我.txt').write_text(chinese,encoding='utf-8-sig')
    # Manual task list also works without PowerShell automation.
    table=['ID\tRemote needed\tIon\tTarget/layers\tTotal keV\tAngle deg\tMode\tIons']
    for c in entries:table.append('\t'.join(map(str,[c['id'],'YES' if c['required_remote'] else 'already1000',c['ion']['symbol'],'/'.join(x['name'] for x in c['layers']),c['energy_total_kev'],c['ion']['angle_deg'],'Full cascade' if c['mode']==2 else 'Quick',1000])))
    (package/'TASK_LIST.txt').write_text('\n'.join(table)+'\n',encoding='utf-8-sig')
    zipped=ROOT/'SRIM_Remote_Benchmark_2026-11-01_1000.zip'
    if zipped.exists():raise SystemExit('ZIP exists: do not overwrite it')
    with zipfile.ZipFile(zipped,'w',zipfile.ZIP_DEFLATED) as archive:
        for f in sorted(package.rglob('*')):
            if f.is_file():archive.write(f,Path(package.name)/f.relative_to(package))
    with zipfile.ZipFile(zipped) as archive:assert archive.testzip() is None
    print(json.dumps({'package':str(package),'zip':str(zipped),'cases':34,'required_remote':26,'zip_bytes':zipped.stat().st_size,'zip_sha256':hashlib.sha256(zipped.read_bytes()).hexdigest()}))


if __name__=='__main__':main()
