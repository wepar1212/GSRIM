"""Prepare matched one-element TRIM2013 development cases; never run TRIM here."""
from pathlib import Path
import copy
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.compounds import species_from_element,get_element
from gsrim.project import DEFAULT,validate


def prepare(output):
    # A previously completed native input, preserving line structure and CRLF.
    template=Path('D:/SRIM-MCP/runs/5a8340807972/TRIM.IN').read_text(encoding='cp1252').splitlines()
    specifications=[('Q01','H','Si',1,1,2.329),('Q02','H','Si',1000,100,2.329),
        ('Q03','He','Si',1,1,2.329),('Q04','He','Si',1000,100,2.329),
        ('Q05','Ar','Si',1,1,2.329),('Q06','Ar','Si',10,1,2.329),
        ('Q07','Xe','Si',10,1,2.329),('Q08','Xe','Si',100,10,2.329),
        ('Q09','W','W',10,1,19.25),('Q10','Cu','Cu',10,1,8.96),
        ('Q11','He','Sc',4,1,2.985),('Q12','He','Sc',100,10,2.985)]
    output.mkdir(parents=True,exist_ok=True)
    manifest=[]
    for ident,ion,target,energy,width_um,density in specifications:
        p=copy.deepcopy(DEFAULT);name=f'{ident}-{ion}-{target}-{energy}keV'
        meta=get_element(ion)
        if ion=='H':meta['mass_u']=1.007825
        if ion=='He':meta['mass_u']=4.002603
        p['name']=name;p['ion']={'symbol':ion,**meta,'energy_kev':energy,'angle_deg':0.}
        species=species_from_element(target)
        p['layers']=[{'name':target,'phase':'solid','thickness_a':width_um*10000.,
            'density_g_cm3':density,'species':[species]}]
        p['run'].update(ions=10000,batch_size=1000,seed=41421,bins=200,mode='ions',
                        cutoff_ev=1.,max_events=500000)
        p['physics'].update(stopping='auto',stopping_grid_nodes=320)
        validate(p)
        lines=template.copy()
        lines[2]=f"    {meta['z']:2d}   {meta['mass_u']:.12g}       {energy}       0    10000        1     10000"
        lines[8]=f'"{name}"       1               1'
        lines[10]=f'       5                         0            {width_um*10000:g}'
        lines[12]=f"Atom 1 = {target:>2} =       {species['z']:2d}  {species['mass_u']:g}"
        lines[13]=f"Layer   Layer Name /               Width Density    {target}({species['z']})"
        lines[15]=f' 1      "{target}"           {width_um*10000:g}  {density:g}       1'
        for index,key in [(21,'displacement_ev'),(23,'lattice_ev'),(25,'surface_ev')]:
            lines[index]=f"      {species[key]:g}"
        text='\r\n'.join(lines)+'\r\n'
        dest=output/(name+'.TRIM.IN')
        if dest.exists():raise ValueError('Refusing to overwrite '+str(dest))
        dest.write_bytes(text.encode('ascii'))
        manifest.append({'name':name,'project':p,'trim_input_path':str(dest.resolve()),
            'comparison_limits':['Static amorphous, quick ion-only; no final damage or independent experiment.',
                'Fixed nominal density and software-suggested binding inputs; shared exactly, not certified material parameters.',
                'One seed, 10000 histories; repeated-seed uncertainty not established.']})
    (output/'prepared-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'cases':len(manifest),'output':str(output)}))


if __name__=='__main__':prepare(ROOT/'results/release-0.5-20261101/native-prepared')
