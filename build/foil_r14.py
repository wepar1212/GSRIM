"""Detector sensitivity, Ar/SiC. Vomschee et al. (2025), Fig. 2. Not a new validation."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build.replay_r14 import run_one, require
from gsrim.compounds import species_from_element
from gsrim.diagnostics import beam_coordinates, observe, response_bins
from gsrim.simulation import Simulation
from gsrim.project import validate


def foil_project(seed, ions=200000):
    # Tilt was reported as >9.8 degrees. 10 is a scenario, not a measured angle.
    return dict(schema=1, name="Ar in SiC, 150 keV, acceptance study",
                ion=dict(symbol="Ar", z=18, mass_u=39.948, energy_kev=150., angle_deg=10.),
                layers=[dict(name='SiC', density_g_cm3=3.21, phase='solid', thickness_a=529.,
                             species=[species_from_element(x) for x in ('Si','C')])],
                physics=dict(stopping='solid-local', transport='optical', flight='stratified',
                             scattering='table', stopping_grid_nodes=320),
                run=dict(ions=ions, seed=seed, batch_size=min(ions,10000), bins=160,
                         cutoff_ev=1., max_events=500000, mode='ions', impact_scale=1.,
                         damage='creation', primary_diagnostics=True))


def foil_measurement(sim):
    p = sim.project
    r = np.concatenate(sim.records)
    a = sim.primary_records()
    polar, az = beam_coordinates(a, p['ion']['angle_deg'])
    mask = r[:,0]==2
    # Detector normal parallel to incident beam, far field, neglect beam spot and foil thickness.
    # mm * 1e6 / (m/s) gives ns. No flight through material or photon offset in this term.
    speed = np.sqrt(2*a[mask,1]*1.602176634e-19/(p['ion']['mass_u']*1.66053906660e-27))
    result = {}
    for cone in (None,11.5,2.,.4):
        values = observe(sim,'transmission',cone_deg=cone,edges=np.arange(0.,151.))
        accept = polar[mask] <= (180. if cone is None else cone)
        require(accept.sum()==values['selected'],'angular count')
        if cone is not None:
            flight = 290.e6 / (speed[accept]*np.cos(np.deg2rad(polar[mask][accept])))
            values['flight_ns'] = [response_bins(flight,np.arange(280.,601.),w) for w in (0.,1.,3.)]
        values['median_lattice_keV'] = float(np.median(r[mask,5][accept])/1000) if accept.any() else None
        result[str(cone)] = values
    theta = np.deg2rad(polar[mask])
    phi = np.deg2rad(az[mask])
    visible = polar[mask]<=11.5
    radius = 290.*np.tan(theta[visible])
    edges = np.linspace(-60.,60.,121)
    # A density histogram at detector coordinates, no claim of crystal structure.
    hist = np.histogram2d(radius*np.cos(phi[visible]),radius*np.sin(phi[visible]),bins=(edges,edges))[0]
    require(hist.sum()==visible.sum(),'detector area')
    return dict(seed=p['run']['seed'],source=sim.se_sources[0],views=result,
                plane_counts_xy=hist.astype(int).tolist(),xy_edges_mm=edges.tolist())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--rescore',action='store_true')
    args = ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=args.rescore)
    summaries=[]
    for seed in (141101,141102):
        p=foil_project(seed)
        path=args.out/f'Ar-SiC-{seed}.npz'
        if not args.rescore:
            (args.out/f'Ar-SiC-{seed}.json').write_text(json.dumps(p,indent=2),encoding='utf-8')
            run_one(p,path)
        sim=Simulation.load_checkpoint(path)
        check=validate(p)[0]
        check['run']['batch_size']=sim.project['run']['batch_size']
        require(sim.project==check,'unexpected foil settings')
        row=foil_measurement(sim)
        summaries.append(row)
        print(seed,[(angle,q['selected'],q['selected_mean']) for angle,q in row['views'].items()],flush=True)
    report=dict(scope="Geometric sensitivity only; amorphous SiC, assumed 10 degree tilt and 290 mm distance",
                timing="0, 1 and 3 ns FWHM scenarios; not an instrument calibration",runs=summaries)
    (args.out/'response.json').write_text(json.dumps(report,allow_nan=False),encoding='utf-8')


if __name__=='__main__':
    main()
