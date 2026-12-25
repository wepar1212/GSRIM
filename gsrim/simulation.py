"""GPU batch runner, energy ledger, immutable results and restart files."""
import json
import hashlib
import math
import os
from pathlib import Path
import threading
import time
import numpy as np
from . import ENGINE_REVISION
from .diagnostics import PRIMARY_COLUMNS, check_primary
from .project import validate
from .scattering import backend
from .electronic_stopping import lindhard_scharff_coefficient
from .scatter_table import load_cached_or_build, EPS_NODES, RHO_NODES, EPS_MIN, EPS_MAX, RHO_MIN, RHO_MAX

ROOT=Path(__file__).resolve().parents[1]
AUTOSAVE_PATH=Path(os.environ.get("GSRIM_RESULTS_DIR",str(ROOT/"results"/f"revision-{ENGINE_REVISION}")))/"autosave.npz"
CHANNELS=["implanted","electronic_ev","lattice_ev","displacements","stopped_recoils","transfer_ev"]
DETAIL_CHANNELS=["ion_electronic_ev","recoil_electronic_ev","ion_lattice_ev",
                 "recoil_lattice_ev","ion_transfer_ev","recoil_transfer_ev","primary_knockons"]
LATBINS=64
EBINS=64
NREC=24
NTRACE=48
TPTS=384
WARNINGS=[
    "Research model — not validated against SRIM or experiment; do not use as a process prescription.",
    "ZBL scattering and selected electronic stopping model; source/fallback details are reported separately.",
    "Displacements count creation events, NOT surviving defects. KP/NRT estimation is disabled pending a validated damage partition.",
    "No crystal channeling, annealing, evolving composition, replacement collisions or chemical sputtering.",
    "Finite impact cutoff and scattering-table resolution require convergence testing.",
    "Recoil transport includes planar surface escape/reflection, not a full SRIM defect/replacement model.",
]


def _next_batch(size, seconds, scattering):
    # Expensive direct quadrature can exceed 3 s even on just one warp.
    # Keep up to the normal 4096-history launch for NLH, respecting smaller
    # user limits and the remaining count in the main loop.
    floor=4096 if scattering in ("nlh","adaptive") else 32
    return max(floor,size//2) if seconds>3 and size>floor else size


def _stats_from_records(records, n, project, hist, lateral, spectra, lat_max_a, target, sputter_elements, species_symbols):
    den=max(1,n)
    e0=project["ion"]["energy_kev"]*1000.0
    width=target.thickness_a/project["run"]["bins"]
    implanted_mask=records[:,0]==0
    stopped=records[implanted_mask]
    skewness=kurtosis=None
    # SRIM-like ranges in angstrom then nm
    if len(stopped):
        rp=float(stopped[:,3].mean())
        dRp=float(stopped[:,3].std())
        if dRp>0 and math.isfinite(dRp):
            centered=(stopped[:,3]-rp)/dRp
            squared=centered*centered
            skewness=float(np.mean(squared*centered))
            kurtosis=float(np.mean(squared*squared))
        lat_proj=float(np.mean(np.sqrt(stopped[:,1]**2+stopped[:,2]**2)))
        dLat=float(np.std(np.sqrt(stopped[:,1]**2+stopped[:,2]**2)))
        radial=np.sqrt(stopped[:,1]**2+stopped[:,2]**2+stopped[:,3]**2)
        rad=float(radial.mean()); dRad=float(radial.std())
    else:
        rp=dRp=lat_proj=dLat=rad=dRad=None
    se_ion=float(records[:,4].sum()/den); sp_ion=float(records[:,5].sum()/den)
    se_rec=float(records[:,6].sum()/den); sp_rec=float(records[:,7].sum()/den)
    damage_e=float(records[:,12].sum()/den)
    creation=float(records[:,11].sum()/den)
    sputter_total=float(records[:,13].sum()/den)
    # Per-species sputter yield (device index 0 is ion; target species start at 1)
    sputter_by_element=[]
    if sputter_elements is not None and len(species_symbols)>0:
        # species_symbols[0] is projectile label; sputter_elements indexed by species id
        for idx,y in enumerate(sputter_elements):
            if idx==0: continue
            if idx-1 < len(species_symbols)-1:
                sym=species_symbols[idx]
            else:
                sym=species_symbols[idx] if idx < len(species_symbols) else f"S{idx}"
            if y>0:
                sputter_by_element.append({"symbol":sym,"atoms_per_ion":float(y/den),
                                           "ev_per_atom": None})
    lat_edges=np.linspace(0,lat_max_a,LATBINS+1)
    lat_centers=0.5*(lat_edges[:-1]+lat_edges[1:])/10.0
    lat_norm=lateral/den
    normalized=hist[0]/den/(width*1e-8)
    peak=float(normalized.max())
    # Energy loss fractions of incident energy (like SRIM % energy loss table)
    def pct(x):
        return 100.0*x/e0 if e0>0 else 0.0
    stats={
        "completed": n,
        "implanted": int(np.sum(records[:,0]==0)),
        "backscattered": int(np.sum(records[:,0]==1)),
        "transmitted": int(np.sum(records[:,0]==2)),
        "unresolved_primaries": int(np.sum(records[:,0]==3)),
        "failed_histories": int(np.sum(records[:,16]>0)),
        "vacancies_per_ion": None,
        "displacements_per_ion": creation,
        "kinchin_pease_vacancies_per_ion": None,
        "damage_energy_ev_per_ion": None,
        "cumulative_displacing_transfer_ev_per_ion": damage_e,
        "sputter_yield_front": sputter_total,
        "sputter_by_element": sputter_by_element,
        "recoil_transmitted_per_ion": float(records[:,14].sum()/den),
        "stopped_recoils_per_ion": float(records[:,15].sum()/den),
        "electronic_ev_per_ion": se_ion+se_rec,
        "ionization_ev_per_ion": se_ion+se_rec,
        "ion_ionization_ev_per_ion": se_ion,
        "recoil_ionization_ev_per_ion": se_rec,
        "phonon_ev_per_ion": sp_ion+sp_rec,
        "ion_phonon_ev_per_ion": sp_ion,
        "recoil_phonon_ev_per_ion": sp_rec,
        "lattice_ev_per_ion": sp_ion+sp_rec,
        "escaped_ev_per_ion": float(records[:,8].sum()/den),
        "unresolved_ev_per_ion": float(records[:,9].sum()/den),
        "mean_path_a": float(records[:,19].mean()) if n else None,
        "max_energy_error_ev": float(records[:,17].max()) if n else 0,
        "peak_per_cm": peak,
        "peak_depth_nm": float((np.argmax(normalized)+.5)*width/10) if peak else None,
        "lateral_rms_nm": float(np.sqrt(np.sum(lat_norm*lat_centers**2)/max(lat_norm.sum(),1e-300))) if lat_norm.sum()>0 else None,
        "mean_range_nm": float(rp/10) if rp is not None else None,
        "range_std_nm": float(dRp/10) if dRp is not None else None,
        "mean_range_a": rp,
        "range_straggle_a": dRp,
        "range_skewness": skewness,
        "range_kurtosis": kurtosis,
        "lateral_proj_a": lat_proj,
        "lateral_straggle_a": dLat,
        "radial_a": rad,
        "radial_straggle_a": dRad,
        "mean_range_se_nm": float(stopped[:,3].std(ddof=1)/math.sqrt(len(stopped))/10) if len(stopped)>1 else None,
        "peak_bin_count": int(hist[0].max()),
        "peak_bin_relative_poisson_se": float(1/math.sqrt(hist[0].max())) if peak else None,
        "energy_loss_percent": {
            "ions": {"ionization": pct(se_ion), "phonons": pct(sp_ion),
                     "nuclear_to_recoils": None},
            "recoils": {"ionization": pct(se_rec), "phonons": pct(sp_rec)},
            "escaped": pct(records[:,8].sum()/den),
            "note": "Exclusive energy ledger: ionization + phonons + escaped + unresolved. Cumulative transfers may exceed E0 and are not damage energy.",
            "damage_energy_percent_of_E0": None,
        },
    }
    return stats


class Simulation:
    def __init__(self, project, checkpoint=None, *, checkpoint_path=None):
        self.project,self.target=validate(project)
        self.autosave_path=Path(checkpoint_path) if checkpoint_path is not None else AUTOSAVE_PATH
        self.lock=threading.RLock()
        self.command=threading.Event()
        self.pause_requested=False
        self.cancel_requested=False
        self.status="ready"
        self.error=""
        self.completed=0
        self.elapsed=0.
        self.prepare_seconds=0.
        self.batch_times=[]
        self.kernel_times=[]
        self.batch_counts=[]
        self.records=[]
        self._primary=[] if self.project["run"].get("primary_diagnostics",False) else None
        self.hist=np.zeros((6,self.project["run"]["bins"]))
        self.tracks=np.zeros((NTRACE,TPTS,3))
        self.trackcounts=np.zeros(NTRACE,dtype=np.int32)
        self.lateral=np.zeros(LATBINS)
        self.spectra=np.zeros((3,EBINS))
        self.lat_max_a=200.0
        self.sputter_elements=None
        self.species_symbols=[self.project["ion"]["symbol"]]+list(dict.fromkeys(
            s.symbol for layer in self.target.layers for s in layer.species))
        self.detail_hist=np.zeros((len(DETAIL_CHANNELS)+2*(len(self.species_symbols)-1),
                                   self.project["run"]["bins"]))
        self.detail_complete=True
        self.use_se_table=0
        self.use_table=1
        self.device_se_E=None
        self.device_se_G=None
        self.device_tau_G=None
        self.nse=1
        self.se_sources=[]
        self.stopping_provenance=[]
        self.stopping_signature=None
        self.thread=None
        self.engine_revision=ENGINE_REVISION
        if checkpoint is not None:
            self.engine_revision=checkpoint.get("engine_revision",1)
            self.species_symbols=checkpoint.get("species_symbols",[project["ion"]["symbol"]]+list(dict.fromkeys(s["symbol"] for l in project["layers"] for s in l["species"])))
            self.se_sources=checkpoint.get("se_sources",[])
            self.stopping_provenance=checkpoint.get("stopping_provenance",[])
            self.stopping_signature=checkpoint.get("stopping_signature")
            self.completed=checkpoint["completed"]
            self.records=[checkpoint["records"].copy()]
            if self._primary is not None:
                self._primary.append(checkpoint["primary_log"].copy())
            self.hist=checkpoint["hist"].copy()
            # Older checkpoints may have 8x512 tracks
            tracks=checkpoint["tracks"]
            if tracks.shape[0]==8 and tracks.shape[1]==512:
                self.tracks=np.zeros((NTRACE,TPTS,3))
                for i in range(min(8,NTRACE)):
                    m=min(512,TPTS,checkpoint["trackcounts"][i])
                    self.tracks[i,:m]=tracks[i,:m]
                self.trackcounts=np.zeros(NTRACE,dtype=np.int32)
                self.trackcounts[:8]=checkpoint["trackcounts"][:8]
            else:
                self.tracks=tracks.copy()
                self.trackcounts=checkpoint["trackcounts"].copy()
            self.elapsed=checkpoint["elapsed"]
            if "lateral" in checkpoint: self.lateral=checkpoint["lateral"].copy()
            if "spectra" in checkpoint: self.spectra=checkpoint["spectra"].copy()
            if "lat_max_a" in checkpoint: self.lat_max_a=float(checkpoint["lat_max_a"])
            if "sputter_elements" in checkpoint: self.sputter_elements=checkpoint["sputter_elements"].copy()
            if "detail_hist" in checkpoint:
                self.detail_hist=checkpoint["detail_hist"].copy()
            self.detail_complete=bool(checkpoint.get("detail_complete",self.completed==0))

    def primary_records(self):
        """Separate from the fixed-width transport records. None means logging was off."""
        with self.lock:
            if self._primary is None:
                return None
            return np.concatenate(self._primary) if self._primary else np.empty((0,len(PRIMARY_COLUMNS)))

    def _accept_stopping_data(self, signature, provenance):
        """Never combine histories generated with different stopping tables."""
        if self.completed and self.stopping_signature != signature:
            raise ValueError("Stopping data changed or checkpoint lacks a data fingerprint; restart as a new run")
        self.stopping_signature=signature
        self.stopping_provenance=provenance

    def prepare(self):
        self._prepare_arrays(backend("gpu"))

    def _prepare_arrays(self, cp):
        """Assemble per-project inputs. The matrix checker stacks them before GPU upload."""
        ion=self.project["ion"]
        unique={}
        for layer in self.target.layers:
            for s in layer.species:
                unique[s.z]=s
        species=[[ion["z"],ion["mass_u"],1,0,0]]
        self.species_symbols=[ion.get("symbol","ion")]
        ids={}
        for z,s in unique.items():
            ids[z]=len(species)
            species.append([z,s.mass_u,s.displacement_ev,s.lattice_ev,s.surface_ev])
            self.species_symbols.append(s.symbol)
        medium=self.target
        if self.project['physics'].get('transport')=='optical':
            from .optical_transport import ordered_layers
            medium=ordered_layers(medium)
        ns,nl=len(species),len(medium.layers)
        fractions=np.zeros((nl,ns));bounds=[0.];densities=[]
        for l,layer in enumerate(medium.layers):
            for s,f in zip(layer.species,layer.fractions):
                fractions[l,ids[s.z]]=f
            bounds.append(bounds[-1]+layer.thickness_a)
            densities.append(layer.number_density_a3)
        ls=np.zeros((ns,nl))
        for s,(z,m,*_) in enumerate(species):
            if z<=0: continue
            for l in range(nl):
                acc=0.0
                for t,(zt,*_) in enumerate(species):
                    frac=fractions[l,t]
                    if frac<=0: continue
                    acc+=lindhard_scharff_coefficient(int(z),int(zt),m,densities[l]*frac)
                ls[s,l]=acc
        nodes,weights=np.polynomial.legendre.leggauss(64)
        # The kernel uses the same read-only pointer for either a universal
        # angle table (1) or a species-by-species NLH parameter array (2).
        scattering=self.project["physics"].get("scattering","table")
        use_table={'quadrature':0,'table':1,'nlh':2,'adaptive':2}[scattering]
        stop_model=str(self.project["physics"].get("stopping","iaea")).lower()
        if stop_model=="blend":
            stop_model="biersack-varelas"
        if stop_model not in ("iaea","biersack-varelas","lindhard-scharff","auto","quality-aware","bethe","solid-fit","solid-merge","solid-dpass","solid-calibrated","solid-adaptive","solid-response","solid-local","solid-friction"):
            stop_model="iaea"
        # Build Se(E) tables for every species-layer (ion + targets)
        from .se_tables import default_energy_grid, se_for_pair, build_tau, iaea_index
        e_se=default_energy_grid(float(self.project["run"]["cutoff_ev"]),
                                 max(1e6, ion["energy_kev"]*1000*5),
                                 int(self.project['physics'].get('stopping_grid_nodes',320)))
        # Map device species index -> (symbol,z,mass)
        sp_meta=[(self.species_symbols[0], int(species[0][0]), float(species[0][1]))]
        for i,sym in enumerate(self.species_symbols[1:], start=1):
            sp_meta.append((sym, int(species[i][0]), float(species[i][1])))

        def sample(s,l,grid,knots=None):
            layer=medium.layers[l]
            target_sp=[(t.symbol,t.z,t.mass_u,f) for t,f in zip(layer.species, layer.fractions)]
            sym,z1,m1=sp_meta[s]
            return se_for_pair(
                sym, int(z1), float(m1),
                target_sp,
                layer.number_density_a3,
                layer.density_g_cm3,
                grid,
                model=stop_model,
                target_name=self.project['layers'][l].get('stopping_target',self.project['layers'][l].get('name')),
                target_phase=self.project['layers'][l].get('phase','solid'),
                return_metadata=True,refinement_knots=knots,
                **({'policy_path':self.project['physics'].get('stopping_policy')} if stop_model=='quality-aware' else {}),
            )

        refinement=None
        if self.project['physics'].get('refine_stopping',False):
            from .grid_refinement import refine
            # Untracked recoils cannot affect an ion-only calculation.
            tracked=ns if self.project['run']['mode']=='cascades' else 1
            curves=[lambda grid,knots,s=s,l=l:sample(s,l,grid,knots)[0]
                    for s in range(tracked) for l in range(nl) if sp_meta[s][1]>0]
            e_se,refinement=refine(e_se,curves,ion['energy_kev']*1000.)
            if self.project['physics'].get('transport')=='optical' and ion['z']>2:
                from .optical_transport import refine_optical
                e_se=refine_optical(e_se,ion['energy_kev']*1000.,self.project,medium,
                                    lambda l,x:sample(0,l,x)[0],refinement)
        nse=len(e_se)
        se_grid=np.zeros((ns,nl,nse))
        tau_grid=np.zeros((ns,nl,nse))
        se_sources=[]
        stopping_provenance=[]
        for l in range(nl):
            for s,(sym,z1,m1) in enumerate(sp_meta):
                if z1<=0:
                    continue
                se,src,provenance=sample(s,l,e_se)
                if refinement is not None:
                    provenance['grid_refinement']=refinement
                se_grid[s,l]=se
                tau_grid[s,l]=build_tau(e_se, se)
                se_sources.append(f"{sym}/L{l+1}:{src}")
                stopping_provenance.append({"species_index":s,"layer_index":l,**provenance})
        from .light_ion import transport_table
        self.transport_flags, moments = transport_table(self.project, medium, e_se)
        if self.project['physics'].get('flight') == 'stratified':
            from .iaea_stopping import canonical_phase
            for l, spec in enumerate(self.project['layers']):
                if canonical_phase(spec.get('phase', 'solid')) == 'solid':
                    self.transport_flags |= 256 << l
        if self.transport_flags & 8:
            from .optical_transport import paths
            moments=paths(e_se,se_grid[0],moments,medium,self.project['run']['impact_scale'])
            for meta in stopping_provenance:
                if meta['species_index']==0:
                    meta['hard_encounters']='integrated hazard and terminal collision radius'
        if self.project['physics'].get('transport')=='optical':
            from .optical_transport import virtual_boundaries
            self.transport_flags=virtual_boundaries(self.transport_flags,densities,fractions,se_grid,moments)
        self.device_moments = cp.asarray(moments)
        digest=hashlib.sha256()
        from .scatter_table import TABLE_REVISION, TABLE_QUADRATURE
        if use_table==2:
            from .pair_physics import pair, NLH_SHA, QUALITY_SHA, PAIR_SIZE
            adaptive=scattering=='adaptive'
            pair_data=np.zeros((ns,ns,PAIR_SIZE))
            for i,(sym_i,zi,_) in enumerate(sp_meta):
                labels={}
                for j,(sym_j,zj,_) in enumerate(sp_meta[1:],1):
                    coeff=pair(zi,zj,adaptive)
                    labels[sym_j]='ZBL' if coeff is None else f'NLH-{int(coeff[12])}eV/ZBL-1eV'
                    if {zi,zj}=={8,11}:
                        labels[sym_j]+=' (Na-O erratum, Table I)'
                    if coeff is not None:
                        pair_data[i,j]=coeff
                for item in stopping_provenance:
                    if item['species_index']==i:
                        item.update(nuclear_potentials=labels, nlh_table_sha256=NLH_SHA)
                        if adaptive:
                            item.update(nlh_rms_limit_pct=5.,nlh_quality_sha256=QUALITY_SHA)
            digest.update(pair_data.astype('<f8',copy=False).tobytes())
            if self.project['run']['ions']>=512:
                from .pair_physics import PAIR_GRID_ID, device_table
                digest.update(PAIR_GRID_ID.encode())
                use_table=3
        elif use_table==1:
            digest.update(f'zbl-v{TABLE_REVISION}-{EPS_NODES}x{RHO_NODES}-q{TABLE_QUADRATURE}-lagrange8'.encode())
        if self.transport_flags:
            digest.update(self.transport_flags.to_bytes(4, 'little'))
            digest.update(moments.astype('<f8',copy=False).tobytes())
        for arr in (e_se,se_grid,tau_grid):
            digest.update(np.asarray(arr,dtype='<f8').tobytes())
        digest.update(json.dumps(stopping_provenance,sort_keys=True,ensure_ascii=True).encode())
        self._accept_stopping_data(digest.hexdigest(),stopping_provenance)
        self.lat_max_a=float(max(50.0,0.5*self.target.thickness_a))
        self.device_arrays=[cp.asarray(v,dtype=cp.float64) for v in
            (species,bounds,fractions,densities,ls,(nodes+1)/2,weights/2)]
        self.ns,self.nl=ns,nl
        self.use_table=use_table
        self.use_se_table=0 if stop_model=="lindhard-scharff" else 1
        self.se_sources=se_sources
        self.device_se_E=cp.asarray(e_se)
        self.device_se_G=cp.asarray(se_grid)
        self.device_tau_G=cp.asarray(tau_grid)
        self.nse=nse
        self.device_tracks=cp.asarray(self.tracks)
        self.device_trackcounts=cp.asarray(self.trackcounts)
        self.device_lateral=cp.asarray(self.lateral)
        self.device_spectra=cp.asarray(self.spectra)
        if self.sputter_elements is None or len(self.sputter_elements)!=ns:
            self.sputter_elements=np.zeros(ns)
        self.device_sputter_elements=cp.asarray(self.sputter_elements)
        self.device_detail_hist=cp.asarray(self.detail_hist)
        source=(Path(__file__).parent/"kernels/transport.cu").read_text(encoding="utf-8")
        if use_table==3:
            self.device_stab,self.device_slog_eps,self.device_slog_rho=device_table(
                cp,source,pair_data,sp_meta,*self.device_arrays[-2:])
            self.ne,self.nr=len(self.device_slog_eps),len(self.device_slog_rho)
        elif use_table==1:
            tab=load_cached_or_build(eps_nodes=EPS_NODES,rho_nodes=RHO_NODES,
                                     eps_range=(EPS_MIN,EPS_MAX),rho_range=(RHO_MIN,RHO_MAX),quad_order=TABLE_QUADRATURE)
            self.device_stab=cp.asarray(tab["theta"])
            self.device_slog_eps=cp.asarray(tab["log_eps"])
            self.device_slog_rho=cp.asarray(tab["log_rho"])
            self.ne,self.nr=tab["theta"].shape
        else:
            self.device_stab=cp.asarray(pair_data) if use_table==2 else cp.zeros(1)
            self.device_slog_eps=cp.zeros(2)
            self.device_slog_rho=cp.zeros(2)
            self.ne,self.nr=1,1
        if cp is np:
            # Host assembly for the explicit, batched GPU checker only.
            if use_table not in (1,2):
                raise ValueError('Batched assembly expects a universal table or direct pair quadrature')
            return
        options=("--std=c++11",)
        if self._primary is not None:
            options+=(f"-DGSRIM_DIAGNOSTICS={len(PRIMARY_COLUMNS)}",)
        self.kernel=cp.RawKernel(source,"transport",options=options)
        self.kernel.compile()

    def start(self):
        with self.lock:
            if self.engine_revision != ENGINE_REVISION:
                raise ValueError("Legacy checkpoint is read-only: restart as a new project with the corrected engine")
            if self.project["run"].get("damage","creation") != "creation":
                raise ValueError("KP/NRT estimate is disabled; select displacement creation events")
            if self.thread and self.thread.is_alive():
                raise ValueError("Simulation already running")
            if self.completed>=self.project["run"]["ions"]:
                raise ValueError("Simulation is already complete")
            self.cancel_requested=False;self.pause_requested=False;self.error=""
            self.status="preparing"
            self.thread=threading.Thread(target=self._run,daemon=True)
            self.thread.start()

    def pause(self):
        with self.lock:
            if self.status not in ("running","preparing"):
                raise ValueError("No running simulation to pause")
            self.pause_requested=True

    def cancel(self):
        with self.lock:
            self.cancel_requested=True

    def _run(self):
        started=time.monotonic();base_elapsed=self.elapsed
        try:
            began=time.monotonic()
            self.prepare()
            with self.lock:
                self.prepare_seconds=time.monotonic()-began
                self.batch_times=[];self.kernel_times=[];self.batch_counts=[]
            cp=backend("gpu")
            run=self.project["run"];ion=self.project["ion"]
            with self.lock:self.status="running"
            while self.completed<run["ions"]:
                if self.cancel_requested or self.pause_requested:
                    with self.lock:self.status="cancelled" if self.cancel_requested else "paused"
                    break
                count=min(run["batch_size"],run["ions"]-self.completed)
                record=cp.zeros((count,NREC));hist=cp.zeros(self.hist.shape,dtype=cp.float64)
                args=(np.int32(count),np.int32(self.completed),np.uint64(run["seed"]),
                      np.int32(self.ns),np.int32(self.nl),np.int32(run["bins"]),np.int32(run["max_events"]),
                      np.float64(ion["energy_kev"]*1000),np.float64(math.radians(ion["angle_deg"])),
                      np.float64(run["cutoff_ev"]),np.float64(run["impact_scale"]),
                      np.int32(run["mode"]=="cascades"),np.int32(self.use_table),np.float64(self.lat_max_a),
                      np.int32(getattr(self,"use_se_table",0)),
                      *self.device_arrays,
                      self.device_stab,self.device_slog_eps,self.device_slog_rho,
                      np.int32(self.ne),np.int32(self.nr),
                      self.device_se_E,self.device_se_G,self.device_tau_G,np.int32(self.nse),
                      record,hist,self.device_tracks,self.device_trackcounts,
                      self.device_lateral,self.device_spectra,np.int32(LATBINS),np.int32(EBINS),
                      self.device_sputter_elements,self.device_detail_hist,
                      np.int32(self.transport_flags),self.device_moments)
                if self._primary is not None:
                    primary=cp.zeros((count,len(PRIMARY_COLUMNS)),dtype=cp.float64)
                    args+=(primary,)
                tick=time.monotonic()
                begin=cp.cuda.Event();finish=cp.cuda.Event()
                begin.record()
                self.kernel(((count+31)//32,),(32,),args)
                finish.record()
                cpu_record=record.get();cpu_hist=hist.get()
                if self._primary is not None:
                    cpu_primary=primary.get()
                    check_primary(cpu_primary,cpu_record,self.project,self.completed)
                finish.synchronize()
                duration=time.monotonic()-tick
                kernel_seconds=cp.cuda.get_elapsed_time(begin,finish)/1e3
                with self.lock:
                    self.batch_times.append(duration);self.kernel_times.append(kernel_seconds)
                    self.batch_counts.append(count)
                    self.records.append(cpu_record);self.hist+=cpu_hist;self.completed+=count
                    if self._primary is not None:
                        self._primary.append(cpu_primary)
                    self.tracks=self.device_tracks.get();self.trackcounts=self.device_trackcounts.get()
                    self.lateral=self.device_lateral.get();self.spectra=self.device_spectra.get()
                    self.sputter_elements=self.device_sputter_elements.get()
                    self.detail_hist=self.device_detail_hist.get()
                    self.elapsed=base_elapsed+time.monotonic()-started
                if not np.all(np.isfinite(cpu_record)):
                    raise RuntimeError("Non-finite state in a history; results are not valid")
                # Event/stack overflow is recorded per history; the run continues and
                # is marked error only after all requested ions finish.
                if np.max(cpu_record[:,17])>max(1e-5,ion["energy_kev"]*1e-5):
                    raise RuntimeError("Energy accounting failed; results are not valid")
                # A partial warp still waits for its slowest history. Repeatedly
                # halving below a warp can serialize thousands of long cascades.
                run["batch_size"]=_next_batch(run["batch_size"],duration,self.project["physics"].get("scattering"))
                if self.completed%(max(1,run["batch_size"])*10)==0:
                    self.save_checkpoint(self.autosave_path)
            with self.lock:
                if self.completed==run["ions"] and self.status=="running":
                    records=np.concatenate(self.records) if self.records else np.zeros((0,NREC))
                    nfail=int(np.sum(records[:,16]>0)) if len(records) else 0
                    if nfail:
                        self.status="error"
                        self.error=(f"{nfail}/{self.completed} histories hit a transport limit or invalid numerical state. "
                                    f"Distributions include incomplete contributions and are diagnostic only — "
                                    f"inspect numerical inputs and event/stack limits before treating as final.")
                    else:
                        self.status="completed"
        except Exception as exc:
            with self.lock:
                self.status="error";self.error=f"{type(exc).__name__}: {exc}"
        finally:
            with self.lock:self.elapsed=base_elapsed+time.monotonic()-started
            try:self.save_checkpoint(self.autosave_path)
            except Exception as exc:
                with self.lock:self.error += f"; checkpoint failed: {exc}"

    def snapshot(self):
        with self.lock:
            records=np.concatenate(self.records) if self.records else np.zeros((0,NREC))
            n=self.completed
            stats=_stats_from_records(records,n,self.project,self.hist,self.lateral,self.spectra,
                                      self.lat_max_a,self.target,self.sputter_elements,self.species_symbols)
            diagnostic_only=(self.engine_revision!=ENGINE_REVISION or stats["failed_histories"]>0 or self.status=="error")
            if diagnostic_only:
                for key in ("peak_per_cm","peak_depth_nm","mean_range_nm","range_std_nm","mean_range_se_nm",
                            "mean_range_a","range_straggle_a","range_skewness","range_kurtosis",
                            "displacements_per_ion","vacancies_per_ion","sputter_yield_front"):
                    stats[key]=None
            width=self.target.thickness_a/self.project["run"]["bins"]
            den=max(1,n)
            normalized=self.hist[0]/den/(width*1e-8)
            lat_edges=np.linspace(0,self.lat_max_a,LATBINS+1)
            lat_centers=0.5*(lat_edges[:-1]+lat_edges[1:])/10.0
            energy_centers=(np.arange(EBINS)+0.5)/EBINS*(self.project["ion"]["energy_kev"]*1000)
            sputter_centers=(np.arange(EBINS)+0.5)/EBINS*1000.0
            warnings=WARNINGS.copy()
            if self.project["physics"].get("transport")=="optical":
                warnings.append("Heavy primary flight integrates energy-dependent hard collisions and mean peripheral losses. Light primaries retain condensed Bohr transport.")
            elif self.project["physics"].get("transport")=="screened":
                warnings.append("Screened heavy-primary impact disk and small-angle diffusion. Light primaries use condensed Bohr transport. Recoils remain discrete.")
            elif self.project["physics"].get("transport","detailed") != "detailed":
                warnings.append("Experimental moment transport applies to primary H/He only. Heavy ions and recoils retain discrete BCA.")
            if any(x.get('grid_refinement',{}).get('capped') for x in self.stopping_provenance):
                warnings.append("Stopping grid refinement reached a limit. Check interpolation near sharp changes.")
            if self.project["physics"]["stopping"]=="solid-friction":
                warnings.append("Experimental H/He friction transfer below 4 keV/u uses related materials. Donor coverage does not establish target-specific accuracy.")
            if self.project["physics"]["stopping"]=="solid-local":
                warnings.append("Experimental solid constraints and material corrections. NIST blending, inferred units and sparse slow ion data need independent validation.")
            if self.project["physics"]["stopping"]=="solid-response":
                warnings.append("Experimental velocity response for H/He and compounds through Z=92. Heavy ions on elemental targets retain solid-adaptive. Sparse chemical classes, extrapolations and mass stopping unit inferences require validation.")
            if self.project["physics"]["stopping"]=="solid-adaptive":
                warnings.append("Adaptive solid stopping uses energy-dependent BV and DPASS predictions through Z=92. Sparse low-energy evidence limits range accuracy.")
            if self.project["physics"]["stopping"] in ("solid-dpass","solid-calibrated"):
                warnings.append("Experimental DPASS elemental prior for solids, Z <= 92. Outside 1 keV/u to 1 GeV/u the prior is extrapolated.")
            if self.project["physics"]["stopping"] in ("solid-fit","solid-merge"):
                warnings.append("Experimental solid-element stopping fit for Z <= 92. Extrapolations and Bragg addition require separate checks.")
            if self.project['physics'].get('flight') == 'stratified':
                warnings.append("Experimental stratified collision spacing in solids. This is not a crystal lattice.")
            if max(self.project['ion']['z'], *(s.z for layer in self.target.layers for s in layer.species)) > 92:
                warnings.append("Transuranium inputs use reference isotope masses and placeholder defaults. No experimental accuracy certification.")
            if diagnostic_only:warnings.append("DIAGNOSTIC ONLY: legacy or failed histories are included. Dose inference and CSV export are disabled.")
            if self.project["physics"].get("scattering")=="adaptive":
                warnings=[w for w in warnings if not w.startswith("ZBL scattering")]
                warnings.append("Adaptive nuclear scattering uses the 10 or 30 eV NLH fit domain when the reported screening RMS error is at most 5%. Other pairs retain ZBL. This is not a range accuracy bound.")
            if self.project["physics"].get("scattering")=="nlh":
                warnings=[w for w in warnings if not w.startswith("ZBL scattering")]
                warnings.append("Experimental NLH above 10 eV pair potential, joined to ZBL at 1 eV. Pairs beyond Z=92 retain ZBL.")
            elif self.project["physics"].get("scattering","table")!="table":
                warnings.append("Scattering uses full quadrature (slower, verification mode).")
            if self.project["run"]["mode"]=="ions":
                warnings.append("Ion-only mode deposits recoil energy locally; sputtering and cascades are not computed.")
            if self.project["run"].get("damage","creation")=="kinchin-pease":
                warnings.append("Vacancies/Ion uses Kinchin–Pease from damage energy — an upper-bound estimate, not a defect census.")
            if self.status!="completed":warnings.append("Partial run: not a final result.")
            return {"status":self.status,"error":self.error,"completed":n,"total":self.project["run"]["ions"],
                "elapsed_s":self.elapsed,"project":self.project,"stats":stats,"warnings":warnings,
                "engine_revision":self.engine_revision,"diagnostic_only":diagnostic_only,
                "primary_diagnostics":self._primary is not None,
                "se_sources":self.se_sources,
                "stopping_provenance":self.stopping_provenance,
                "stopping_signature":self.stopping_signature,
                "depth_nm":((np.arange(len(normalized))+.5)*width/10).tolist(),
                "depth_a":((np.arange(len(normalized))+.5)*width).tolist(),
                "profiles":dict(zip(CHANNELS,(self.hist/den).tolist())),
                "detail_profiles":self._detail_profiles(den),
                "implant_per_cm":normalized.tolist(),
                "lateral_nm":lat_centers.tolist(),
                "lateral_per_ion":(self.lateral/den).tolist(),
                "spectra_ev":energy_centers.tolist(),
                "spectra_axes_ev":{"backscattered":energy_centers.tolist(),"transmitted":energy_centers.tolist(),"sputtered":sputter_centers.tolist()},
                "spectra":{
                    "backscattered":(self.spectra[0]/den).tolist(),
                    "transmitted":(self.spectra[1]/den).tolist(),
                    "sputtered":(self.spectra[2]/den).tolist(),
                },
                "tracks":[self.tracks[i,:self.trackcounts[i]].tolist() for i in range(NTRACE) if self.trackcounts[i]>0]}

    def _detail_profiles(self,den):
        """Never synthesize ion/recoil splits for older aggregate checkpoints."""
        if not self.detail_complete:
            return {}
        nt=(self.detail_hist.shape[0]-len(DETAIL_CHANNELS))//2
        names=DETAIL_CHANNELS+["stopped_"+s for s in self.species_symbols[1:1+nt]]+[
            "displaced_"+s for s in self.species_symbols[1:1+nt]]
        return dict(zip(names,(self.detail_hist/den).tolist()))

    def timings(self):
        with self.lock:
            counts=np.asarray(self.batch_counts,dtype=float)
            wall=np.asarray(self.batch_times,dtype=float)
            kernel=np.asarray(self.kernel_times,dtype=float)
            if counts.size==0:return None
            steady=slice(1 if counts.size>2 else 0,None)
            ions=float(counts[steady].sum());wall_sum=float(wall[steady].sum());kernel_sum=float(kernel[steady].sum())
            records=np.concatenate(self.records) if self.records else np.zeros((0,NREC))
            events=float(records[:,10].sum())
            return {"prepare_s":self.prepare_seconds,"batches":int(counts.size),
                "steady_batches":int(counts[steady].size),"ions_measured":int(ions),
                "total_ions":int(counts.sum()),
                "median_batch_wall_s":float(np.median(wall[steady])),
                "median_batch_kernel_s":float(np.median(kernel[steady])),
                "total_kernel_s":float(kernel.sum()),"events":int(events),
                "ions_per_s_wall":ions/wall_sum if wall_sum>0 else None,
                "ions_per_s_kernel":ions/kernel_sum if kernel_sum>0 else None,
                "events_per_s_kernel":events/float(kernel.sum()) if kernel.sum()>0 else None}

    def save_checkpoint(self,path):
        path=Path(path)
        path.parent.mkdir(parents=True,exist_ok=True)
        with self.lock:
            records=np.concatenate(self.records) if self.records else np.zeros((0,NREC))
            se=self.sputter_elements if self.sputter_elements is not None else np.zeros(1)
            data=dict(engine_revision=np.array(self.engine_revision),
                species_symbols=np.array(json.dumps(self.species_symbols)),se_sources=np.array(json.dumps(self.se_sources)),
                stopping_provenance=np.array(json.dumps(self.stopping_provenance)),
                stopping_signature=np.array(self.stopping_signature or ''),
                project=np.array(json.dumps(self.project)),completed=np.array(self.completed),
                elapsed=np.array(self.elapsed),records=records,hist=self.hist.copy(),
                tracks=self.tracks.copy(),trackcounts=self.trackcounts.copy(),
                lateral=self.lateral.copy(),spectra=self.spectra.copy(),
                lat_max_a=np.array(self.lat_max_a),sputter_elements=se.copy())
            data["detail_hist"]=self.detail_hist.copy()
            data["detail_complete"]=np.array(self.detail_complete)
            if self._primary is not None:
                data["primary_log"]=self.primary_records()
                data["primary_columns"]=np.asarray(PRIMARY_COLUMNS)
        temporary=path.with_suffix(".tmp.npz")
        np.savez_compressed(temporary,**data)
        temporary.replace(path)

    @classmethod
    def load_checkpoint(cls,path):
        with np.load(path,allow_pickle=False) as data:
            project=json.loads(str(data["project"]))
            validate(project)
            state={key:data[key] for key in ("records","hist","tracks","trackcounts")}
            state["engine_revision"]=int(data["engine_revision"]) if "engine_revision" in data else 1
            if state["engine_revision"]>ENGINE_REVISION:raise ValueError("Checkpoint requires a newer engine")
            for key in ("species_symbols","se_sources","stopping_provenance"):
                if key in data:state[key]=json.loads(str(data[key]))
            if 'stopping_signature' in data:state['stopping_signature']=str(data['stopping_signature']) or None
            for key in ("lateral","spectra","sputter_elements"):
                if key in data: state[key]=data[key]
            if "detail_hist" in data:
                nt=len({s["z"] for layer in project["layers"] for s in layer["species"]})
                detail=data["detail_hist"]
                if detail.shape!=(len(DETAIL_CHANNELS)+2*nt,project["run"]["bins"]) or not np.isfinite(detail).all():
                    raise ValueError("Invalid checkpoint detailed profiles")
                state["detail_hist"]=detail
                state["detail_complete"]=bool(data["detail_complete"]) if "detail_complete" in data else False
            if "lat_max_a" in data: state["lat_max_a"]=float(data["lat_max_a"])
            state["completed"]=int(data["completed"]);state["elapsed"]=float(data["elapsed"])
            rec_cols=state["records"].shape[1] if state["records"].ndim==2 else 0
            if (not 0<=state["completed"]<=project["run"]["ions"]
                or state["records"].shape[0]!=state["completed"]
                or rec_cols != NREC
                or state["hist"].shape!=(6,project["run"]["bins"])):
                raise ValueError("Invalid checkpoint dimensions")
            if state["tracks"].shape!=(NTRACE,TPTS,3) or state["trackcounts"].shape!=(NTRACE,):
                raise ValueError("Unsupported trajectory dimensions in checkpoint")
            if np.any(state["trackcounts"]<0) or np.any(state["trackcounts"]>TPTS):raise ValueError("Invalid track lengths")
            logged=project["run"].get("primary_diagnostics",False)
            if logged!=("primary_log" in data) or logged!=("primary_columns" in data):
                raise ValueError("Inconsistent primary diagnostics in checkpoint")
            if logged:
                if state["engine_revision"]<14 or not np.array_equal(data["primary_columns"],PRIMARY_COLUMNS):
                    raise ValueError("Unsupported primary diagnostic schema")
                state["primary_log"]=data["primary_log"]
                check_primary(state["primary_log"],state["records"],project)
            for key,shape in (("lateral",(LATBINS,)),("spectra",(3,EBINS))):
                if key in state and state[key].shape!=shape:raise ValueError("Invalid checkpoint profile shape")
            for key in ("records","hist","tracks","lateral","spectra"):
                if key not in state:continue
                if not np.all(np.isfinite(state[key])):raise ValueError("Nonfinite checkpoint")
            return cls(project,state)
