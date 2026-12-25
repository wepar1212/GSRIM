"""CLI entry points: python -m gsrim.cli <command>."""
import argparse
import copy
import json
import sys
from pathlib import Path
from .project import DEFAULT, validate
from .simulation import Simulation
from .validation import VALIDATION_TARGETS, run_range_comparison, convergence_impact_scale, convergence_stopping_grid


def cmd_run(args):
    project = json.loads(Path(args.project).read_text(encoding="utf-8")) if args.project else copy.deepcopy(DEFAULT)
    if args.ions is not None:
        project["run"]["ions"] = args.ions
    if args.batch is not None:
        project["run"]["batch_size"] = args.batch
    if getattr(args, 'primary_diagnostics', None) is not None:
        project['run']['primary_diagnostics'] = args.primary_diagnostics
    if args.stopping is not None or args.stopping_policy is not None:
        if args.stopping is not None:
            project['physics']['stopping']=args.stopping
        if args.stopping_policy is not None:
            project['physics']['stopping_policy']=str(args.stopping_policy)
    for key in ('transport','flight','scattering','refine_stopping'):
        value = getattr(args,key,None)
        if value is not None:
            project['physics'][key] = value
    validate(project)
    sim = Simulation(project, checkpoint_path=getattr(args,'checkpoint',None))
    sim.start()
    sim.thread.join()
    snap = sim.snapshot()
    if args.output:
        Path(args.output).write_text(json.dumps(snap, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": snap["status"],
        "error": snap["error"],
        "stats": snap["stats"],
        "timings": sim.timings(),
    }, ensure_ascii=False, indent=2))
    return 0 if snap["status"] == "completed" else 1


def cmd_observe(args):
    import numpy as np
    from .diagnostics import observe, write_primary_csv
    try:
        sim = Simulation.load_checkpoint(args.checkpoint)
        result = observe(sim, args.kind, cone_deg=args.cone_deg, floor_nm=args.floor_nm,
                         fwhm=args.fwhm, edges=args.edges)
        if args.history_csv:
            write_primary_csv(args.history_csv, sim.primary_records(), np.concatenate(sim.records), sim.project)
        text = json.dumps(result, indent=2, allow_nan=False)
        if args.output:
            with args.output.open('x', encoding='utf-8') as out:
                out.write(text + '\n')
        else:
            print(text)
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(f"Observation failed: {exc}", file=sys.stderr)
        return 1


def cmd_validate(args):
    selected = []
    for t in VALIDATION_TARGETS:
        if args.ion and t.ion_symbol.lower() != args.ion.lower():
            continue
        if args.target and t.target_symbol.lower() != args.target.lower():
            continue
        if args.energy and abs(t.energy_kev - args.energy) > 1e-6:
            continue
        selected.append(t)
    if not selected:
        print("No matching validation targets", file=sys.stderr)
        return 2
    reports = []
    for t in selected:
        print(f"Running {t.ion_symbol} in {t.target_symbol} @ {t.energy_kev:g} keV ...", flush=True)
        reports.append(run_range_comparison(t, ions=args.ions, timeout_s=args.timeout, stopping=args.stopping,stopping_policy=args.stopping_policy))
    text = json.dumps(reports, ensure_ascii=False, indent=2)
    print(text)
    if args.output:
        Path(args.output).parent.mkdir(parents=True, exist_ok=True)
        Path(args.output).write_text(text + "\n", encoding="utf-8")
    return 0


def cmd_convergence(args):
    project = json.loads(Path(args.project).read_text(encoding="utf-8")) if args.project else DEFAULT
    report = (convergence_stopping_grid(project,nodes=args.nodes,ions=args.ions)
              if args.parameter=='stopping-grid' else convergence_impact_scale(project, ions=args.ions))
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if args.output:
        Path(args.output).parent.mkdir(parents=True, exist_ok=True)
        Path(args.output).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(prog="gsrim", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Run a simulation project")
    p_run.add_argument("--project", type=Path)
    p_run.add_argument("--ions", type=int)
    p_run.add_argument("--batch", type=int)
    p_run.add_argument("--output", type=Path)
    p_run.add_argument("--checkpoint", type=Path)
    p_run.add_argument('--primary-diagnostics', action=argparse.BooleanOptionalAction, default=None,
                       help='Log primary exits, paths and largest nuclear transfers in the checkpoint')
    p_run.add_argument("--scattering", choices=["table", "quadrature", "nlh", "adaptive"])
    p_run.add_argument("--transport", choices=["detailed", "condensed", "bohr", "condensed-bohr", "screened", "optical"])
    p_run.add_argument("--flight", choices=["poisson", "stratified"])
    p_run.add_argument('--stopping',choices=['auto','iaea','solid-fit','solid-merge','solid-dpass','solid-calibrated','solid-adaptive','solid-response','solid-local','solid-friction','quality-aware','biersack-varelas','lindhard-scharff','bethe'])
    p_run.add_argument('--refine-stopping',action=argparse.BooleanOptionalAction,default=None,
                       help='Resolve table knots and refine the stopping energy grid')
    p_run.add_argument('--stopping-policy',type=Path)
    p_run.set_defaults(func=cmd_run)

    obs = sub.add_parser('observe', help='Evaluate an observation separately from a logged checkpoint')
    obs.add_argument('--checkpoint', type=Path, required=True)
    obs.add_argument('--kind', choices=['depth','transmission','reflection'], required=True)
    obs.add_argument('--cone-deg', type=float, help='Exit half-angle around beam or reversed beam')
    obs.add_argument('--floor-nm', type=float, default=0., help='Minimum depth from original surface')
    obs.add_argument('--fwhm', type=float, default=0., help='Gaussian response FWHM in nm (depth) or keV (exit)')
    obs.add_argument('--edges', type=float, nargs='+', help='Ascending bin edges in nm or keV')
    obs.add_argument('--output', type=Path, help='New observation JSON file')
    obs.add_argument('--history-csv', type=Path, help='New CSV of all primary histories before selection')
    obs.set_defaults(func=cmd_observe)

    p_val = sub.add_parser("validate", help="Compare against published range targets")
    p_val.add_argument("--ion")
    p_val.add_argument("--target", help="Target element symbol")
    p_val.add_argument("--stopping", default="auto",
                       choices=['auto','iaea','solid-fit','solid-merge','solid-dpass','solid-calibrated','solid-adaptive','solid-response','solid-local','solid-friction','quality-aware','biersack-varelas','lindhard-scharff','bethe'])
    p_val.add_argument('--stopping-policy',type=Path)
    p_val.add_argument("--energy", type=float, help="keV")
    p_val.add_argument("--ions", type=int, default=8192)
    p_val.add_argument("--timeout", type=float, default=180.0)
    p_val.add_argument("--output", type=Path)
    p_val.set_defaults(func=cmd_validate)

    p_c = sub.add_parser("convergence", help="Numerical convergence check")
    p_c.add_argument("--project", type=Path)
    p_c.add_argument("--ions", type=int, default=2048)
    p_c.add_argument('--parameter',choices=['impact-scale','stopping-grid'],default='impact-scale')
    p_c.add_argument('--nodes',type=int,nargs='+',default=[160,320,640,1280])
    p_c.add_argument("--output", type=Path)
    p_c.set_defaults(func=cmd_convergence)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
