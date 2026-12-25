"""GSRIM MCP server: expose the simulator to MCP-capable agents over stdio.

Run it with:

    python -m gsrim.mcp_server

The server speaks the Model Context Protocol directly (JSON-RPC 2.0, one
newline-delimited JSON message per line) and has no third-party dependency
beyond the packages GSRIM already needs. It deliberately answers
``server/discover`` with "method not found" so clients that prefer the newer
2026 protocol era fall back to the stable 2025 initialize handshake.

Tool groups:

* read-only discovery: gsrim_info, gsrim_list_materials, gsrim_get_element,
  gsrim_list_validation_targets
* setup: gsrim_build_project, gsrim_validate_project, gsrim_stopping
* execution: gsrim_run_simulation, gsrim_simulation_status, gsrim_control,
  gsrim_get_result, gsrim_export
* verification: gsrim_validate_range, gsrim_convergence

All physics warnings from the engine are passed through unchanged: GSRIM is a
research model, not a validated SRIM replacement.
"""
from __future__ import annotations

import copy
import dataclasses
import json
import math
import os
import sys
import threading
import time
import traceback
from pathlib import Path
from typing import Any, Callable, Iterable

from . import __version__

SERVER_NAME = "gsrim"
SERVER_TITLE = "GSRIM - GPU ion transport and recoil cascade simulator"

# Protocol revisions this server can speak. Newest first; the client's offered
# revision is echoed back when it appears here.
PROTOCOL_VERSIONS = (
    "2025-11-25",
    "2025-06-18",
    "2025-03-26",
    "2024-11-05",
    "2024-10-07",
)

INSTRUCTIONS = (
    "GSRIM is a GPU binary-collision Monte Carlo simulator for ion implantation, "
    "recoil cascades, sputtering and escape spectra (research model, not a validated "
    "SRIM replacement). Typical workflow: (1) gsrim_build_project with an ion and up to "
    "8 layers, (2) inspect or adjust the returned project JSON, (3) gsrim_run_simulation "
    "with wait=true for small runs or wait=false for long runs, (4) poll "
    "gsrim_simulation_status, then read gsrim_get_result and/or write files with "
    "gsrim_export. Use gsrim_stopping for a fast electronic-stopping lookup without a "
    "run, gsrim_validate_range to compare against published NIST/ICRU range targets, and "
    "gsrim_convergence to check impact-scale stability. Always report the engine warnings "
    "returned with results; diagnostics marked diagnostic_only are not final results."
)


# ---------------------------------------------------------------------------
# errors and small serialization helpers
# ---------------------------------------------------------------------------

class ToolError(Exception):
    """A user-facing tool failure (reported with isError=true)."""


def _jsonable(value: Any) -> Any:
    """Convert engine/numpy values into strict JSON values (no NaN/Inf)."""
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        return [_jsonable(item) for item in value]
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if value is None or isinstance(value, (bool, int, str)):
        return value
    tolist = getattr(value, "tolist", None)
    if callable(tolist):
        return _jsonable(tolist())
    item = getattr(value, "item", None)
    if callable(item):
        return _jsonable(item())
    return str(value)


def _dumps(value: Any) -> str:
    return json.dumps(_jsonable(value), ensure_ascii=False, allow_nan=False)


def _require(args: dict, key: str) -> Any:
    if key not in args or args[key] is None:
        raise ToolError(f"missing required argument: {key}")
    return args[key]


def _as_dict(value: Any, what: str) -> dict:
    if not isinstance(value, dict):
        raise ToolError(f"{what} must be a JSON object")
    return value


def _as_list(value: Any, what: str) -> list:
    if not isinstance(value, list):
        raise ToolError(f"{what} must be a JSON array")
    return value


def _as_float(value: Any, what: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ToolError(f"{what} must be a number") from exc
    if not math.isfinite(number):
        raise ToolError(f"{what} must be finite")
    return number


def _as_int(value: Any, what: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ToolError(f"{what} must be an integer")
    return value


def _as_bool(value: Any, what: str) -> bool:
    if not isinstance(value, bool):
        raise ToolError(f"{what} must be a boolean")
    return value


# ---------------------------------------------------------------------------
# project / material helpers
# ---------------------------------------------------------------------------

def _elements() -> dict:
    from .compounds import ELEMENTS
    return ELEMENTS


def _default_project() -> dict:
    from .project import DEFAULT
    return copy.deepcopy(DEFAULT)


def _ion_spec(spec: Any) -> dict:
    """Normalize an ion description into a project ion record."""
    spec = _as_dict(spec or {}, "ion")
    elements = _elements()
    symbol = spec.get("symbol", "He")
    if not isinstance(symbol, str) or symbol not in elements:
        raise ToolError(f"unknown ion symbol {symbol!r}; use a symbol from gsrim_list_materials (H..U)")
    record = {
        "symbol": symbol,
        "z": _as_int(spec.get("z", elements[symbol]["z"]), "ion.z"),
        "mass_u": _as_float(spec.get("mass_u", elements[symbol]["mass_u"]), "ion.mass_u"),
        "energy_kev": _as_float(spec.get("energy_kev", 5.0), "ion.energy_kev"),
        "angle_deg": _as_float(spec.get("angle_deg", 0.0), "ion.angle_deg"),
    }
    return record


def _build_layer(spec: Any) -> dict:
    """Build one editable project layer from a compound name or species list."""
    from .compounds import layer_from_compound, layer_from_elements

    if isinstance(spec, str):
        return layer_from_compound(spec)
    spec = _as_dict(spec, "layer")
    thickness = _as_float(spec.get("thickness_a", 2000.0), "layer.thickness_a")
    name = spec.get("name")
    if name is not None and not isinstance(name, str):
        raise ToolError("layer.name must be a string")
    compound = spec.get("compound", spec.get("material"))
    if compound is not None:
        if not isinstance(compound, str):
            raise ToolError("layer.compound must be a string")
        density = spec.get("density_g_cm3")
        if density is not None:
            density = _as_float(density, "layer.density_g_cm3")
        try:
            layer = layer_from_compound(compound, thickness, density)
        except (ValueError, KeyError) as exc:
            raise ToolError(f"invalid layer: {exc}") from exc
    elif spec.get("species") is not None:
        density = spec.get("density_g_cm3")
        if density is None:
            raise ToolError("a layer with an explicit species list also needs density_g_cm3")
        species = _as_list(spec["species"], "layer.species")
        try:
            layer = layer_from_elements(species, thickness, _as_float(density, "layer.density_g_cm3"),
                                        name or "Custom")
        except (ValueError, KeyError) as exc:
            raise ToolError(f"invalid layer: {exc}") from exc
    else:
        raise ToolError("layer needs either 'compound' or 'species'")
    if name:
        layer["name"] = name
    for optional in ('phase','stopping_target'):
        if optional in spec:
            if not isinstance(spec[optional],str):
                raise ToolError(f'layer.{optional} must be a string')
            layer[optional]=spec[optional]
    return layer


def _target_summary(target) -> dict:
    """Structured view of a validated Target (depths in A and nm)."""
    layers = []
    for layer in target.layers:
        species = []
        for item, amount, fraction in zip(layer.species, layer.stoichiometry, layer.fractions):
            species.append({
                "symbol": item.symbol,
                "z": item.z,
                "mass_u": item.mass_u,
                "amount": amount,
                "fraction": fraction,
                "displacement_ev": item.displacement_ev,
                "lattice_ev": item.lattice_ev,
                "surface_ev": item.surface_ev,
            })
        layers.append({
            "thickness_a": layer.thickness_a,
            "thickness_nm": layer.thickness_a / 10.0,
            "density_g_cm3": layer.density_g_cm3,
            "number_density_a3": layer.number_density_a3,
            "species": species,
        })
    return {
        "total_thickness_a": target.thickness_a,
        "total_thickness_nm": target.thickness_a / 10.0,
        "layers": layers,
    }


def _project_summary(project: dict, target) -> dict:
    from .simulation import ENGINE_REVISION

    return {
        "name": project.get("name"),
        "ion": project.get("ion"),
        "run": project.get("run"),
        "physics": project.get("physics"),
        "target": _target_summary(target),
        "engine_revision": ENGINE_REVISION,
    }


def _validate_project(project: Any):
    """Validate a project dict; returns (normalized project, Target)."""
    from .project import validate

    if not isinstance(project, dict):
        raise ToolError("project must be a JSON object")
    try:
        return validate(project)
    except (ValueError, KeyError, TypeError) as exc:
        raise ToolError(f"project validation failed: {exc}") from exc


def _load_project(args: dict, required: bool = True) -> dict | None:
    project = args.get("project")
    path = args.get("project_path")
    if project is None and path:
        if not isinstance(path, str):
            raise ToolError("project_path must be a string")
        try:
            project = json.loads(Path(path).read_text(encoding="utf-8"))
        except OSError as exc:
            raise ToolError(f"cannot read project_path: {exc}") from exc
        except json.JSONDecodeError as exc:
            raise ToolError(f"project_path is not valid JSON: {exc}") from exc
    if project is None:
        if required:
            raise ToolError("provide 'project' (JSON object) or 'project_path'")
        return None
    return _as_dict(project, "project")


# ---------------------------------------------------------------------------
# simulation state
# ---------------------------------------------------------------------------

_STATE_LOCK = threading.RLock()
_SIM = None  # the last/active Simulation in this server process


def _current_sim():
    with _STATE_LOCK:
        if _SIM is None:
            raise ToolError("no simulation has been run in this server process yet; call gsrim_run_simulation first")
        return _SIM


def _sim_running(sim) -> bool:
    thread = getattr(sim, "thread", None)
    return thread is not None and thread.is_alive()


def _ensure_idle(hint: str = "") -> None:
    with _STATE_LOCK:
        if _SIM is not None and _sim_running(_SIM):
            suffix = f" ({hint})" if hint else ""
            raise ToolError(
                "a simulation is already running in this MCP server; wait for it, or pause/cancel it "
                f"with gsrim_control{suffix}"
            )


def _sim_summary(sim, include_stats: bool | None = None) -> dict:
    """Compact status/result summary; stats are skipped while the run is live."""
    running = _sim_running(sim)
    if include_stats is None:
        include_stats = not running
    summary: dict[str, Any] = {
        "status": sim.status,
        "running": running,
        "completed": int(sim.completed),
        "total": int(sim.project["run"]["ions"]),
        "elapsed_s": float(sim.elapsed),
        "error": sim.error,
        "engine_revision": getattr(sim, "engine_revision", None),
        "se_sources": getattr(sim, "se_sources", []),
    }
    timings = sim.timings()
    if timings is not None:
        summary["timings"] = _jsonable(timings)
    if include_stats:
        snapshot = sim.snapshot()
        summary.update({
            "project": snapshot["project"],
            "stats": _jsonable(snapshot["stats"]),
            "warnings": snapshot["warnings"],
            "diagnostic_only": snapshot["diagnostic_only"],
        })
    return summary


def _downsample(values: Iterable, max_points: int) -> list:
    values = list(values)
    if max_points <= 0 or len(values) <= max_points:
        return _jsonable(values)
    stride = math.ceil(len(values) / max_points)
    sampled = values[::stride]
    if values and sampled[-1] != values[-1]:
        sampled.append(values[-1])
    return _jsonable(sampled)


# ---------------------------------------------------------------------------
# tools: discovery
# ---------------------------------------------------------------------------

def _tool_info(args: dict) -> dict:
    from .simulation import AUTOSAVE_PATH, ENGINE_REVISION, ROOT, WARNINGS

    info: dict[str, Any] = {
        "server": SERVER_NAME,
        "title": SERVER_TITLE,
        "version": __version__,
        "engine_revision": ENGINE_REVISION,
        "project_root": str(ROOT),
        "checkpoint_path": str(AUTOSAVE_PATH),
        "protocol_versions": list(PROTOCOL_VERSIONS),
        "modes": ["cascades", "ions"],
        "warnings": WARNINGS[:2],
    }
    try:
        from .scattering import backend

        cp = backend("gpu")
        properties = cp.cuda.runtime.getDeviceProperties(0)
        name = properties["name"]
        if isinstance(name, bytes):
            name = name.decode("utf-8", "replace")
        info["gpu"] = {
            "available": True,
            "name": name,
            "compute_capability": f"{properties['major']}.{properties['minor']}",
            "memory_mb": round(properties["totalGlobalMem"] / (1024 * 1024), 1),
            "driver_version": _jsonable(properties.get("driverVersion")),
        }
    except Exception as exc:  # GPU absence is a normal, reportable state
        info["gpu"] = {"available": False, "error": f"{type(exc).__name__}: {exc}"}
    try:
        from .iaea_stopping import find_iaea_csv
        from .se_tables import iaea_index, nist_index

        iaea_csv = find_iaea_csv()
        info["stopping_data"] = {
            "nist_series": len(nist_index()),
            "iaea_series": len(iaea_index()),
            "iaea_csv": str(iaea_csv) if iaea_csv else None,
            "fallback": "Biersack-Varelas / Lindhard-Scharff analytic models are always available",
        }
    except Exception as exc:
        info["stopping_data"] = {"error": f"{type(exc).__name__}: {exc}"}
    return info


def _tool_list_materials(args: dict) -> dict:
    from .compounds import COMPOUNDS, ELEMENTS
    from .element_defaults import ELEMENT_RECORDS

    query = args.get("query")
    if query is not None and not isinstance(query, str):
        raise ToolError("query must be a string")
    needle = (query or "").strip().lower()
    kind = args.get("kind", "both")
    if kind not in ("both", "compounds", "elements"):
        raise ToolError("kind must be one of: both, compounds, elements")
    limit = _as_int(args.get("limit", 200), "limit")
    if limit < 1:
        raise ToolError("limit must be positive")

    payload: dict[str, Any] = {}
    if kind in ("both", "compounds"):
        compounds = []
        for name in sorted(COMPOUNDS):
            entry = COMPOUNDS[name]
            if needle and needle not in name.lower():
                continue
            compounds.append({
                "key": name,
                "density_g_cm3": entry["density_g_cm3"],
                "species": [{"symbol": item["symbol"], "amount": item["amount"]} for item in entry["species"]],
            })
        payload["compounds"] = compounds[:limit]
        payload["compounds_truncated"] = len(compounds) > limit
    if kind in ("both", "elements"):
        elements = []
        for symbol in sorted(ELEMENTS):
            if needle and needle not in symbol.lower():
                continue
            record = ELEMENT_RECORDS[symbol]
            elements.append({
                "symbol": symbol,
                "z": record["z"],
                "mass_u": record["mass_u"],
                "displacement_ev": record.get("displacement_ev"),
                "lattice_ev": record.get("lattice_ev"),
                "surface_ev": record.get("surface_ev"),
                "displacement_uncertainty_ev": record.get("displacement_uncertainty_ev"),
                "sources": record.get("sources", {}),
            })
        payload["elements"] = elements[:limit]
        payload["elements_truncated"] = len(elements) > limit
    payload["notes"] = [
        "Binding energies are editable starting suggestions, not measured values for every material.",
        "Unknown values are null and must be supplied explicitly before a run can be validated.",
    ]
    return payload


def _tool_get_element(args: dict) -> dict:
    from .element_defaults import ELEMENT_RECORDS, binding_defaults, binding_hint

    symbols = args.get("symbols")
    if symbols is not None:
        if not isinstance(symbols, list) or not all(isinstance(item, str) for item in symbols):
            raise ToolError("symbols must be an array of element symbols")
    else:
        symbol = _require(args, "symbol")
        if not isinstance(symbol, str):
            raise ToolError("symbol must be a string")
        symbols = [symbol]
    if len(symbols) > 118:
        raise ToolError("at most 118 symbols per call")

    out = []
    for symbol in symbols:
        record = ELEMENT_RECORDS.get(symbol)
        if record is None:
            raise ToolError(f"unknown element symbol {symbol!r}; supported symbols are H..U")
        item = {
            "symbol": symbol,
            "z": record["z"],
            "mass_u": record["mass_u"],
            "binding_defaults": binding_defaults(symbol),
            "displacement_uncertainty_ev": record.get("displacement_uncertainty_ev"),
            "sources": record.get("sources", {}),
            "hints": {key: binding_hint(symbol, key, language="en")
                      for key in ("displacement_ev", "lattice_ev", "surface_ev")},
        }
        out.append(item)
    return {"elements": out} if len(out) > 1 else out[0]


def _tool_list_validation_targets(args: dict) -> dict:
    from .validation import VALIDATION_TARGETS

    ion = args.get("ion")
    if ion is not None and not isinstance(ion, str):
        raise ToolError("ion must be a string")
    targets = [dataclasses.asdict(target) for target in VALIDATION_TARGETS]
    if ion:
        targets = [target for target in targets if target["ion_symbol"].lower() == ion.lower()]
        if not targets:
            raise ToolError(f"no validation target for ion {ion!r}")
    return {
        "targets": targets,
        "notes": [
            "Reference values are literature/agency projected ranges (NIST PSTAR/ASTAR, ICRU 49 methods), not SRIM output.",
            "Binary-collision Monte Carlo at the same energy is expected to differ; run gsrim_validate_range for a comparison.",
        ],
    }


# ---------------------------------------------------------------------------
# tools: setup
# ---------------------------------------------------------------------------

def _tool_build_project(args: dict) -> dict:
    project = _default_project()
    name = args.get("name")
    if name is not None:
        if not isinstance(name, str):
            raise ToolError("name must be a string")
        project["name"] = name
    ion = args.get("ion")
    if ion is not None:
        project["ion"] = _ion_spec(ion)
    layers = args.get("layers")
    if layers is not None:
        layers = _as_list(layers, "layers")
        if not layers:
            raise ToolError("layers must not be empty")
        project["layers"] = [_build_layer(spec) for spec in layers]
    run_overrides = args.get("run")
    if run_overrides is not None:
        run_overrides = _as_dict(run_overrides, "run")
        allowed = {"ions", "seed", "batch_size", "bins", "cutoff_ev", "max_events", "mode", "impact_scale", "damage", "primary_diagnostics"}
        unknown = sorted(set(run_overrides) - allowed)
        if unknown:
            raise ToolError(f"unknown run keys {unknown}; allowed keys are {sorted(allowed)}")
        project["run"] = dict(project["run"], **run_overrides)
    physics = args.get("physics")
    if physics is not None:
        physics = _as_dict(physics, "physics")
        unknown = sorted(set(physics) - {"stopping", "scattering", "stopping_grid_nodes", "refine_stopping", "stopping_policy", "transport", "flight"})
        if unknown:
            raise ToolError(f"unknown physics keys {unknown}; allowed keys are scattering, stopping, stopping_grid_nodes, refine_stopping, stopping_policy, transport, flight")
        project["physics"] = dict(project["physics"], **physics)

    validated, target = _validate_project(project)
    return {
        "project": _jsonable(validated),
        "summary": _jsonable(_project_summary(validated, target)),
        "next": "Pass this project to gsrim_run_simulation, or edit the JSON and re-validate with gsrim_validate_project.",
    }


def _tool_validate_project(args: dict) -> dict:
    project = _load_project(args)
    validated, target = _validate_project(project)
    return {
        "valid": True,
        "project": _jsonable(validated),
        "summary": _jsonable(_project_summary(validated, target)),
    }


def _tool_stopping(args: dict) -> dict:
    """Electronic stopping Se(E) for an ion in one material; no GPU run needed."""
    import numpy as np

    from .compounds import layer_from_compound
    from .se_tables import se_for_pair

    material = args.get("material")
    if material is None:
        raise ToolError("material is required, e.g. {\"compound\": \"Si\"} or a compound name string")
    if isinstance(material, str):
        layer = layer_from_compound(material)
    else:
        layer = _build_layer(material)

    raw_energies = args.get("energies_ev")
    if raw_energies is not None:
        raw_energies = _as_list(raw_energies, "energies_ev")
        energies = [_as_float(value, "energies_ev[]") for value in raw_energies]
        unit = "eV"
    else:
        raw_kev = args.get("energies_kev")
        if raw_kev is not None:
            raw_kev = _as_list(raw_kev, "energies_kev")
            energies = [_as_float(value, "energies_kev[]") * 1000.0 for value in raw_kev]
            unit = "keV"
        else:
            center = _ion_spec(args.get("ion") or {})["energy_kev"] * 1000.0
            energies = np.geomspace(max(100.0, center / 100.0), center, 12).tolist()
            unit = "eV"
    if not energies:
        raise ToolError("at least one energy is required")
    if len(energies) > 2000:
        raise ToolError("at most 2000 energies per call")
    if any(value <= 0 for value in energies):
        raise ToolError("all energies must be positive")

    project = _default_project()
    project["name"] = "stopping lookup"
    project["ion"] = _ion_spec(args.get("ion") or {})
    project["layers"] = [layer]
    if args.get('stopping_policy') is not None:
        project['physics']['stopping_policy']=args['stopping_policy']
    validated, target = _validate_project(project)
    target_layer = target.layers[0]
    target_species = [(item.symbol, item.z, item.mass_u, fraction)
                      for item, fraction in zip(target_layer.species, target_layer.fractions)]
    model = args.get("model", "auto")
    if model not in ("auto", "iaea", "solid-fit", "solid-merge", "solid-dpass", "solid-calibrated", "solid-adaptive", "solid-response", "solid-local", "solid-friction", "quality-aware", "biersack-varelas", "lindhard-scharff"):
        raise ToolError("model must be one of: auto, iaea, solid-fit, solid-merge, solid-dpass, solid-calibrated, solid-adaptive, solid-response, solid-local, solid-friction, quality-aware, biersack-varelas, lindhard-scharff")
    grid = np.asarray(energies, dtype=float)
    se, source, provenance = se_for_pair(
        validated["ion"]["symbol"],
        int(validated["ion"]["z"]),
        float(validated["ion"]["mass_u"]),
        target_species,
        target_layer.number_density_a3,
        target_layer.density_g_cm3,
        grid,
        model=model,
        target_name=layer.get('stopping_target',layer.get('name')),
        target_phase=layer.get('phase','solid'),
        return_metadata=True,
        **({'policy_path':project['physics'].get('stopping_policy')} if model=='quality-aware' else {}),
    )
    return {
        "ion": validated["ion"],
        "material": {
            "name": layer.get("name"),
            "density_g_cm3": target_layer.density_g_cm3,
            "number_density_a3": target_layer.number_density_a3,
            "species": [{"symbol": symbol, "z": z, "fraction": fraction}
                        for symbol, z, _mass, fraction in target_species],
        },
        "energies_ev": grid.tolist(),
        "energies_kev": (grid / 1000.0).tolist(),
        "se_ev_per_a": se.tolist(),
        "source": source,
        "stopping_provenance":provenance,
        "energy_input_unit": unit,
        "model": model,
    }


# ---------------------------------------------------------------------------
# tools: execution
# ---------------------------------------------------------------------------

def _tool_run_simulation(args: dict) -> dict:
    global _SIM

    from .simulation import Simulation

    project = _load_project(args)
    if args.get("ions") is not None:
        project = dict(project)
        project["run"] = dict(project["run"], ions=_as_int(args["ions"], "ions"))
    if args.get("batch_size") is not None:
        project = dict(project)
        project["run"] = dict(project["run"], batch_size=_as_int(args["batch_size"], "batch_size"))
    project, _target = _validate_project(project)

    wait = _as_bool(args.get("wait", True), "wait")
    timeout_s = _as_float(args.get("timeout_s", 300.0), "timeout_s")
    if timeout_s <= 0:
        raise ToolError("timeout_s must be positive")

    _ensure_idle()
    simulation = Simulation(project)
    simulation.start()
    with _STATE_LOCK:
        _SIM = simulation

    if not wait:
        return {
            "accepted": True,
            "status": simulation.status,
            "summary": _sim_summary(simulation),
            "next": "Poll gsrim_simulation_status, then read gsrim_get_result or gsrim_export.",
        }

    deadline = time.monotonic() + timeout_s
    while time.monotonic() < deadline and _sim_running(simulation):
        remaining = max(0.02, min(0.5, deadline - time.monotonic()))
        simulation.thread.join(remaining)

    summary = _sim_summary(simulation)
    if _sim_running(simulation):
        summary["note"] = (
            f"still running after wait timeout ({timeout_s:g} s); it keeps running in this server process - "
            "poll gsrim_simulation_status or cancel with gsrim_control"
        )
    else:
        summary["note"] = "run finished; use gsrim_get_result for arrays or gsrim_export for files"
    return {"accepted": True, "summary": summary}


def _tool_simulation_status(args: dict) -> dict:
    with _STATE_LOCK:
        simulation = _SIM
    if simulation is None:
        return {
            "status": "idle",
            "running": False,
            "hint": "no simulation has been run in this server process yet",
        }
    summary = _sim_summary(simulation)
    if _sim_running(simulation):
        summary["note"] = "stats are computed when the run finishes"
    return summary


def _tool_control(args: dict) -> dict:
    action = _require(args, "action")
    simulation = _current_sim()
    try:
        if action == "pause":
            simulation.pause()
        elif action == "resume":
            simulation.start()
        elif action == "cancel":
            simulation.cancel()
        else:
            raise ToolError("action must be one of: pause, resume, cancel")
    except ToolError:
        raise
    except (ValueError, RuntimeError) as exc:
        raise ToolError(f"{action} failed: {exc}") from exc
    if action in ("pause", "cancel"):
        # The engine observes these flags at a batch boundary; give the worker a
        # moment so the reported status reflects the request when possible.
        deadline = time.monotonic() + 2.0
        while time.monotonic() < deadline and simulation.status in ("running", "preparing"):
            simulation.thread.join(0.05) if simulation.thread is not None else time.sleep(0.05)
    return {"action": action, "summary": _sim_summary(simulation, include_stats=False)}


def _tool_get_result(args: dict) -> dict | str:
    from . import output

    simulation = _current_sim()
    sections = args.get("sections", ["stats", "warnings"])
    if isinstance(sections, str):
        sections = [sections]
    sections = _as_list(sections, "sections")
    allowed = {"stats", "warnings", "energy", "profiles", "spectra", "lateral", "summary"}
    unknown = sorted(set(sections) - allowed)
    if unknown:
        raise ToolError(f"unknown sections {unknown}; allowed sections are {sorted(allowed)}")
    max_points = _as_int(args.get("max_points", 64), "max_points")
    if max_points < 2:
        raise ToolError("max_points must be at least 2")

    snapshot = simulation.snapshot()
    result: dict[str, Any] = {
        "status": snapshot["status"],
        "completed": snapshot["completed"],
        "total": snapshot["total"],
        "diagnostic_only": snapshot["diagnostic_only"],
        "engine_revision": snapshot["engine_revision"],
    }
    if "summary" in sections:
        result["summary"] = _sim_summary(simulation)
    if "stats" in sections:
        result["stats"] = _jsonable(snapshot["stats"])
    if "warnings" in sections:
        result["warnings"] = snapshot["warnings"]
    if "energy" in sections:
        result["energy_loss_percent"] = _jsonable(snapshot["stats"]["energy_loss_percent"])
    if "profiles" in sections:
        channels = {}
        for key, values in snapshot["profiles"].items():
            channels[key] = _downsample(values, max_points)
        result["profiles"] = {
            "depth_nm": _downsample(snapshot["depth_nm"], max_points),
            "implant_per_cm": _downsample(snapshot["implant_per_cm"], max_points),
            "channels": channels,
            "note": "sampled to max_points bins; use gsrim_export for full-resolution files",
        }
    if "spectra" in sections:
        result["spectra"] = {
            "energy_ev": _downsample(snapshot["spectra_axes_ev"]["backscattered"], max_points),
            "backscattered": _downsample(snapshot["spectra"]["backscattered"], max_points),
            "transmitted": _downsample(snapshot["spectra"]["transmitted"], max_points),
            "sputtered_energy_ev": _downsample(snapshot["spectra_axes_ev"]["sputtered"], max_points),
            "sputtered": _downsample(snapshot["spectra"]["sputtered"], max_points),
        }
    if "lateral" in sections:
        result["lateral"] = {
            "radius_nm": _downsample(snapshot["lateral_nm"], max_points),
            "stopped_per_ion": _downsample(snapshot["lateral_per_ion"], max_points),
        }

    output_format = args.get("format", "json")
    if output_format == "text":
        if snapshot["status"] != "completed" or snapshot["diagnostic_only"]:
            raise ToolError("text export requires a completed, non-diagnostic result; use format=json for partial runs")
        files = args.get("files") or ["TDATA.txt"]
        files = _as_list(files, "files")
        available = output.text_outputs(snapshot)
        unknown_files = [name for name in files if name not in available]
        if unknown_files:
            raise ToolError(f"unknown text files {unknown_files}; available: {sorted(available)}")
        parts = []
        for name in files:
            parts.append(f"===== {name} =====\n{available[name]}")
        text = "\n".join(parts)
        if len(text) > 200_000:
            text = text[:200_000] + "\n...[truncated at 200000 characters]"
        return text
    if output_format != "json":
        raise ToolError("format must be 'json' or 'text'")
    return result


def _tool_export(args: dict) -> dict:
    import numpy as np

    from . import output
    from .simulation import ROOT

    simulation = _current_sim()
    snapshot = simulation.snapshot()
    if snapshot["status"] != "completed" or snapshot["diagnostic_only"]:
        raise ToolError("export requires a completed, non-diagnostic result")

    directory = args.get("directory")
    if directory is None:
        parent = Path(ROOT) / "results"
    else:
        if not isinstance(directory, str) or not directory.strip():
            raise ToolError("directory must be a nonempty path string")
        parent = Path(directory)
        if not parent.is_absolute():
            parent = Path(ROOT) / parent
    files = args.get("files")
    if files is not None:
        files = _as_list(files, "files")
        if not all(isinstance(name, str) for name in files):
            raise ToolError("files must be an array of text file names")
    include_history = _as_bool(args.get("include_history", False), "include_history")
    records = None
    if include_history and getattr(simulation, "records", None):
        records = np.concatenate(simulation.records)

    try:
        parent.mkdir(parents=True, exist_ok=True)
        primary = simulation.primary_records() if include_history and snapshot.get("primary_diagnostics") else None
        path = output.export_bundle(snapshot, parent, records, files, primary=primary)
    except (OSError, ValueError) as exc:
        raise ToolError(f"export failed: {exc}") from exc
    result = {
        "directory": str(path),
        "files": sorted(item.name for item in path.iterdir()),
        "note": "a new unique directory is created for every export; existing results are never overwritten",
    }
    if _as_bool(args.get("include_plot", True), "include_plot"):
        plot_mode = args.get("plot_mode", "range")
        from .output import PLOT_NAMES

        if not isinstance(plot_mode, str) or plot_mode not in PLOT_NAMES:
            raise ToolError(f"plot_mode must be one of {sorted(PLOT_NAMES)}")
        try:
            plot_path = _render_plot(snapshot, path / "plot.png", plot_mode, "zh", 1600, 1100)
            result["plot"] = {"path": str(plot_path), "mode": plot_mode}
            result["files"] = sorted(item.name for item in path.iterdir())
        except ToolError as exc:
            result["plot_error"] = str(exc)
    return result


# ---------------------------------------------------------------------------
# tools: verification
# ---------------------------------------------------------------------------

def _tool_validate_range(args: dict) -> dict:
    from .validation import VALIDATION_TARGETS, run_range_comparison

    ion = args.get("ion")
    if ion is not None and not isinstance(ion, str):
        raise ToolError("ion must be a string")
    energy = args.get("energy_kev")
    if energy is not None:
        energy = _as_float(energy, "energy_kev")
    ions = _as_int(args.get("ions", 4096), "ions")
    if ions < 100:
        raise ToolError("ions must be at least 100 for a meaningful comparison")
    timeout_s = _as_float(args.get("timeout_s", 240.0), "timeout_s")
    selected = []
    for target in VALIDATION_TARGETS:
        if ion and target.ion_symbol.lower() != ion.lower():
            continue
        if energy is not None and abs(target.energy_kev - energy) > 1e-6:
            continue
        selected.append(target)
    if not selected:
        raise ToolError("no validation target matches the requested ion/energy; see gsrim_list_validation_targets")
    _ensure_idle("gsrim_validate_range runs its own simulations")
    reports = []
    for target in selected:
        reports.append(run_range_comparison(target, ions=ions, timeout_s=timeout_s))
    return {
        "reports": _jsonable(reports),
        "ions_per_case": ions,
        "notes": [
            "ratio_measured_over_reference is the informative quantity; do not rescale GSRIM to force agreement.",
            "Each range comparison uses an isolated temporary checkpoint; application autosaves are preserved.",
        ],
    }


def _tool_convergence(args: dict) -> dict:
    from .validation import convergence_impact_scale, convergence_stopping_grid

    project = _load_project(args, required=False)
    if project is None:
        project = _default_project()
    project, _target = _validate_project(project)
    ions = _as_int(args.get("ions", 1024), "ions")
    if ions < 100:
        raise ToolError("ions must be at least 100")
    parameter=args.get('parameter','impact-scale')
    if parameter not in ('impact-scale','stopping-grid'):
        raise ToolError('parameter must be impact-scale or stopping-grid')
    if parameter=='stopping-grid':
        nodes=[_as_int(value,'nodes[]') for value in _as_list(args.get('nodes',[160,320,640,1280]),'nodes')]
        if len(nodes)<2 or len(set(nodes))!=len(nodes) or any(not 64<=n<=8192 for n in nodes):
            raise ToolError('nodes must contain at least two distinct integers in [64, 8192]')
        _ensure_idle('gsrim_convergence runs its own simulations')
        return {'report':_jsonable(convergence_stopping_grid(project,nodes=nodes,ions=ions)),
                'ions_per_resolution':ions,'interpretation':'Finest-grid numerical comparison; not experimental accuracy.'}
    scales = args.get("scales") or [0.8, 1.0, 1.25]
    scales = _as_list(scales, "scales")
    if len(scales) < 2:
        raise ToolError("scales must contain at least two impact-scale values")
    scales = [_as_float(value, "scales[]") for value in scales]
    _ensure_idle("gsrim_convergence runs its own simulations")
    report = convergence_impact_scale(project, scales=tuple(scales), ions=ions)
    return {
        "report": _jsonable(report),
        "ions_per_scale": ions,
        "interpretation": (
            "relative_range_spread is (max-min)/mean of mean_range_nm across impact scales; "
            "small spreads indicate the geometric impact scale is not dominating the result"
        ),
    }


# ---------------------------------------------------------------------------
# tools: native window (accessibility only)
# ---------------------------------------------------------------------------

def _gui_call(command: str, *, timeout: float = 45.0, **payload) -> dict:
    from . import gui_bridge

    try:
        return gui_bridge.call(command, timeout=timeout, **payload)
    except gui_bridge.GuiBridgeError as exc:
        raise ToolError(str(exc)) from exc


def _tool_gui_open(args: dict) -> dict:
    root = Path(__file__).resolve().parents[1]
    state = _gui_call("open", timeout=90.0, python=sys.executable, root=str(root), wait_s=30)
    return {
        "window": state,
        "note": "The native GSRIM window was located or started in the background. No mouse or keyboard input was sent.",
    }


def _tool_gui_state(args: dict) -> dict:
    return _gui_call("state")


def _tool_gui_set(args: dict) -> dict:
    from . import gui_bridge

    fields = args.get("fields")
    fields = _as_dict(fields, "fields") if fields is not None else {}
    if not fields:
        raise ToolError("fields must contain at least one field to set")
    unknown = sorted(set(fields) - set(gui_bridge.FIELD_KEYS))
    if unknown:
        raise ToolError(f"unknown GUI fields {unknown}; allowed fields are {sorted(gui_bridge.FIELD_KEYS)}")
    normalized: dict[str, str] = {}
    elements = _elements()
    int_fields = {"z", "ions", "seed", "batch_size", "bins", "max_events"}
    for key, value in fields.items():
        if key == "ion":
            symbol = str(value).strip()
            if symbol not in elements:
                raise ToolError(f"unknown ion symbol {symbol!r}; use an element symbol from gsrim_list_materials")
            normalized[key] = symbol
        elif key == "name":
            normalized[key] = str(value)
        elif key in int_fields:
            normalized[key] = str(_as_int(value, key))
        else:
            normalized[key] = repr(_as_float(value, key))
    result = _gui_call("set", fields=normalized)
    return {
        "before": result.get("before"),
        "after": result.get("after"),
        "note": "Values were written with the UI Automation ValuePattern; the mouse cursor, keystrokes and keyboard focus were untouched.",
    }


def _tool_gui_run(args: dict) -> dict:
    wait_s = _as_float(args.get("wait_s", 120.0), "wait_s")
    if not 1 <= wait_s <= 3600:
        raise ToolError("wait_s must be between 1 and 3600 seconds")
    result = _gui_call("run", timeout=wait_s + 45.0, wait_s=wait_s)
    return {
        "finished": result.get("finished", False),
        "elapsed_s": result.get("elapsed"),
        "state": result.get("state"),
        "note": "The start button was pressed with the UI Automation InvokePattern; the mouse cursor and keyboard were not used.",
    }


def _tool_gui_capture(args: dict) -> dict:
    from datetime import datetime

    root = Path(__file__).resolve().parents[1]
    requested = args.get("path")
    if requested is not None:
        if not isinstance(requested, str) or not requested.strip():
            raise ToolError("path must be a nonempty string")
        path = Path(requested)
        if not path.is_absolute():
            path = root / path
    else:
        path = root / "results" / "mcp" / f"gui-{datetime.now():%Y%m%d-%H%M%S}.png"
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ToolError(f"cannot create screenshot directory: {exc}") from exc
    result = _gui_call("capture", path=str(path))
    result["note"] = "Captured with PrintWindow, so the window does not need to be foreground and nothing was brought to front."
    return result


def _tool_gui_load_project(args: dict) -> dict:
    """Write a validated project JSON and load it through the window's open dialog."""
    from datetime import datetime

    project = _load_project(args)
    project, _target = _validate_project(project)
    root = Path(__file__).resolve().parents[1]
    directory = root / "results" / "mcp"
    try:
        directory.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ToolError(f"cannot create project directory: {exc}") from exc
    path = directory / f"gui-input-{datetime.now():%Y%m%d-%H%M%S-%f}.json"
    path.write_text(json.dumps(project, ensure_ascii=False, indent=2), encoding="utf-8")
    result = _gui_call("open_project", timeout=60.0, path=str(path))
    return {
        "project_file": str(path),
        "window": result.get("state"),
        "note": "The project was loaded through the window's own Open project dialog with UI Automation; no mouse or keyboard input was sent.",
    }


def _tool_gui_save_chart(args: dict) -> dict:
    """Save the chart currently shown in the window with the window's own save action."""
    from datetime import datetime

    root = Path(__file__).resolve().parents[1]
    requested = args.get("path")
    if requested is not None:
        if not isinstance(requested, str) or not requested.strip():
            raise ToolError("path must be a nonempty string")
        path = Path(requested)
        if not path.is_absolute():
            path = root / path
    else:
        path = root / "results" / "mcp" / f"gui-chart-{datetime.now():%Y%m%d-%H%M%S}.png"
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ToolError(f"cannot create chart directory: {exc}") from exc
    result = _gui_call("save_chart", timeout=60.0, path=str(path))
    result["note"] = (
        "Saved through the GSRIM window's own Save chart action (chart.image()), so this is the "
        "software-generated chart; the save dialog was filled with UI Automation, not the keyboard."
    )
    return result


# ---------------------------------------------------------------------------
# tools: charts
# ---------------------------------------------------------------------------

def _plot_interpreter() -> str:
    """Prefer the project venv: the chart renderer needs PySide6."""
    root = Path(__file__).resolve().parents[1]
    venv = root / ".venv" / "Scripts" / "python.exe"
    return str(venv) if venv.is_file() else sys.executable


def _render_plot(snapshot: dict, output_path: Path, mode: str, language: str,
                 width: int, height: int, *, ions_only: bool = False) -> Path:
    import subprocess
    import tempfile

    root = Path(__file__).resolve().parents[1]
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    command = [
        _plot_interpreter(), "-m", "gsrim.plot_export",
        "--snapshot", "",
        "--out", str(output_path),
        "--mode", mode,
        "--language", language,
        "--width", str(width),
        "--height", str(height),
    ]
    if ions_only:
        command.append("--ions-only")
    with tempfile.TemporaryDirectory(prefix="gsrim-plot-") as temporary:
        snapshot_path = Path(temporary) / "state.json"
        snapshot_path.write_text(_dumps(snapshot), encoding="utf-8")
        command[command.index("--snapshot") + 1] = str(snapshot_path)
        environment = dict(os.environ)
        environment["PYTHONPATH"] = os.pathsep.join(
            [str(root)] + ([environment["PYTHONPATH"]] if environment.get("PYTHONPATH") else []))
        environment["QT_QPA_PLATFORM"] = "offscreen"
        completed = subprocess.run(
            command, cwd=str(root), env=environment, capture_output=True, text=True,
            encoding="utf-8", errors="replace", timeout=120,
        )
    if completed.returncode != 0:
        tail = (completed.stderr or completed.stdout).strip().splitlines()[-6:]
        raise ToolError("chart rendering failed: " + " | ".join(tail or [f"exit code {completed.returncode}"]))
    if not output_path.is_file():
        raise ToolError("chart rendering produced no file")
    return output_path


def _tool_plot(args: dict) -> dict:
    from datetime import datetime

    from .output import PLOT_NAMES

    simulation = _current_sim()
    mode = args.get("mode", "range")
    if not isinstance(mode, str) or mode not in PLOT_NAMES:
        raise ToolError(f"mode must be one of {sorted(PLOT_NAMES)}")
    language = args.get("language", "zh")
    if language not in ("zh", "en"):
        raise ToolError("language must be 'zh' or 'en'")
    ions_only = _as_bool(args.get("ions_only", False), "ions_only")
    if ions_only and mode != "range":
        raise ToolError("ions_only is only available for mode 'range'")
    width = _as_int(args.get("width", 1600), "width")
    height = _as_int(args.get("height", 1100), "height")
    if not 640 <= width <= 4000 or not 480 <= height <= 4000:
        raise ToolError("width must be 640..4000 and height 480..4000")
    root = Path(__file__).resolve().parents[1]
    requested = args.get("path")
    if requested is not None:
        if not isinstance(requested, str) or not requested.strip():
            raise ToolError("path must be a nonempty string")
        output_path = Path(requested)
        if not output_path.is_absolute():
            output_path = root / output_path
    else:
        suffix = "-ions" if ions_only else ""
        output_path = root / "results" / "mcp" / f"gsrim-{mode}{suffix}-{datetime.now():%Y%m%d-%H%M%S}.png"
    snapshot = simulation.snapshot()
    path = _render_plot(snapshot, output_path, mode, language, width, height, ions_only=ions_only)
    return {
        "path": str(path),
        "mode": mode,
        "ions_only": ions_only,
        "title": ("入射离子分布" if ions_only and language == "zh" else
                  "Implanted ion distribution" if ions_only else
                  PLOT_NAMES[mode][0 if language == "zh" else 1]),
        "width": width,
        "height": height,
        "bytes": path.stat().st_size,
        "renderer": "gsrim.native_plot.ScientificPlot (the same renderer as the desktop chart tab and its plot.png export)",
        "note": "Rendered with the offscreen Qt platform; no window was opened.",
    }


# ---------------------------------------------------------------------------
# tool registry and JSON schemas
# ---------------------------------------------------------------------------

def _object(properties: dict, required: Iterable[str] = (), **extra: Any) -> dict:
    schema = {
        "type": "object",
        "properties": properties,
        "required": list(required),
        "additionalProperties": False,
    }
    schema.update(extra)
    return schema


def _num(description: str, **extra: Any) -> dict:
    schema = {"type": "number", "description": description}
    schema.update(extra)
    return schema


def _int(description: str, **extra: Any) -> dict:
    schema = {"type": "integer", "description": description}
    schema.update(extra)
    return schema


def _str(description: str, **extra: Any) -> dict:
    schema = {"type": "string", "description": description}
    schema.update(extra)
    return schema


def _bool(description: str, **extra: Any) -> dict:
    schema = {"type": "boolean", "description": description}
    schema.update(extra)
    return schema


def _arr(description: str, items: dict, **extra: Any) -> dict:
    schema = {"type": "array", "description": description, "items": items}
    schema.update(extra)
    return schema


def _enum(description: str, values: list, **extra: Any) -> dict:
    schema = {"type": "string", "description": description, "enum": values}
    schema.update(extra)
    return schema


ION_SCHEMA = _object({
    "symbol": _str("Element symbol of the incident ion, e.g. He, H, Si."),
    "z": _int("Atomic number; defaults to the value for symbol."),
    "mass_u": _num("Ion mass in atomic mass units; defaults to the element value."),
    "energy_kev": _num("Incident energy in keV (0.01 .. 25 MeV/u)."),
    "angle_deg": _num("Incidence angle from normal in degrees (0 .. 89.9)."),
})

SPECIES_SCHEMA = _object({
    "symbol": _str("Element symbol."),
    "amount": _num("Stoichiometric amount or fraction (positive)."),
    "displacement_ev": _num("Displacement threshold; defaults to the element suggestion."),
    "lattice_ev": _num("Lattice binding energy; defaults to the element suggestion."),
    "surface_ev": _num("Surface binding energy; defaults to the element suggestion."),
}, required=["symbol", "amount"])

LAYER_SCHEMA = _object({
    "compound": _str("Compound preset name, e.g. Si, SiO2, GaAs, W, Kapton."),
    "material": _str("Alias of compound."),
    "species": _arr("Explicit species list (used when compound is absent).", SPECIES_SCHEMA),
    "thickness_a": _num("Layer thickness in angstrom (default 2000)."),
    "density_g_cm3": _num("Layer density in g/cm3; defaults to the preset density."),
    "name": _str("Layer label."),
    "phase": _enum("Physical phase used to select stopping data.",['solid','gas','liquid','unspecified']),
    "stopping_target": _str("Optional composition-matching stopping material identity."),
})

PROJECT_SCHEMA = _object({
    "schema": _int("Must be 1."),
    "name": _str("Project label (<= 200 characters)."),
    "ion": ION_SCHEMA,
    "layers": _arr("1..8 layers.", LAYER_SCHEMA),
    "run": _object({
        "ions": _int("Histories to simulate (1..1,000,000)."),
        "seed": _int("Random seed."),
        "batch_size": _int("Histories per GPU batch (1..65536)."),
        "bins": _int("Depth bins (20..2000)."),
        "cutoff_ev": _num("Transport cutoff energy in eV (0.1..100)."),
        "max_events": _int("Per-history event limit (100..500000)."),
        "mode": _enum("cascades includes recoil cascades; ions tracks incident ions only.", ["cascades", "ions"]),
        "impact_scale": _num("Geometric impact-scale multiplier (0.5..2)."),
        "primary_diagnostics": _bool("Log primary exits and peak hard transfers. Default off."),
        "damage": _enum("Damage bookkeeping.", ["creation", "kinchin-pease"]),
    }),
    "physics": _object({
        "stopping": _enum("Electronic stopping model.", ["auto", "iaea", "solid-fit", "solid-merge", "solid-dpass", "solid-calibrated", "solid-adaptive", "solid-response", "solid-local", "solid-friction", "quality-aware", "biersack-varelas", "lindhard-scharff", "blend", "bethe"]),
        "stopping_policy": _str("Optional offline quality-aware policy path."),
        "stopping_grid_nodes": _int("Base electronic grid nodes, 64..8192 (default 320)."),
        "refine_stopping": _bool("Refine the energy grid around table knots and curved regions."),
        "transport": _enum("Primary transport. Screened adds a heavy-ion scattering tail. Optical also integrates the hard collision rate.", ["detailed", "condensed", "bohr", "condensed-bohr", "screened", "optical"]),
        "flight": _enum("Solid collision spacing.", ["poisson", "stratified"]),
        "scattering": _enum("Scattering backend.", ["table", "quadrature", "nlh", "adaptive"]),
        "validated": _bool("Ignored; the engine always reports unvalidated."),
    }),
}, required=["schema", "ion", "layers", "run"])


TOOLS: dict[str, dict] = {}
_TOOL_ORDER: list[str] = []


def _register(name: str, title: str, description: str, schema: dict,
              handler: Callable[[dict], Any], read_only: bool = True) -> None:
    TOOLS[name] = {
        "name": name,
        "title": title,
        "description": description,
        "inputSchema": schema,
        "handler": handler,
        "annotations": {
            "title": title,
            "readOnlyHint": read_only,
            "destructiveHint": False,
            "idempotentHint": read_only,
            "openWorldHint": False,
        },
    }
    _TOOL_ORDER.append(name)


_register(
    "gsrim_info",
    "GSRIM environment",
    "Report the GSRIM version, engine revision, project root, checkpoint path, GPU availability "
    "(CUDA device, driver, memory) and the available stopping-data sources. Read-only; use it before "
    "a first simulation to confirm the GPU backend is usable.",
    _object({}),
    _tool_info,
)
_register(
    "gsrim_list_materials",
    "List materials and elements",
    "List the built-in compound presets (Si, SiO2, GaAs, W, Kapton, ...) with their densities and species, "
    "and/or the periodic table entries (z, mass, suggested displacement/lattice/surface energies). "
    "Filter by substring with query. Read-only.",
    _object({
        "query": _str("Case-insensitive substring filter on compound name or element symbol."),
        "kind": _enum("Which inventory to return.", ["both", "compounds", "elements"]),
        "limit": _int("Maximum rows per inventory (default 200)."),
    }),
    _tool_list_materials,
)
_register(
    "gsrim_get_element",
    "Element defaults",
    "Return one element's atomic data and suggested binding energies, with provenance labels and "
    "English hints for values that need material-specific verification. Read-only.",
    _object({
        "symbol": _str("Element symbol such as Si or W."),
        "symbols": _arr("Return several elements in one call.", _str("Element symbol.")),
    }),
    _tool_get_element,
)
_register(
    "gsrim_list_validation_targets",
    "Validation targets",
    "List the published NIST/ICRU projected-range targets used by GSRIM's validation workflow. "
    "Optionally filter by ion. Read-only.",
    _object({"ion": _str("Only return targets for this ion symbol (H, He).")}),
    _tool_list_validation_targets,
)
_register(
    "gsrim_build_project",
    "Build a project",
    "Build and validate a complete simulation project from concise inputs: ion (symbol, energy, angle), "
    "1..8 layers (compound preset or explicit species list, thickness in angstrom, density), run settings "
    "(ions, bins, mode, cutoff, impact scale) and physics model. Returns the validated project JSON and a "
    "human-readable target summary. Start here, then pass the project to gsrim_run_simulation.",
    _object({
        "name": _str("Project label."),
        "ion": ION_SCHEMA,
        "layers": _arr("Layer list; each layer is a compound preset name or a layer object.", LAYER_SCHEMA),
        "run": _object({
            "ions": _int("Histories to simulate (default 256)."),
            "seed": _int("Random seed."),
            "batch_size": _int("Histories per GPU batch."),
            "bins": _int("Depth bins (20..2000)."),
            "cutoff_ev": _num("Transport cutoff energy in eV (0.1..100)."),
            "max_events": _int("Per-history event limit."),
            "mode": _enum("cascades includes recoils; ions tracks incident ions only.", ["cascades", "ions"]),
            "impact_scale": _num("Geometric impact-scale multiplier (0.5..2)."),
            "primary_diagnostics": _bool("Log primary exits and peak hard transfers. Default off."),
            "damage": _enum("Damage bookkeeping.", ["creation", "kinchin-pease"]),
        }),
        "physics": _object({
            "stopping": _enum("Electronic stopping model.", ["auto", "iaea", "solid-fit", "solid-merge", "solid-dpass", "solid-calibrated", "solid-adaptive", "solid-response", "solid-local", "solid-friction", "quality-aware", "biersack-varelas", "lindhard-scharff", "blend", "bethe"]),
            "stopping_policy": _str("Optional offline quality-aware policy path."),
            "stopping_grid_nodes": _int("Base electronic grid nodes, 64..8192 (default 320)."),
            "refine_stopping": _bool("Refine the energy grid around table knots and curved regions."),
            "transport": _enum("Primary transport. Screened adds a heavy-ion scattering tail. Optical also integrates the hard collision rate.", ["detailed", "condensed", "bohr", "condensed-bohr", "screened", "optical"]),
            "flight": _enum("Solid collision spacing.", ["poisson", "stratified"]),
            "scattering": _enum("Scattering backend.", ["table", "quadrature", "nlh", "adaptive"]),
        }),
    }),
    _tool_build_project,
)
_register(
    "gsrim_validate_project",
    "Validate a project",
    "Validate an existing project object or a JSON file path against the GSRIM schema and physics limits. "
    "Returns the normalized project and target summary, or a precise error. Read-only.",
    _object({
        "project": PROJECT_SCHEMA,
        "project_path": _str("Absolute or project-relative path to a project JSON file."),
    }),
    _tool_validate_project,
)
_register(
    "gsrim_stopping",
    "Electronic stopping lookup",
    "Look up electronic stopping power Se(E) in eV/angstrom for an ion in one material without running a "
    "simulation. Takes a material (compound preset or explicit species + density) and energies (eV or keV); "
    "returns the Se grid plus the data source actually used (NIST / IAEA / solid residual / DPASS / Biersack-Varelas / Lindhard-Scharff). "
    "Read-only and fast.",
    _object({
        "ion": ION_SCHEMA,
        "material": _object({
            "compound": _str("Compound preset name, e.g. Si, SiO2, W."),
            "material": _str("Alias of compound."),
            "species": _arr("Explicit species list.", SPECIES_SCHEMA),
            "thickness_a": _num("Unused except for layer construction; default 1000."),
            "density_g_cm3": _num("Density for explicit species."),
            "phase": _enum("Phase for source matching.",['solid','gas','liquid','unspecified']),
            "stopping_target": _str("Optional composition-matching material identity."),
        }),
        "energies_ev": _arr("Energies in eV (positive).", _num("Energy in eV.")),
        "energies_kev": _arr("Energies in keV (positive); alternative to energies_ev.", _num("Energy in keV.")),
        "model": _enum("Stopping model.", ["auto", "iaea", "solid-fit", "solid-merge", "solid-dpass", "solid-calibrated", "solid-adaptive", "solid-response", "solid-local", "solid-friction", "quality-aware", "biersack-varelas", "lindhard-scharff"]),
        "stopping_policy": _str("Optional offline quality-aware policy path."),
    }, required=["material"]),
    _tool_stopping,
)
_register(
    "gsrim_run_simulation",
    "Run a simulation",
    "Run a GSRIM project on the GPU. Takes a validated project (or a project_path), optionally overrides the "
    "number of histories (ions) and batch size, and waits up to timeout_s. With wait=false it returns at once "
    "and the run continues in the server process; poll gsrim_simulation_status. The default 256 histories take "
    "seconds on a CUDA GPU; raise ions for production statistics. Returns status, statistics, warnings, timings "
    "and the electronic-stopping sources used. Not read-only: it performs computation and writes an autosave "
    "checkpoint.",
    _object({
        "project": PROJECT_SCHEMA,
        "project_path": _str("Path to a project JSON file; alternative to project."),
        "ions": _int("Override the number of histories."),
        "batch_size": _int("Override the GPU batch size."),
        "wait": _bool("Block until the run finishes or timeout_s elapses (default true)."),
        "timeout_s": _num("Maximum seconds to wait when wait=true (default 300)."),
    }),
    _tool_run_simulation,
    read_only=False,
)
_register(
    "gsrim_simulation_status",
    "Simulation status",
    "Return the current/last run status, progress, elapsed time, batch timings, error and (when finished) the "
    "full statistics and warnings. Read-only.",
    _object({}),
    _tool_simulation_status,
)
_register(
    "gsrim_control",
    "Control the run",
    "Pause, resume or cancel the current simulation. Pause/resume rely on the engine's batch boundary; cancel "
    "stops as soon as the current GPU batch returns. Not read-only.",
    _object({"action": _enum("Control action.", ["pause", "resume", "cancel"])}, required=["action"]),
    _tool_control,
    read_only=False,
)
_register(
    "gsrim_get_result",
    "Read results",
    "Read the last run's results: statistics and warnings, the exclusive energy-loss ledger, depth profiles "
    "(implant and channel distributions, sampled to max_points), escape spectra and the lateral distribution. "
    "Use format=text for GSRIM's human-readable tables (completed runs only). Read-only.",
    _object({
        "sections": _arr("Sections to return (default [stats, warnings]).",
                         _enum("Section name.", ["stats", "warnings", "energy", "profiles", "spectra", "lateral", "summary"])),
        "max_points": _int("Maximum samples per array (default 64)."),
        "format": _enum("json returns structured data; text returns GSRIM text tables.", ["json", "text"]),
        "files": _arr("Text tables for format=text (default TDATA.txt); e.g. RANGE.txt, IONIZ.txt, DISPLACEMENTS.txt.",
                      _str("Text file name.")),
    }),
    _tool_get_result,
)
_register(
    "gsrim_export",
    "Export results",
    "Write a complete result bundle (project.json, result.json, profiles.csv and the GSRIM text tables: "
    "TDATA, RANGE, IONIZ, PHONON, DISPLACEMENTS, LATERAL, BACKSCAT, TRANSMIT, SPUTTER) into a new unique "
    "directory under the requested parent (default results/). Optionally include the per-history table. "
    "Requires a completed non-diagnostic result. Not read-only.",
    _object({
        "directory": _str("Parent directory for the new bundle; relative paths resolve against the GSRIM root."),
        "files": _arr("Optional subset of text tables to write (TDATA.txt is always written).",
                      _str("Text file name.")),
        "include_history": _bool("Include ION_HISTORY.txt and, if recorded, primary.csv (default false)."),
        "include_plot": _bool("Also render the native scientific chart into plot.png (default true)."),
        "plot_mode": _enum("Chart to render for plot.png.",
                           ["range", "ionization", "phonons", "displacements", "transfer", "lateral",
                            "backscattered", "transmitted", "sputtered", "tracks"]),
    }),
    _tool_export,
    read_only=False,
)
_register(
    "gsrim_validate_range",
    "Validate against references",
    "Run the GSRIM project(s) for published He/H-in-Si projected-range targets (NIST PSTAR/ASTAR, ICRU 49 "
    "style) and report measured range, standard error and the measured/reference ratio. Optionally restrict "
    "to one ion and/or energy. Uses its own simulations; slow on CPU-only hosts. Read-only in the sense that "
    "results are diagnostic and nothing is exported.",
    _object({
        "ion": _str("Ion symbol filter (H or He)."),
        "energy_kev": _num("Energy filter in keV."),
        "ions": _int("Histories per target (default 4096)."),
        "timeout_s": _num("Per-target timeout in seconds (default 240)."),
    }),
    _tool_validate_range,
    read_only=False,
)
_register(
    "gsrim_convergence",
    "Numerical convergence",
    "Re-run the project with geometric impact scales (default) or electronic stopping-grid resolutions. "
    "Report numerical sensitivity using isolated checkpoints; this does not establish experimental accuracy.",
    _object({
        "project": PROJECT_SCHEMA,
        "project_path": _str("Path to a project JSON file."),
        "ions": _int("Histories per scale (default 1024)."),
        "scales": _arr("Impact-scale values (default [0.8, 1.0, 1.25]).", _num("Impact scale.")),
        "parameter": _str("Sweep impact-scale (default) or stopping-grid.",enum=['impact-scale','stopping-grid']),
        "nodes": _arr("Stopping-grid nodes (default [160,320,640,1280]), distinct integers in [64,8192].", _int('Grid nodes.')),
    }),
    _tool_convergence,
    read_only=False,
)
_register(
    "gsrim_gui_open",
    "Open the native window",
    "Locate the running GSRIM desktop window, or start it if it is not open, and return its current input "
    "values. Uses Windows UI Automation only: it does not move the mouse cursor, inject keystrokes, change "
    "keyboard focus or bring the window to the foreground.",
    _object({}),
    _tool_gui_open,
    read_only=False,
)
_register(
    "gsrim_gui_state",
    "Read the native window",
    "Read the values currently shown in the GSRIM desktop window (ion element, atomic number, mass, energy, "
    "angle, run parameters), the status text, the progress bar and the selected result tab. Uses Windows UI "
    "Automation; read-only and generates no input events.",
    _object({}),
    _tool_gui_state,
)
_register(
    "gsrim_gui_set",
    "Fill the native window",
    "Write input values into the running GSRIM desktop window through the UI Automation ValuePattern, for "
    "example fields {\"ion\": \"He\", \"energy_kev\": 20}. Values become visible in the GUI immediately. The "
    "mouse cursor, keystrokes and keyboard focus are never touched, so this is safe while a user works. "
    "Not read-only: it edits the live window state.",
    _object({
        "fields": _object({
            "name": _str("Project/calculation name."),
            "ion": _str("Incident ion element symbol, e.g. He or Ar."),
            "z": _int("Atomic number (normally derived from the element)."),
            "mass": _num("Ion mass in u (displayed as mass)."),
            "energy_kev": _num("Incident energy in keV."),
            "angle_deg": _num("Incidence angle from normal in degrees."),
            "ions": _int("Number of incident histories."),
            "seed": _int("Random seed."),
            "batch_size": _int("Histories per GPU batch."),
            "bins": _int("Depth bins."),
            "cutoff_ev": _num("Transport cutoff energy in eV."),
            "max_events": _int("Maximum events per history."),
            "impact_scale": _num("Geometric impact-scale multiplier."),
        }, required=[]),
    }, required=["fields"]),
    _tool_gui_set,
    read_only=False,
)
_register(
    "gsrim_gui_run",
    "Run from the native window",
    "Press the GSRIM desktop start button using the UI Automation InvokePattern and wait for the run to reach a "
    "terminal status, returning the window status text, progress bar and active tab. No mouse clicks or "
    "keystrokes are sent. Not read-only: it starts a GPU calculation and writes the engine autosave checkpoint.",
    _object({
        "wait_s": _num("Maximum seconds to wait for a terminal status (default 120)."),
    }),
    _tool_gui_run,
    read_only=False,
)
_register(
    "gsrim_gui_capture",
    "Capture the native window",
    "Save a PNG screenshot of the GSRIM desktop window using UI Automation/PrintWindow (works even when the "
    "window is not foreground; nothing is brought to front and no input is generated). Returns the file path and "
    "dimensions. Read-only.",
    _object({"path": _str("Destination PNG path; defaults to results/mcp/gui-<timestamp>.png.")}),
    _tool_gui_capture,
)
_register(
    "gsrim_gui_load_project",
    "Load a project into the window",
    "Load a validated project into the running GSRIM desktop window through its own \"Open project\" dialog "
    "using UI Automation: the file-name field and the Open button are driven through accessibility patterns, "
    "never the mouse or keyboard. The window then visibly shows the ion, target layers, run settings and the "
    "target table. Not read-only.",
    _object({
        "project": PROJECT_SCHEMA,
        "project_path": _str("Path to a project JSON file; alternative to project."),
    }),
    _tool_gui_load_project,
    read_only=False,
)
_register(
    "gsrim_gui_save_chart",
    "Save the window chart",
    "Save the chart currently shown in the GSRIM desktop window with the window's own \"Save chart\" action, "
    "which writes chart.image() — the same PNG the GUI's save button produces. The save dialog is filled through "
    "UI Automation, so the mouse and keyboard are untouched. Read-only with respect to the simulation.",
    _object({"path": _str("Destination PNG path; defaults to results/mcp/gui-chart-<timestamp>.png.")}),
    _tool_gui_save_chart,
)
_register(
    "gsrim_plot",
    "Render a result chart",
    "Render the last run with GSRIM's own scientific chart renderer (gsrim.native_plot.ScientificPlot, the "
    "same drawing code as the desktop chart tab and the plot.png it exports) to a PNG using the offscreen Qt "
    "platform. Modes cover ion/recoil distributions, ionization, phonons, displacements, energy transfer, "
    "lateral spread, escape spectra and ion trajectories. Read-only; writes one PNG.",
    _object({
        "mode": _enum("Chart mode.", ["range", "ionization", "phonons", "displacements", "transfer",
                                      "lateral", "backscattered", "transmitted", "sputtered", "tracks"]),
        "language": _enum("Chart language.", ["zh", "en"]),
        "ions_only": _bool("For mode=range, draw only the incident-ion profile (default false)."),
        "path": _str("Destination PNG path; defaults to results/mcp/gsrim-<mode>-<timestamp>.png."),
        "width": _int("Image width in pixels (default 1600)."),
        "height": _int("Image height in pixels (default 1100)."),
    }),
    _tool_plot,
)


# ---------------------------------------------------------------------------
# protocol handling
# ---------------------------------------------------------------------------

def _tool_definitions() -> list[dict]:
    return [{key: _jsonable(tool[key]) for key in ("name", "title", "description", "inputSchema", "annotations")}
            for tool in (TOOLS[name] for name in _TOOL_ORDER)]


def _call_tool(name: str, arguments: Any) -> str:
    tool = TOOLS.get(name)
    if tool is None:
        raise ToolError(f"unknown tool {name!r}; call tools/list for the available tools")
    if arguments is None:
        arguments = {}
    if not isinstance(arguments, dict):
        raise ToolError("tool arguments must be a JSON object")
    value = tool["handler"](arguments)
    return value if isinstance(value, str) else _dumps(value)


def _tool_result(text: str) -> dict:
    return {"content": [{"type": "text", "text": text}], "isError": False}


def _tool_error(message: str) -> dict:
    return {"content": [{"type": "text", "text": message}], "isError": True}


class GSRIMServer:
    """Minimal MCP stdio server (newline-delimited JSON-RPC 2.0)."""

    def __init__(self, stdin=None, stdout=None):
        self.stdin = stdin if stdin is not None else sys.stdin.buffer
        self.stdout = stdout if stdout is not None else sys.stdout.buffer
        self.initialized = False

    # -- transport ---------------------------------------------------------
    def _send(self, message: dict) -> None:
        data = (json.dumps(message, ensure_ascii=False) + "\n").encode("utf-8")
        self.stdout.write(data)
        self.stdout.flush()

    def _reply(self, message_id: Any, result: Any) -> None:
        self._send({"jsonrpc": "2.0", "id": message_id, "result": _jsonable(result)})

    def _reply_error(self, message_id: Any, code: int, message: str, data: Any = None) -> None:
        error = {"code": code, "message": message}
        if data is not None:
            error["data"] = _jsonable(data)
        self._send({"jsonrpc": "2.0", "id": message_id, "error": error})

    # -- protocol ----------------------------------------------------------
    def handle(self, message: Any) -> None:
        if not isinstance(message, dict):
            self._reply_error(None, -32600, "Invalid Request: expected a JSON-RPC object")
            return
        if message.get("jsonrpc", "2.0") != "2.0":
            self._reply_error(message.get("id"), -32600, "Invalid Request: jsonrpc must be '2.0'")
            return
        method = message.get("method")
        if not isinstance(method, str) or not method:
            self._reply_error(message.get("id"), -32600, "Invalid Request: missing method")
            return
        is_notification = "id" not in message
        message_id = message.get("id")

        if is_notification:
            # notifications/initialized, notifications/cancelled, ... carry no response.
            return

        try:
            if method == "initialize":
                self._handle_initialize(message_id, message.get("params"))
            elif method == "server/discover":
                # Legacy-era server: the client's era probe falls back to the 2025 handshake.
                self._reply_error(message_id, -32601, "Method not found: server/discover (legacy 2025 server)")
            elif method == "ping":
                self._reply(message_id, {})
            elif method == "tools/list":
                self._reply(message_id, {"tools": _tool_definitions()})
            elif method == "tools/call":
                self._handle_tools_call(message_id, message.get("params"))
            elif method == "resources/list":
                self._reply(message_id, {"resources": []})
            elif method == "resources/templates/list":
                self._reply(message_id, {"resourceTemplates": []})
            elif method == "prompts/list":
                self._reply(message_id, {"prompts": []})
            elif method == "logging/setLevel":
                self._reply(message_id, {})
            else:
                self._reply_error(message_id, -32601, f"Method not found: {method}")
        except Exception as exc:  # never take the server down for one request
            traceback.print_exc(file=sys.stderr)
            self._reply_error(message_id, -32603, f"Internal error: {type(exc).__name__}: {exc}")

    def _handle_initialize(self, message_id: Any, params: Any) -> None:
        requested = None
        if isinstance(params, dict):
            requested = params.get("protocolVersion")
        version = requested if requested in PROTOCOL_VERSIONS else PROTOCOL_VERSIONS[0]
        self.initialized = True
        self._reply(message_id, {
            "protocolVersion": version,
            "capabilities": {"tools": {"listChanged": False}},
            "serverInfo": {"name": SERVER_NAME, "title": SERVER_TITLE, "version": __version__},
            "instructions": INSTRUCTIONS,
        })

    def _handle_tools_call(self, message_id: Any, params: Any) -> None:
        if not isinstance(params, dict):
            self._reply_error(message_id, -32602, "Invalid params: tools/call expects an object")
            return
        name = params.get("name")
        if not isinstance(name, str) or not name:
            self._reply_error(message_id, -32602, "Invalid params: missing tool name")
            return
        if name not in TOOLS:
            self._reply_error(message_id, -32602, f"Invalid params: unknown tool {name!r}")
            return
        try:
            text = _call_tool(name, params.get("arguments"))
        except ToolError as exc:
            self._reply(message_id, _tool_error(str(exc)))
            return
        except Exception as exc:
            traceback.print_exc(file=sys.stderr)
            self._reply(message_id, _tool_error(f"{type(exc).__name__}: {exc}"))
            return
        self._reply(message_id, _tool_result(text))

    # -- main loop ---------------------------------------------------------
    def serve(self) -> None:
        while True:
            line = self.stdin.readline()
            if not line:
                break
            line = line.strip()
            if not line:
                continue
            try:
                message = json.loads(line)
            except json.JSONDecodeError as exc:
                self._reply_error(None, -32700, f"Parse error: {exc}")
                continue
            if isinstance(message, list):
                for item in message:
                    self.handle(item)
            else:
                self.handle(message)


def main() -> int:
    server = GSRIMServer()
    try:
        server.serve()
    except KeyboardInterrupt:
        pass
    finally:
        with _STATE_LOCK:
            simulation = _SIM
        if simulation is not None and _sim_running(simulation):
            try:
                simulation.cancel()
                simulation.thread.join(5.0)
            except Exception:
                pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
