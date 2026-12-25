"""Accessibility-only control channel to the running native GSRIM window.

The bridge drives Qt widgets through Windows UI Automation (UIA): it reads
values with ``ValuePattern``, writes them with ``ValuePattern.SetValue`` and
presses buttons with ``InvokePattern``. It never moves the mouse cursor,
injects keystrokes or changes keyboard focus, so an interactive user keeps
working while an agent inspects or fills the window.

The UIA work happens in a small PowerShell helper (``gui_uia.ps1``) because the
Windows UI Automation client is a COM/.NET API; the MCP server only exchanges
JSON with it. Windows-only, matching GSRIM's supported desktop platform.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

SCRIPT = Path(__file__).with_name("gui_uia.ps1")

FIELD_KEYS = (
    "name",
    "ion",
    "z",
    "mass",
    "energy_kev",
    "angle_deg",
    "ions",
    "seed",
    "batch_size",
    "bins",
    "cutoff_ev",
    "max_events",
    "impact_scale",
)

# Localized widget labels, sent as UTF-8 JSON so the PowerShell helper stays ASCII.
LABELS = {
    "name": ["计算名称", "Calculation name"],
    "z": ["原子序数", "Atomic number"],
    "mass": ["质量 (u)", "Mass (u)"],
    "energy_kev": ["能量 (keV)", "Energy (keV)"],
    "angle_deg": ["入射角 (°，相对法线)", "入射角", "Angle (° from normal)", "Angle ("],
    "ions": ["入射离子数", "Incident histories"],
    "seed": ["随机种子", "Random seed"],
    "batch_size": ["每批历史数", "Batch size"],
    "bins": ["深度分箱数", "Depth bins"],
    "cutoff_ev": ["截止能量 (eV)", "Cutoff (eV)"],
    "max_events": ["历史事件上限", "Max events / history"],
    "impact_scale": ["碰撞范围系数", "Impact scale"],
}

# Regex (Python side of the regex is not used; passed to PowerShell -match) for
# terminal status text in either UI language.
STATUS_TERMINAL = "完成|Completed|失败|Failed|Stopped|已停止|Paused|已暂停"


class GuiBridgeError(RuntimeError):
    """The native window could not be reached or the bridge failed."""


def available() -> bool:
    return os.name == "nt" and SCRIPT.is_file()


def _powershell() -> str:
    return shutil.which("powershell") or os.path.join(
        os.environ.get("SystemRoot", r"C:\Windows"),
        "System32", "WindowsPowerShell", "v1.0", "powershell.exe",
    )


def call(command: str, *, timeout: float = 45.0, **payload) -> dict:
    """Run one bridge command and return its JSON result."""
    if not available():
        raise GuiBridgeError("controlling the native GSRIM window requires Windows and gui_uia.ps1")
    request = {"command": command, "labels": LABELS, "status_terminal": STATUS_TERMINAL, **payload}
    try:
        completed = subprocess.run(
            [
                _powershell(), "-NoProfile", "-NonInteractive", "-Sta",
                "-ExecutionPolicy", "Bypass", "-File", str(SCRIPT),
                "-Json", json.dumps(request, ensure_ascii=False),
            ],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except subprocess.TimeoutExpired as exc:
        raise GuiBridgeError(f"GUI bridge timed out after {timeout:g} seconds") from exc
    lines = [line for line in completed.stdout.splitlines() if line.strip()]
    if not lines:
        detail = completed.stderr.strip()[:800] or f"exit code {completed.returncode}"
        raise GuiBridgeError(f"GUI bridge returned no result: {detail}")
    try:
        result = json.loads(lines[-1])
    except json.JSONDecodeError as exc:
        raise GuiBridgeError(f"GUI bridge returned invalid JSON: {lines[-1][:300]}") from exc
    if not result.get("ok", False):
        raise GuiBridgeError(result.get("error") or "GUI bridge failed")
    return result
