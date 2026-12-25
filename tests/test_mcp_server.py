"""Tests for the GSRIM MCP stdio server.

No GPU is required: these cover the protocol surface and the read-only/setup
tools. The GPU execution path is exercised by the manual harness in the MCP
documentation.
"""
import io
import json
import math
import subprocess
import sys
import unittest
from pathlib import Path

from gsrim import mcp_server

ROOT = Path(__file__).resolve().parents[1]


def run_session(messages, raw_tail: bytes = b""):
    """Serve one in-memory session and return the decoded reply messages."""
    payload = b"".join((json.dumps(message) + "\n").encode("utf-8") for message in messages) + raw_tail
    stdout = io.BytesIO()
    server = mcp_server.GSRIMServer(stdin=io.BytesIO(payload), stdout=stdout)
    server.serve()
    return [json.loads(line) for line in stdout.getvalue().decode("utf-8").splitlines()]


def call_tool(messages, name, arguments=None, request_id=100):
    messages.append({"jsonrpc": "2.0", "id": request_id, "method": "tools/call",
                     "params": {"name": name, "arguments": arguments or {}}})
    return messages


def payload_text(reply):
    result = reply.get("result")
    if not isinstance(result, dict):
        raise AssertionError(f"no tool result in {reply!r}")
    return result["content"][0]["text"]


class ProtocolTests(unittest.TestCase):
    def test_initialize_echoes_supported_version(self):
        replies = run_session([
            {"jsonrpc": "2.0", "id": 1, "method": "initialize",
             "params": {"protocolVersion": "2025-11-25", "capabilities": {},
                        "clientInfo": {"name": "test", "version": "1"}}},
            {"jsonrpc": "2.0", "method": "notifications/initialized"},
            {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        ])
        self.assertEqual(len(replies), 2)
        initialize = replies[0]["result"]
        self.assertEqual(initialize["protocolVersion"], "2025-11-25")
        self.assertEqual(initialize["serverInfo"]["name"], "gsrim")
        self.assertIn("tools", initialize["capabilities"])
        self.assertTrue(initialize["instructions"])
        tools = replies[1]["result"]["tools"]
        names = {tool["name"] for tool in tools}
        self.assertEqual(names, set(mcp_server.TOOLS))
        self.assertIn("gsrim_run_simulation", names)
        for tool in tools:
            self.assertTrue(tool["description"])
            self.assertEqual(tool["inputSchema"]["type"], "object")
            self.assertIsInstance(tool["inputSchema"]["properties"], dict)
            json.dumps(tool)  # strict JSON only

    def test_unknown_client_version_falls_back(self):
        replies = run_session([
            {"jsonrpc": "2.0", "id": 1, "method": "initialize",
             "params": {"protocolVersion": "1999-01-01", "capabilities": {}}},
        ])
        self.assertEqual(replies[0]["result"]["protocolVersion"], mcp_server.PROTOCOL_VERSIONS[0])

    def test_server_discover_signals_legacy_era(self):
        replies = run_session([{"jsonrpc": "2.0", "id": 7, "method": "server/discover",
                                "params": {"_meta": {}}}])
        self.assertEqual(replies[0]["id"], 7)
        self.assertEqual(replies[0]["error"]["code"], -32601)

    def test_unknown_method_is_an_error(self):
        replies = run_session([{"jsonrpc": "2.0", "id": 3, "method": "nope/method"}])
        self.assertEqual(replies[0]["error"]["code"], -32601)

    def test_unknown_tool_is_an_error(self):
        replies = run_session([{"jsonrpc": "2.0", "id": 4, "method": "tools/call",
                                "params": {"name": "not_a_tool", "arguments": {}}}])
        self.assertEqual(replies[0]["error"]["code"], -32602)

    def test_parse_error_does_not_kill_the_server(self):
        replies = run_session([], raw_tail=b"{not json}\n")
        self.assertEqual(replies[0]["error"]["code"], -32700)
        # The server keeps running: a second request after the bad line still works.
        replies = run_session([
            {"jsonrpc": "2.0", "id": 1, "method": "ping"},
            {"jsonrpc": "2.0", "id": 2, "method": "ping"},
        ])
        self.assertEqual([reply["result"] for reply in replies], [{}, {}])


class DiscoveryToolTests(unittest.TestCase):
    def test_list_materials_filters_and_shapes(self):
        replies = run_session(call_tool([], "gsrim_list_materials", {"query": "Si", "kind": "compounds"}))
        data = json.loads(payload_text(replies[0]))
        keys = [compound["key"] for compound in data["compounds"]]
        self.assertIn("Si", keys)
        self.assertNotIn("W", keys)
        self.assertEqual(set(data["compounds"][0]), {"key", "density_g_cm3", "species"})

    def test_get_element_defaults_and_hints(self):
        replies = run_session(call_tool([], "gsrim_get_element", {"symbol": "Si"}))
        data = json.loads(payload_text(replies[0]))
        self.assertEqual(data["z"], 14)
        self.assertEqual(data["binding_defaults"]["displacement_ev"], 15.0)
        self.assertTrue(all(data["hints"].values()))

    def test_list_validation_targets(self):
        replies = run_session(call_tool([], "gsrim_list_validation_targets", {"ion": "He"}))
        data = json.loads(payload_text(replies[0]))
        from gsrim.validation import VALIDATION_TARGETS
        self.assertEqual(len(data["targets"]), sum(t.ion_symbol=='He' for t in VALIDATION_TARGETS))
        self.assertTrue(all(target["ion_symbol"] == "He" for target in data["targets"]))
        self.assertTrue(all(target["projected_range_nm"] > 0 for target in data["targets"]))


class SetupToolTests(unittest.TestCase):
    def test_gui_tools_are_registered(self):
        for name in ("gsrim_gui_open", "gsrim_gui_state", "gsrim_gui_set",
                     "gsrim_gui_run", "gsrim_gui_capture"):
            self.assertIn(name, mcp_server.TOOLS)
            tool = mcp_server.TOOLS[name]
            self.assertEqual(tool["inputSchema"]["type"], "object")
            self.assertIn("UI Automation", tool["description"])

    def test_gui_bridge_field_contract(self):
        from gsrim import gui_bridge

        self.assertIn("ion", gui_bridge.FIELD_KEYS)
        for key in ("energy_kev", "ions", "bins", "impact_scale"):
            self.assertIn(key, gui_bridge.FIELD_KEYS)
            self.assertIn(key, gui_bridge.LABELS)
        self.assertTrue(gui_bridge.STATUS_TERMINAL)

    def test_plot_tool_and_renderer_are_registered(self):
        from gsrim import plot_export

        self.assertIn("gsrim_plot", mcp_server.TOOLS)
        self.assertTrue(callable(plot_export.render))
        from gsrim.output import PLOT_NAMES

        schema = mcp_server.TOOLS["gsrim_plot"]["inputSchema"]["properties"]["mode"]["enum"]
        self.assertEqual(set(schema), set(PLOT_NAMES))

    def test_build_project_from_compound(self):
        replies = run_session(call_tool([], "gsrim_build_project", {
            "name": "MCP test",
            "ion": {"symbol": "He", "energy_kev": 50},
            "layers": [{"compound": "SiO2", "thickness_a": 3000}],
            "run": {"ions": 32, "bins": 64},
        }))
        data = json.loads(payload_text(replies[0]))
        project = data["project"]
        self.assertEqual(project["ion"]["symbol"], "He")
        self.assertEqual(project["layers"][0]["name"], "SiO2")
        self.assertEqual(project["run"]["ions"], 32)
        target = data["summary"]["target"]
        self.assertEqual(len(target["layers"]), 1)
        self.assertAlmostEqual(sum(item["fraction"] for item in target["layers"][0]["species"]), 1.0)

    def test_invalid_project_reports_tool_error(self):
        replies = run_session(call_tool([], "gsrim_build_project", {
            "layers": [{"compound": "Si", "thickness_a": -5}],
        }))
        result = replies[0]["result"]
        self.assertTrue(result["isError"])
        self.assertIn("positive", result["content"][0]["text"].lower())

    def test_validate_project_accepts_built_json(self):
        build = run_session(call_tool([], "gsrim_build_project",
                                      {"layers": ["Si"], "ion": {"symbol": "H", "energy_kev": 10}}))
        project = json.loads(payload_text(build[0]))["project"]
        replies = run_session(call_tool([], "gsrim_validate_project", {"project": project}))
        data = json.loads(payload_text(replies[0]))
        self.assertTrue(data["valid"])
        self.assertEqual(data["summary"]["target"]["layers"][0]["species"][0]["symbol"], "Si")

    def test_stopping_lookup_is_fast_and_labelled(self):
        replies = run_session(call_tool([], "gsrim_stopping", {
            "ion": {"symbol": "He", "energy_kev": 100},
            "material": "Si",
            "energies_kev": [10, 50, 100],
        }))
        data = json.loads(payload_text(replies[0]))
        self.assertEqual(len(data["se_ev_per_a"]), 3)
        self.assertTrue(all(value > 0 for value in data["se_ev_per_a"]))
        self.assertIsInstance(data["source"], str)
        self.assertGreater(data["material"]["number_density_a3"], 0)

    def test_run_simulation_rejects_invalid_project_without_gpu(self):
        replies = run_session(call_tool([], "gsrim_run_simulation",
                                        {"project": {"schema": 2}}))
        result = replies[0]["result"]
        self.assertTrue(result["isError"])
        self.assertIn("validation failed", result["content"][0]["text"])

    def test_status_before_any_run(self):
        replies = run_session(call_tool([], "gsrim_simulation_status", {}))
        data = json.loads(payload_text(replies[0]))
        self.assertEqual(data["status"], "idle")


class JsonableTests(unittest.TestCase):
    def test_nonfinite_and_numpy_values_become_strict_json(self):
        import numpy as np

        value = {"a": math.nan, "b": math.inf, "c": np.float64(2.5),
                 "d": np.array([1, 2]), "e": np.int64(7)}
        cleaned = mcp_server._jsonable(value)
        self.assertIsNone(cleaned["a"])
        self.assertIsNone(cleaned["b"])
        self.assertEqual(cleaned["c"], 2.5)
        self.assertEqual(cleaned["d"], [1, 2])
        self.assertEqual(cleaned["e"], 7)
        json.dumps(cleaned, allow_nan=False)


class SubprocessEntryTests(unittest.TestCase):
    def test_module_entry_speaks_ndjson(self):
        import os

        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT)
        proc = subprocess.Popen(
            [sys.executable, "-m", "gsrim.mcp_server"],
            cwd=str(ROOT), env=env,
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        try:
            requests = [
                {"jsonrpc": "2.0", "id": 1, "method": "initialize",
                 "params": {"protocolVersion": "2025-06-18", "capabilities": {}}},
                {"jsonrpc": "2.0", "method": "notifications/initialized"},
                {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
            ]
            for request in requests:
                proc.stdin.write((json.dumps(request) + "\n").encode("utf-8"))
            proc.stdin.flush()
            initialize = json.loads(proc.stdout.readline())
            tools_reply = json.loads(proc.stdout.readline())
            self.assertEqual(initialize["result"]["protocolVersion"], "2025-06-18")
            self.assertEqual(len(tools_reply["result"]["tools"]), len(mcp_server.TOOLS))
        finally:
            proc.stdin.close()
            proc.wait(timeout=30)
            proc.stdout.close()
            proc.stderr.close()
        self.assertEqual(proc.returncode, 0)


if __name__ == "__main__":
    unittest.main()
