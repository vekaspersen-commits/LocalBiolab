"""HTTP API tests for localbiolab.server over loopback 127.0.0.1."""

from __future__ import annotations

import json
import tempfile
import threading
import time
import unittest
import unittest.mock
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from localbiolab.env_manager import EnvManager
from localbiolab.hardware import HostHardware
from localbiolab.server import create_server

ROOT = Path(__file__).resolve().parent.parent


def _req(url: str, method: str = "GET", body: dict | None = None) -> tuple[int, dict | list]:
    data = json.dumps(body).encode("utf-8") if body is not None else None
    headers = {"Content-Type": "application/json"} if body is not None else {}
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=5) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        with err:
            return err.code, json.loads(err.read().decode("utf-8"))


class ServerTests(unittest.TestCase):
    def test_api_endpoints_end_to_end_loopback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hw = HostHardware(
                "Linux",
                True,
                16,
                31.08,
                50.0,
                "NVIDIA RTX PRO 2000",
                7.96,
                "micromamba",
                "/usr/bin/micromamba",
                "WSL2 VM memory cap (default 50% of Windows host RAM; raise via %USERPROFILE%\\.wslconfig)",
            )
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)
            srv = create_server(
                tools_dir=ROOT / "tools",
                presets_dir=ROOT / "presets",
                runs_dir=tmp_path / "runs",
                host="127.0.0.1",
                port=0,
                env_manager=em,
            )
            port = srv.server_address[1]
            thread = threading.Thread(target=srv.serve_forever, daemon=True)
            thread.start()
            try:
                base = f"http://127.0.0.1:{port}"
                st, health = _req(f"{base}/api/health")
                self.assertEqual(st, 200)
                self.assertEqual(health["status"], "ok")

                st, hw_data = _req(f"{base}/api/hardware")
                self.assertEqual(st, 200)
                self.assertIn("WSL2 VM memory cap", hw_data["ram_note"])

                st, tools = _req(f"{base}/api/tools")
                self.assertEqual(st, 200)
                self.assertEqual(len(tools), 90)
                self.assertTrue(all(not t["installed"] for t in tools))

                st, mode_res = _req(f"{base}/api/tools/jackhmmer/mode", "POST", {"mode": "local"})
                self.assertEqual(st, 200)
                self.assertEqual(mode_res["active_mode"], "local")

                st, presets = _req(f"{base}/api/presets")
                self.assertEqual(st, 200)
                self.assertEqual(len(presets), 7)
                preset = presets[0]["preset"]

                st, val = _req(f"{base}/api/validate", "POST", {"preset": preset})
                self.assertEqual(st, 200)
                self.assertTrue(val["valid"])

                st, boot = _req(f"{base}/api/bootstrap")
                self.assertEqual(st, 200)
                self.assertIn("hardware", boot)
                self.assertEqual(len(boot["tools"]), 90)
                self.assertEqual(len(boot["presets"]), 7)
                self.assertIn("runs_dir", boot["settings"])

                st, comp = _req(f"{base}/api/compile", "POST", {"preset": preset})
                self.assertEqual(st, 200)
                self.assertIn("PRESET =", comp["script"])

                st, run_res = _req(f"{base}/api/run", "POST", {"preset": preset, "dry_run": True})
                self.assertEqual(st, 200)
                self.assertTrue(run_res["dry_run"])

                bad_preset = dict(preset, edges=[{"from_node": "a", "from_port": "x", "to_node": "b", "to_port": "y"}])
                st, bad_val = _req(f"{base}/api/validate", "POST", {"preset": bad_preset})
                self.assertEqual(st, 400)
                self.assertFalse(bad_val["valid"])

                st, ser = _req(f"{base}/api/presets/serialize", "POST", {"preset": preset})
                self.assertEqual(st, 200)
                self.assertIn("nodes:", ser["yaml"])

                st, parsed = _req(f"{base}/api/presets/parse", "POST", {"yaml": ser["yaml"]})
                self.assertEqual(st, 200)
                self.assertEqual(parsed["preset"]["metadata"]["name"], preset["metadata"]["name"])

                st, empty_ser = _req(
                    f"{base}/api/presets/serialize",
                    "POST",
                    {"preset": dict(preset, nodes=[], edges=[])},
                )
                self.assertEqual(st, 400)
                self.assertIn("error", empty_ser)

                st, bad_parse = _req(f"{base}/api/presets/parse", "POST", {"yaml": ": [invalid"})
                self.assertEqual(st, 400)
                self.assertIn("error", bad_parse)

                failing_preset = {
                    "schema_version": "1.0",
                    "metadata": {"name": "Bad PDB", "description": "Triggers runtime failure"},
                    "nodes": [
                        {
                            "id": "fetch",
                            "tool_id": "rcsb-pdb-fetch",
                            "mode": "online",
                            "parameters": {"pdb_id": "0000", "structure_format": "cif", "chain_index": 1},
                        }
                    ],
                    "edges": [],
                }
                with unittest.mock.patch("requests.get", side_effect=RuntimeError("boom")):
                    st, run_err = _req(f"{base}/api/run", "POST", {"preset": failing_preset, "dry_run": False})
                self.assertEqual(st, 500)
                self.assertIn("boom", run_err["error"])

                unpaused_preset = {
                    **preset,
                    "nodes": [{k: v for k, v in n.items() if k != "pause_after"} for n in preset["nodes"]],
                }
                st, job = _req(f"{base}/api/runs/start", "POST", {"preset": unpaused_preset, "dry_run": True})
                self.assertEqual(st, 200)
                self.assertEqual(job["total_steps"], len(preset["nodes"]))
                for _ in range(40):
                    st, job = _req(f"{base}/api/runs/{job['job_id']}")
                    self.assertEqual(st, 200)
                    if job["state"] != "running":
                        break
                    time.sleep(0.05)
                self.assertEqual(job["state"], "completed")
                self.assertEqual(job["completed_steps"], len(preset["nodes"]))
                self.assertTrue(all(v == "done" for v in job["node_states"].values()))
                self.assertTrue(job["result"]["dry_run"])

                st, settings = _req(f"{base}/api/settings")
                self.assertEqual(st, 200)
                self.assertEqual(Path(settings["runs_dir"]).resolve(), (tmp_path / "runs").resolve())
                self.assertIsNone(settings["default_cpu_cores"])

                st, updated_cores = _req(
                    f"{base}/api/settings",
                    "POST",
                    {"default_cpu_cores": 6, "default_ram_gb": 8.0},
                )
                self.assertEqual(st, 200)
                self.assertGreaterEqual(updated_cores["default_cpu_cores"], 1)
                self.assertAlmostEqual(updated_cores["default_ram_gb"], 8.0)
                self.assertEqual(Path(updated_cores["runs_dir"]).resolve(), (tmp_path / "runs").resolve())

                st, cleared_cores = _req(
                    f"{base}/api/settings",
                    "POST",
                    {"default_cpu_cores": None, "default_ram_gb": None},
                )
                self.assertEqual(st, 200)
                self.assertIsNone(cleared_cores["default_cpu_cores"])
                self.assertIsNone(cleared_cores["default_ram_gb"])

                custom_runs = tmp_path / "custom_outputs"
                st, updated = _req(f"{base}/api/settings", "POST", {"runs_dir": str(custom_runs)})
                self.assertEqual(st, 200)
                self.assertEqual(Path(updated["runs_dir"]).resolve(), custom_runs.resolve())
                self.assertTrue(custom_runs.is_dir())

                sample_dir = custom_runs / "20261125T160000Z_demo" / "fetch_enzyme"
                sample_dir.mkdir(parents=True)
                sample_file = sample_dir / "hits.tsv"
                sample_file.write_text("col1\tcol2\nval1\t" + ("x" * 2048) + "\n", encoding="utf-8")
                (sample_dir / "demo.pdb").write_text(
                    "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 12.00           C\n",
                    encoding="utf-8",
                )
                (sample_dir / "aligned.fasta").write_text(">a\nMKT\n>b\nMKA\n", encoding="utf-8")
                (sample_dir / "fastp_report.html").write_text(
                    "<html><body><h1>fastp QC report</h1></body></html>",
                    encoding="utf-8",
                )
                import struct, zlib
                ihdr = struct.pack(">IIBBBBB", 1, 1, 8, 6, 0, 0, 0)
                idat = zlib.compress(b"\x00\x10\x20\x30\xff")
                def _ch(t: bytes, d: bytes) -> bytes:
                    return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
                png_bytes = b"\x89PNG\r\n\x1a\n" + _ch(b"IHDR", ihdr) + _ch(b"IDAT", idat) + _ch(b"IEND", b"")
                (sample_dir / "plot.png").write_bytes(png_bytes)
                (sample_dir / "poses.pdbqt").write_text(
                    "MODEL 1\n"
                    "REMARK VINA RESULT:    -8.4      0.000      0.000\n"
                    "ROOT\n"
                    "ATOM      1  C1  LIG L   1       1.000   2.000   3.000  1.00  0.00    +0.120 A \n"
                    "ATOM      2  O1  LIG L   1       2.200   2.000   3.000  1.00  0.00    -0.310 OA\n"
                    "ENDROOT\n"
                    "TORSDOF 2\n"
                    "ENDMDL\n"
                    "MODEL 2\n"
                    "REMARK VINA RESULT:    -7.6      1.200      1.500\n"
                    "ATOM      1  C1  LIG L   1       1.500   2.500   3.500  1.00  0.00    +0.120 A \n"
                    "ENDMDL\n",
                    encoding="utf-8",
                )

                st, hist = _req(f"{base}/api/runs/history")
                self.assertEqual(st, 200)
                self.assertEqual(len(hist), 1)
                self.assertEqual(hist[0]["run_id"], "20261125T160000Z_demo")

                with urllib.request.urlopen(f"{base}/api/assets/3Dmol-min.js", timeout=5) as js_resp:
                    self.assertEqual(js_resp.status, 200)
                    self.assertIn("javascript", js_resp.headers.get("Content-Type", ""))
                    self.assertGreater(len(js_resp.read()), 100_000)

                with urllib.request.urlopen(
                    f"{base}/api/runs/raw?run=20261125T160000Z_demo&path=fetch_enzyme/poses.pdbqt",
                    timeout=5,
                ) as raw_resp:
                    norm_pdb = raw_resp.read().decode("utf-8")
                    self.assertNotIn("ROOT", norm_pdb)
                    self.assertNotIn("TORSDOF", norm_pdb)
                    self.assertIn("HETATM    1  C1  LIG L   1", norm_pdb)
                    self.assertTrue(any(ln.rstrip().endswith(" C") for ln in norm_pdb.splitlines()))
                    self.assertTrue(any(ln.rstrip().endswith(" O") for ln in norm_pdb.splitlines()))

                with urllib.request.urlopen(
                    f"{base}/api/viewer/structure?run=20261125T160000Z_demo&path=fetch_enzyme/poses.pdbqt&theme=dark",
                    timeout=5,
                ) as html_resp:
                    html_doc = html_resp.read().decode("utf-8")
                    self.assertEqual(html_resp.status, 200)
                    self.assertIn("/api/assets/3Dmol-min.js", html_doc)
                    self.assertIn("Pose 1 (-8.4 kcal/mol)", html_doc)
                    self.assertIn("Pose 2 (-7.6 kcal/mol)", html_doc)

                with urllib.request.urlopen(
                    f"{base}/api/runs/html?run=20261125T160000Z_demo&path=fetch_enzyme/fastp_report.html",
                    timeout=5,
                ) as rep_resp:
                    rep_html = rep_resp.read().decode("utf-8")
                    self.assertEqual(rep_resp.status, 200)
                    self.assertIn("text/html", rep_resp.headers.get("Content-Type", ""))
                    self.assertIn("fastp QC report", rep_html)

                import base64
                data_url = "data:image/png;base64," + base64.b64encode(png_bytes).decode("ascii")
                st, snap = _req(
                    f"{base}/api/viewer/snapshot",
                    "POST",
                    {
                        "run": "20261125T160000Z_demo",
                        "filename": "poses.pdbqt",
                        "data_url": data_url,
                    },
                )
                self.assertEqual(st, 200)
                self.assertEqual(snap["saved_name"], "poses_3d_view.png")
                self.assertTrue(Path(snap["saved_path"]).is_file())

                with urllib.request.urlopen(
                    f"{base}/api/runs/image?run=20261125T160000Z_demo&path=fetch_enzyme/plot.png",
                    timeout=5,
                ) as img_resp:
                    raw_img = img_resp.read()
                    w_img, h_img = struct.unpack("<II", raw_img[:8])
                    self.assertEqual((w_img, h_img), (1, 1))
                    self.assertEqual(raw_img[8:], b"\x10\x20\x30\xff")

                st, prev = _req(
                    f"{base}/api/runs/file?run=20261125T160000Z_demo&path=fetch_enzyme/hits.tsv&max_bytes=1024"
                )
                self.assertEqual(st, 200)
                self.assertTrue(prev["truncated"])
                self.assertIn("col1\tcol2", prev["content"])

                st, struct = _req(
                    f"{base}/api/runs/structure?run=20261125T160000Z_demo&path=fetch_enzyme/demo.pdb"
                )
                self.assertEqual(st, 200)
                self.assertEqual(struct["residue_count"], 1)

                st, align = _req(
                    f"{base}/api/runs/alignment?run=20261125T160000Z_demo&path=fetch_enzyme/aligned.fasta"
                )
                self.assertEqual(st, 200)
                self.assertEqual(align["consensus"], "MKT")

                st, trav = _req(f"{base}/api/runs/file?run=20261125T160000Z_demo&path=../../etc/passwd")
                self.assertEqual(st, 400)
                self.assertIn("error", trav)

                st, trav_s = _req(f"{base}/api/runs/structure?run=20261125T160000Z_demo&path=../../etc/passwd")
                self.assertEqual(st, 400)
                self.assertIn("error", trav_s)

                st, prev_local = _req(
                    f"{base}/api/preview/structure?path={urllib.parse.quote(str(sample_dir / 'demo.pdb'))}"
                )
                self.assertEqual(st, 200)

                st_bad_ext, bad_ext = _req(
                    f"{base}/api/preview/structure?path=/etc/passwd"
                )
                self.assertEqual(st_bad_ext, 400)
                self.assertIn("extension", bad_ext["error"].lower())

                st_ro, ro_resp = _req(
                    f"{base}/api/settings",
                    "POST",
                    {"runs_dir": "/etc"},
                )
                self.assertEqual(st_ro, 400)
                self.assertIn("not writable", ro_resp["error"].lower())

                # Verify NaN default_ram_gb is rejected with 400
                nan_req = urllib.request.Request(
                    f"{base}/api/settings",
                    data=b'{"default_ram_gb": NaN}',
                    headers={"Content-Type": "application/json"},
                    method="POST",
                )
                with self.assertRaises(urllib.error.HTTPError) as ctx_nan:
                    urllib.request.urlopen(nan_req, timeout=5)
                self.assertEqual(ctx_nan.exception.code, 400)
                self.assertEqual(prev_local["source"], "demo.pdb")
                self.assertEqual(prev_local["structure"]["protein_bounds_min"], [1.0, 2.0, 3.0])

                st, bad_pdb = _req(f"{base}/api/preview/structure?pdb_id=BAD!")
                self.assertEqual(st, 400)
                self.assertIn("error", bad_pdb)
            finally:
                srv.shutdown()
                srv.server_close()

    def test_pause_breakpoint_inspect_edit_downstream_and_resume_loopback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hw = HostHardware(
                "Linux", True, 8, 16.0, 80.0, None, 0.0, "pixi", "/usr/bin/pixi", ""
            )
            em = EnvManager(env_root=tmp_path / "envs", state_path=tmp_path / "state.json", hw=hw)
            srv = create_server(
                tools_dir=ROOT / "tools",
                presets_dir=ROOT / "presets",
                runs_dir=tmp_path / "runs",
                host="127.0.0.1",
                port=0,
                env_manager=em,
            )
            port = srv.server_address[1]
            thread = threading.Thread(target=srv.serve_forever, daemon=True)
            thread.start()
            try:
                base = f"http://127.0.0.1:{port}"
                two_step_preset = {
                    "schema_version": "1.0",
                    "metadata": {
                        "name": "Breakpoint Pause & Resume Test",
                        "description": "Two-step dry-run pipeline testing pause_after + live downstream param edit.",
                    },
                    "nodes": [
                        {
                            "id": "fetch_1",
                            "tool_id": "rcsb-pdb-fetch",
                            "mode": "online",
                            "pause_after": True,
                            "parameters": {"pdb_id": "1UBQ", "structure_format": "cif", "chain_index": 1},
                        },
                        {
                            "id": "relax_2",
                            "tool_id": "openmm-relax",
                            "mode": "local",
                            "parameters": {"max_iterations": 100},
                        },
                    ],
                    "edges": [
                        {
                            "from_node": "fetch_1",
                            "from_port": "structure",
                            "to_node": "relax_2",
                            "to_port": "structure",
                        }
                    ],
                }

                # 1. Start dry-run job with breakpoint after fetch_1
                st, job = _req(f"{base}/api/runs/start", "POST", {"preset": two_step_preset, "dry_run": True})
                self.assertEqual(st, 200)
                job_id = job["job_id"]
                run_id = job["run_id"]
                self.assertTrue(run_id.endswith(job_id))

                paused_snap = None
                for _ in range(40):
                    st, snap = _req(f"{base}/api/runs/{job_id}")
                    self.assertEqual(st, 200)
                    if snap["state"] == "paused":
                        paused_snap = snap
                        break
                    time.sleep(0.05)
                self.assertIsNotNone(paused_snap, "Pipeline should pause at fetch_1 breakpoint")
                self.assertEqual(paused_snap["node_states"]["fetch_1"], "done")
                self.assertEqual(paused_snap["node_states"]["relax_2"], "queued")

                # 2. Intermediate manifest should already be written on disk and inspectable via history
                st, hist = _req(f"{base}/api/runs/history")
                self.assertEqual(st, 200)
                self.assertTrue(any(h["run_id"] == run_id for h in hist))
                st, man_preview = _req(f"{base}/api/runs/file?run={run_id}&path=run_manifest.json&max_bytes=8192")
                self.assertEqual(st, 200)
                self.assertIn('"status": "paused"', man_preview["content"])

                # 3. Attempting to remove completed node fetch_1 on resume should return HTTP 400
                bad_edit = {
                    **two_step_preset,
                    "nodes": [{**two_step_preset["nodes"][1], "inputs": {"structure": str(tmp_path / "dummy.cif")}}],
                    "edges": [],
                }
                st, err_res = _req(f"{base}/api/runs/{job_id}/resume", "POST", {"preset": bad_edit})
                self.assertEqual(st, 400)
                self.assertIn("fetch_1", err_res["error"])

                # 4. Edit queued downstream node relax_2 max_iterations -> 250 and resume
                edited_preset = {
                    **two_step_preset,
                    "nodes": [
                        two_step_preset["nodes"][0],
                        {**two_step_preset["nodes"][1], "parameters": {"max_iterations": 250}},
                    ],
                }
                st, res_snap = _req(f"{base}/api/runs/{job_id}/resume", "POST", {"preset": edited_preset})
                self.assertEqual(st, 200)

                final_snap = None
                for _ in range(40):
                    st, snap = _req(f"{base}/api/runs/{job_id}")
                    self.assertEqual(st, 200)
                    if snap["state"] == "completed":
                        final_snap = snap
                        break
                    time.sleep(0.05)
                self.assertIsNotNone(final_snap)
                cmd_toks = final_snap["result"]["nodes"]["relax_2"]["command"]
                self.assertIn("--max-iterations=250", cmd_toks)

                # 5. Start another job with pause_after and test /cancel while paused
                st, job2 = _req(f"{base}/api/runs/start", "POST", {"preset": two_step_preset, "dry_run": True})
                self.assertEqual(st, 200)
                j2_id = job2["job_id"]
                for _ in range(40):
                    st, snap = _req(f"{base}/api/runs/{j2_id}")
                    if snap["state"] == "paused":
                        break
                    time.sleep(0.05)
                st, cancel_snap = _req(f"{base}/api/runs/{j2_id}/cancel", "POST", {})
                self.assertEqual(st, 200)
                final_c = None
                for _ in range(40):
                    st, snap = _req(f"{base}/api/runs/{j2_id}")
                    if snap["state"] == "cancelled":
                        final_c = snap
                        break
                    time.sleep(0.05)
                self.assertIsNotNone(final_c)
                self.assertEqual(final_c["node_states"]["relax_2"], "cancelled")
            finally:
                srv.shutdown()
                srv.server_close()

    def test_check_for_updates_detects_newer_release_and_handles_offline(self) -> None:
        from types import SimpleNamespace
        from unittest.mock import patch
        from localbiolab.server import check_for_updates

        fake_resp = SimpleNamespace(
            status_code=200,
            json=lambda: {
                "tag_name": "v1.1.0",
                "html_url": "https://github.com/vekaspersen-commits/LocalBiolab/releases/tag/v1.1.0",
                "assets": [
                    {
                        "name": "LocalBiolab-Setup-1.1.0.exe",
                        "browser_download_url": "https://github.com/vekaspersen-commits/LocalBiolab/releases/download/v1.1.0/LocalBiolab-Setup-1.1.0.exe",
                    }
                ],
            },
        )
        with patch("localbiolab.server.requests.get", return_value=fake_resp):
            res = check_for_updates(current_version="1.0.0")
        self.assertTrue(res["checked"])
        self.assertTrue(res["update_available"])
        self.assertEqual(res["latest_version"], "1.1.0")
        self.assertEqual(res["asset_name"], "LocalBiolab-Setup-1.1.0.exe")
        self.assertIn("LocalBiolab-Setup-1.1.0.exe", res["download_url"])

        with patch("localbiolab.server.requests.get", return_value=fake_resp):
            same = check_for_updates(current_version="1.1.0")
        self.assertTrue(same["checked"])
        self.assertFalse(same["update_available"])

        with patch("localbiolab.server.requests.get", side_effect=OSError("offline")):
            off = check_for_updates(current_version="1.0.0")
        self.assertFalse(off["checked"])
        self.assertFalse(off["update_available"])


if __name__ == "__main__":
    unittest.main()
