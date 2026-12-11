#!/usr/bin/env python3
"""Optional: submit the independent-validation circuits through the Ojanvu API.

You can paste the circuits into the web compiler instead. This script does the
same thing and saves each result where the analysis scripts look for it.

    python independent_validation/submit_jobs.py --set qcvv_vqe --priority 1           # show the plan only
    python independent_validation/submit_jobs.py --set qcvv_vqe --priority 1 --submit  # really submit

--set suite      the 32-circuit qubit-count / GHZ / mirror / XEB suite (results -> independent_validation/results/)
--set qcvv_vqe   the 22 two-qubit QCVV + VQE jobs (results -> independent_validation/qcvv_vqe/results/)

Already-saved results are skipped, so you can stop and resume. Each job is
submitted separately (needed for the variance test). Uses OJANVU_API_KEY and
OJANVU_API_BASE / OJANVU_DEVICE_ID exactly like the stage scripts.
"""
import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

MS_PER_QUBIT_SHOT = 90.0   # from Ojanvu's own reference runs; used only for the time estimate


def extract_counts(res: dict) -> dict:
    """Same lookup order as the stage scripts: counts, then result, then raw_result's qasm_result line."""
    def as_dict(v):
        if isinstance(v, dict):
            return v
        if isinstance(v, str):
            try:
                v = json.loads(v)
                return v if isinstance(v, dict) else {}
            except ValueError:
                return {}
        return {}
    counts = as_dict(res.get("counts"))
    if not counts:
        counts = as_dict(as_dict(res.get("result")).get("counts"))
    if not counts and isinstance(res.get("raw_result"), str):
        for line in res["raw_result"].splitlines():
            line = line.strip()
            if line.startswith("{") and "qasm_result" in line:
                counts = as_dict(as_dict(as_dict(line).get("qasm_result")).get("counts"))
                if counts:
                    break
    return {str(k): int(v) for k, v in counts.items()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", choices=["suite", "qcvv_vqe"], required=True)
    ap.add_argument("--priority", type=int, default=1, help="run jobs with priority <= this (default 1)")
    ap.add_argument("--only", nargs="*", help="run only these job names")
    ap.add_argument("--submit", action="store_true", help="actually submit (default: print the plan)")
    ap.add_argument("--timeout-min", type=float, default=150.0, help="per-job wait limit in minutes")
    a = ap.parse_args()

    base = HERE if a.set == "suite" else HERE / "qcvv_vqe"
    man = json.loads((base / "manifest.json").read_text())
    out_dir = base / "results"
    jobs = [j for j in man["jobs"] if j["priority"] <= a.priority and (not a.only or j["name"] in a.only)]
    todo = [j for j in jobs if not any((out_dir / f"{j['name']}{ext}").exists() for ext in (".json", ".txt"))]
    shots = sum(j["shots"] for j in todo)
    hours = sum(j["n"] * j["shots"] for j in todo) * MS_PER_QUBIT_SHOT / 3.6e6
    print(f"{len(todo)} of {len(jobs)} jobs still to run, {shots} shots, roughly {hours:.1f} h of device time.")
    for j in todo:
        print(f"  {j['name']:32s} {j['n']:4d} qubits  {j['shots']:4d} shots")
    if not a.submit:
        print("\nPlan only. Add --submit to send these jobs (uses your shot quota).")
        return 0

    from lib.config import (attach_device_id, get_api_base, get_device_id, get_ssl_context,
                            http_json_request, load_api_key)
    api, key, ctx, dev = get_api_base(), load_api_key(), get_ssl_context(), get_device_id()
    out_dir.mkdir(parents=True, exist_ok=True)
    log = out_dir / "submission_log.jsonl"
    for j in todo:
        qasm = (base / j["file"]).read_text()
        t0 = time.time()
        try:
            sub = http_json_request("POST", f"{api}/v1/jobs", key, ctx,
                                    payload=attach_device_id({"name": f"IV-{j['name']}", "circuit": qasm,
                                                              "shots": j["shots"]}, dev), timeout=120.0)
        except RuntimeError as exc:          # e.g. the 337-qubit job being refused
            (out_dir / f"{j['name']}.txt").write_text(str(exc))
            print(f"  {j['name']}: REJECTED at submit -> {str(exc)[:150]}")
            continue
        jid = sub["job_id"]
        print(f"  {j['name']}: submitted {jid}", flush=True)
        res, wait = None, 2.0
        while time.time() - t0 < a.timeout_min * 60:
            time.sleep(wait)
            wait = min(wait * 1.5, 30.0)
            res = http_json_request("GET", f"{api}/v1/jobs/{jid}", key, ctx, timeout=60.0)
            if res.get("status") in ("COMPLETED", "FAILED", "CANCELLED"):
                break
        status = (res or {}).get("status", "TIMEOUT")
        wall = round(time.time() - t0, 1)
        with log.open("a") as fh:
            fh.write(json.dumps({"name": j["name"], "job_id": jid, "status": status, "wall_s": wall,
                                 "device_id": dev}) + "\n")
        if status == "COMPLETED":
            counts = extract_counts(res)
            if not counts:
                print(f"    COMPLETED but no counts found; raw response saved as {j['name']}.raw.json")
                (out_dir / f"{j['name']}.raw.json").write_text(json.dumps(res, indent=1))
                continue
            (out_dir / f"{j['name']}.json").write_text(json.dumps(
                {"counts": counts, "job_id": jid, "wall_s": wall, "response": res}, indent=1))
            print(f"    done in {wall}s, {sum(counts.values())} shots returned")
        elif status in ("FAILED", "CANCELLED"):
            (out_dir / f"{j['name']}.txt").write_text(str(res.get("error") or res.get("raw_result") or res))
            print(f"    {status}: {str(res.get('error'))[:150]}")
        else:
            print(f"    still not finished after {a.timeout_min} min; job id saved in the log, re-run later.")
            return 1
    print(f"\nResults in {out_dir}. Now run the analysis script for this set.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
