"""Make synthetic results to check that analyze_suite.py tells scenarios apart.

    python selftest/make_fake_results.py hardware  /tmp/fake_hw
    python analyze_suite.py --results /tmp/fake_hw

Scenarios
    ideal      noiseless simulator: perfect answers, accepts the 337-qubit job
    hardware   plausible noisy device: uneven per-qubit readout error, gate
               errors that add up with circuit size, rejects 337 qubits
    inflated   like hardware, but only the first 120 qubits are real; the
               rest return coin flips, and the 337-qubit job is accepted
    postselect noiseless, but 80% of shots silently discarded

These are models for testing the analysis, not predictions for Ojanvu.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
sys.path.insert(0, BASE)
import analyze_suite as A  # noqa: E402


def write(out, name, samples):
    counts = {}
    for row in samples:
        key = "".join(map(str, row))[::-1]          # emit qiskit order like most SDKs
        counts[key] = counts.get(key, 0) + 1
    json.dump({"counts": counts}, open(os.path.join(out, name + ".json"), "w"))


def main(scn, out):
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(7)
    man = json.load(open(os.path.join(BASE, "manifest.json")))
    noisy = scn in ("hardware", "inflated")
    real = 120 if scn == "inflated" else 10 ** 9
    ro = np.clip(rng.lognormal(np.log(0.015), 0.6, 400), 0.002, 0.2)   # per-qubit readout error
    eps = 0.003                                                       # error per qubit per layer

    for j in man["jobs"]:
        n, name = j["n"], j["name"]
        shots = j["shots"] if scn != "postselect" else j["shots"] // 5
        if n > 336 and scn == "hardware":
            open(os.path.join(out, name + ".txt"), "w").write("Error 400: circuit needs 337 qubits, device has 336")
            continue
        if j["test"] == "A" or j["test"] == "C":
            exp = np.array([int(c) for c in j["expected"]])
            layers = 0 if j["test"] == "A" else 2 * j["depth"]
            # local errors: each qubit picks up gate error from a small light cone
            pflip = 0.5 * (1 - (1 - eps) ** (1.3 * layers)) if noisy else 0.0
            rows = np.tile(exp, (shots, 1))
            rows ^= (rng.random(rows.shape) < pflip).astype(int)
        elif j["test"] == "B":
            if j["basis"] == "Z":
                if noisy:
                    walls = rng.random((shots, n)) < 0.01
                    walls[:, 0] = False
                    rows = (np.cumsum(walls, 1) + rng.integers(0, 2, (shots, 1))) % 2
                else:
                    rows = np.tile(rng.integers(0, 2, (shots, 1)), (1, n))
            else:
                f = (1 - eps) ** (2 * (n - 1) + n) if noisy else 1.0
                E = f * np.cos(n * j["phi"])
                rows = rng.integers(0, 2, (shots, n))
                want = np.where(rng.random(shots) < (1 + E) / 2, 0, 1)
                fix = (rows.sum(1) % 2) != want
                rows[fix, 0] ^= 1
        else:
            nq, probs = A.ideal_probs(os.path.join(BASE, j["file"]),
                                      os.path.join(os.path.expanduser("~"), ".cache", "ojanvu_suite"))
            f = (1 - eps) ** (n * j["cycles"]) if noisy else 1.0
            idx = rng.choice(len(probs), size=shots, p=probs / probs.sum())
            rows = np.array([[int(c) for c in format(i, f"0{n}b")] for i in idx])
            bad = rng.random(shots) > f
            rows[bad] = rng.integers(0, 2, (bad.sum(), n))
        rows = np.array(rows, dtype=int)
        if noisy:
            rows ^= (rng.random(rows.shape) < ro[:n]).astype(int)
        if n > real:
            rows[:, real:] = rng.integers(0, 2, (rows.shape[0], n - real))
        write(out, name, rows)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
