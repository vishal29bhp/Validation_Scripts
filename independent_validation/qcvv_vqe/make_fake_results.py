"""Synthetic results for testing analyze_qcvv_vqe.py.

    python make_fake_results.py SCENARIO OUTDIR

hardware     real-looking noisy device (5% depolarizing, 2% readout error)
exact        returns N x ideal probability as counts (no shot noise)
clifford     arbitrary angles snapped to the nearest multiple of 90 degrees
product      each qubit sampled independently (no entanglement)
"""
import json
import math
import os
import re
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from analyze_suite import simulate_qasm  # noqa: E402


def snap(path):
    text = open(path).read()

    def rep(m):
        v = float(m.group(2))
        return f"{m.group(1)}({round(v / (math.pi / 2)) * math.pi / 2:.9f})"
    fd, tmp = tempfile.mkstemp(suffix=".qasm")
    os.write(fd, re.sub(r"(ry|rz|u1)\(([-0-9.e]+)\)", rep, text).encode())
    os.close(fd)
    return tmp


def main(scn, out):
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(11)
    man = json.load(open(os.path.join(HERE, "manifest.json")))
    for j in man["jobs"]:
        path = os.path.join(HERE, j["file"])
        if scn == "clifford":
            path = snap(path)
        p = simulate_qasm(path)[1]
        N = j["shots"]
        if scn == "hardware":
            p = 0.95 * p + 0.05 / 4
        if scn == "exact":
            cnt = np.round(N * p).astype(int)
        elif scn == "product":
            p0 = p[2] + p[3]
            p1 = p[1] + p[3]
            b0 = rng.random(N) < p0
            b1 = rng.random(N) < p1
            cnt = np.bincount(2 * b0 + b1, minlength=4)
        else:
            idx = rng.choice(4, size=N, p=p / p.sum())
            if scn == "hardware":
                b0 = (idx >> 1) ^ (rng.random(N) < 0.02)
                b1 = (idx & 1) ^ (rng.random(N) < 0.02)
                idx = 2 * b0 + b1
            cnt = np.bincount(idx, minlength=4)
        counts = {f"{i & 1}{i >> 1}": int(c) for i, c in enumerate(cnt) if c}   # qiskit order
        json.dump({"counts": counts}, open(os.path.join(out, j["name"] + ".json"), "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
