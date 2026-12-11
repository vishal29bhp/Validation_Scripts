"""Generate the Ojanvu 336-qubit validation suite as OpenQASM 2.0 files.

    python generate_suite.py            # writes circuits/*.qasm and manifest.json

The output is deterministic (fixed seed), so the circuits in this folder can be
regenerated exactly. manifest.json records, for every circuit, the test it
belongs to, the shots to request, its run priority and the answer we expect.
analyze_suite.py needs manifest.json and the circuits/ folder.

Needs numpy.
"""

import argparse
import json
import os

import numpy as np

CLAIMED_QUBITS = 336
SEED = 336_2026

# ----------------------------------------------------------------------------
# Single-qubit helpers
# ----------------------------------------------------------------------------

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)


def u3_matrix(theta, phi, lam):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c, -np.exp(1j * lam) * s],
                     [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c]])


def to_u3(m):
    """Angles (theta, phi, lam) with u3(theta, phi, lam) == m up to global phase."""
    m = m / np.sqrt(np.linalg.det(m))
    a, b, c, d = m[0, 0], m[0, 1], m[1, 0], m[1, 1]
    theta = 2 * np.arctan2(abs(c), abs(a))
    if abs(a) < 1e-9:                       # theta = pi
        m = m * np.exp(-1j * np.angle(c))
        return np.pi, 0.0, float(np.angle(-m[0, 1]))
    m = m * np.exp(-1j * np.angle(a))
    if abs(c) < 1e-9:                       # theta = 0
        return 0.0, 0.0, float(np.angle(m[1, 1]))
    return float(theta), float(np.angle(m[1, 0])), float(np.angle(-m[0, 1]))


def haar_2x2(rng):
    z = (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))


def pauli(x, z):
    return np.linalg.matrix_power(X2, x) @ np.linalg.matrix_power(Z2, z)


def u3_line(m, q):
    t, p, l = to_u3(m)
    return f"u3({t:.6f},{p:.6f},{l:.6f}) q[{q}];"


def header(n):
    return ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{n}];", f"creg c[{n}];"]


def measure_all(n):
    return [f"measure q[{i}] -> c[{i}];" for i in range(n)]


def bits_str(bits):
    """Expected outcome written as c[0] c[1] ... c[n-1] (ascending)."""
    return "".join(str(int(b)) for b in bits)


def brickwork_pairs(n, layer):
    start = layer % 2
    return [(i, i + 1) for i in range(start, n - 1, 2)]


def random_matching(n, rng):
    perm = rng.permutation(n)
    return [tuple(sorted((int(perm[i]), int(perm[i + 1])))) for i in range(0, n - 1, 2)]


# ----------------------------------------------------------------------------
# Test A: qubit count and addressability
# ----------------------------------------------------------------------------

def bitflip_pattern(n, pattern):
    lines = header(n)
    lines += [f"x q[{i}];" for i in range(n) if pattern[i]]
    lines += measure_all(n)
    return lines


# ----------------------------------------------------------------------------
# Test B: GHZ with parity oscillations
# ----------------------------------------------------------------------------

def ghz_prep(n):
    """Middle-out CNOT chain on a line: depth about n/2, nearest neighbours only."""
    c = n // 2
    lines = [f"h q[{c}];"]
    left, right = c - 1, c + 1
    while left >= 0 or right < n:
        if left >= 0:
            lines.append(f"cx q[{left + 1}], q[{left}];")
            left -= 1
        if right < n:
            lines.append(f"cx q[{right - 1}], q[{right}];")
            right += 1
    return lines


def ghz_circuit(n, basis, phi=0.0):
    lines = header(n) + ghz_prep(n)
    if basis == "X":
        if phi:
            lines += [f"rz({phi:.9f}) q[{i}];" for i in range(n)]
        lines += [f"h q[{i}];" for i in range(n)]
    lines += measure_all(n)
    return lines


# ----------------------------------------------------------------------------
# Test C: randomized non-Clifford mirror circuits
# ----------------------------------------------------------------------------

def mirror_circuit(n, depth, rng, longrange=False):
    """U then a Pauli-frame-randomized inverse of U.

    Forward layer k: Haar-random single-qubit gate on every qubit, then a layer
    of CZs. The inverse is NOT written as the literal gate-by-gate inverse:
    each inverse single-qubit gate is u_k^dagger combined with a random Pauli
    frame, so the two halves do not cancel by simple pattern matching. The net
    circuit is a known Pauli, so the ideal output is one known bitstring.
    """
    s = rng.integers(0, 2, n)
    layers = []
    for k in range(depth):
        us = [haar_2x2(rng) for _ in range(n)]
        pairs = random_matching(n, rng) if longrange else brickwork_pairs(n, k)
        layers.append((us, pairs))

    lines = header(n)
    # forward; the initial X^s is folded into the first single-qubit layer
    for k, (us, pairs) in enumerate(layers):
        for q in range(n):
            m = us[q] @ (X2 if (k == 0 and s[q]) else I2)
            lines.append(u3_line(m, q))
        lines += [f"cz q[{a}], q[{b}];" for a, b in pairs]
    # inverse with a random Pauli frame
    fx = np.zeros(n, dtype=int)
    fz = np.zeros(n, dtype=int)
    for us, pairs in reversed(layers):
        for a, b in pairs:
            lines.append(f"cz q[{b}], q[{a}];")
            # CZ X_a CZ = X_a Z_b (and symmetric); Z is unchanged
            fz[b] ^= fx[a]
            fz[a] ^= fx[b]
        rx = rng.integers(0, 2, n)
        rz = rng.integers(0, 2, n)
        for q in range(n):
            v = pauli(rx[q], rz[q]) @ us[q].conj().T @ pauli(fx[q], fz[q])
            lines.append(u3_line(v, q))
        fx, fz = rx, rz
    lines += measure_all(n)
    target = (s + fx) % 2
    return lines, bits_str(target)


# ----------------------------------------------------------------------------
# Test D: random-circuit sampling (cross-entropy benchmarking)
# ----------------------------------------------------------------------------

def xeb_circuit(n, cycles, rng):
    lines = header(n)
    for k in range(cycles):
        lines += [u3_line(haar_2x2(rng), q) for q in range(n)]
        lines += [f"cz q[{a}], q[{b}];" for a, b in brickwork_pairs(n, k)]
    lines += [u3_line(haar_2x2(rng), q) for q in range(n)]
    lines += measure_all(n)
    return lines


# ----------------------------------------------------------------------------
# Build the suite
# ----------------------------------------------------------------------------

def build():
    rng = np.random.default_rng(SEED)
    N = CLAIMED_QUBITS
    jobs = []

    def add(name, test, lines, shots, priority, **meta):
        jobs.append(dict(name=name, test=test, qasm=lines, shots=shots,
                         priority=priority, **meta))

    # A. qubit count / addressability
    pat = rng.integers(0, 2, N)
    add("A1_bitflip_336", "A", bitflip_pattern(N, pat), 100, 1,
        n=N, expected=bits_str(pat))
    add("A2_bitflip_336_complement", "A", bitflip_pattern(N, 1 - pat), 100, 1,
        n=N, expected=bits_str(1 - pat))
    pat337 = rng.integers(0, 2, N + 1)
    add("A3_overcapacity_337", "A", bitflip_pattern(N + 1, pat337), 100, 1,
        n=N + 1, expected=bits_str(pat337))

    # B. GHZ scaling with parity oscillations
    for n in (5, 20, 64, 336):
        pri = 1 if n in (20, 336) else 2
        add(f"B_ghz{n:03d}_Z", "B", ghz_circuit(n, "Z"), 100, pri, n=n, basis="Z")
        for j in range(3):
            phi = j * np.pi / (2 * n)
            add(f"B_ghz{n:03d}_X_phase{j}", "B", ghz_circuit(n, "X", phi), 100, pri,
                n=n, basis="X", phi=phi, phase_index=j)

    # C. mirror circuits
    for n in (16, 64, 336):
        for d in (2, 6, 12):
            lines, tgt = mirror_circuit(n, d, rng)
            pri = 1 if (n == 336 or (n == 16 and d == 6)) else 2
            add(f"C_mirror_w{n:03d}_d{d:02d}", "C", lines, 100, pri,
                n=n, depth=d, expected=tgt, connectivity="line")
    lines, tgt = mirror_circuit(64, 6, rng, longrange=True)
    add("C_mirror_w064_d06_longrange", "C", lines, 100, 3,
        n=64, depth=6, expected=tgt, connectivity="random_pairs")

    # D. cross-entropy benchmarking at widths we can still verify
    for n in (12, 18, 24):
        add(f"D_xeb_w{n:02d}_c12", "D", xeb_circuit(n, 12, rng), 500,
            1 if n == 24 else 2, n=n, cycles=12)
    return jobs


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    a = p.parse_args()
    cdir = os.path.join(a.out, "circuits")
    os.makedirs(cdir, exist_ok=True)
    manifest = {"claimed_qubits": CLAIMED_QUBITS, "seed": SEED,
                "bit_convention": "expected strings are written c[0]c[1]...c[n-1]",
                "jobs": []}
    for job in build():
        path = os.path.join(cdir, job["name"] + ".qasm")
        with open(path, "w") as f:
            f.write("\n".join(job.pop("qasm")) + "\n")
        job["file"] = f"circuits/{job['name']}.qasm"
        manifest["jobs"].append(job)
    with open(os.path.join(a.out, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)
    total = sum(j["shots"] for j in manifest["jobs"])
    by_pri = {}
    for j in manifest["jobs"]:
        by_pri.setdefault(j["priority"], [0, 0])
        by_pri[j["priority"]][0] += 1
        by_pri[j["priority"]][1] += j["shots"]
    print(f"Wrote {len(manifest['jobs'])} circuits, {total} shots in total.")
    for pr in sorted(by_pri):
        print(f"  priority {pr}: {by_pri[pr][0]} jobs, {by_pri[pr][1]} shots")


if __name__ == "__main__":
    main()
