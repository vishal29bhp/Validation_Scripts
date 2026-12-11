"""Generate the 2-qubit QCVV and VQE stress jobs as OpenQASM 2.0 files.

    python generate_qcvv_vqe.py        # writes circuits/*.qasm and manifest.json here

Every job uses 2 qubits and 100 shots, so each one is cheap and quick (~20 s
at Ojanvu's reported ~90 ms per qubit-shot). Needs numpy.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SHOTS = 100

# 2-qubit H2 Hamiltonian (parity mapping, two-qubit reduction, R = 0.735 A, in Hartree,
# electronic part only). Coefficients as used in the Qiskit textbook VQE example.
# The tests below do not depend on the chemistry: the exact ground energy of THIS
# matrix is computed here and is what the device is compared against.
H_TERMS = {"II": -1.052373245772859, "ZI": 0.39793742484318045,
           "IZ": -0.39793742484318045, "ZZ": -0.01128010425623538,
           "XX": 0.18093119978423156}
# Pauli string "AB" means A on q[0] and B on q[1].

P = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]),
     "Z": np.diag([1.0, -1.0])}


def h_matrix():
    # basis index = 2*b0 + b1 (q[0] is the most significant)
    return sum(c * np.kron(P[s[0]], P[s[1]]) for s, c in H_TERMS.items())


def ansatz_state(theta):
    """x q1; ry(theta) q0; cx q0,q1  ->  cos(t/2)|q0=0,q1=1> + sin(t/2)|q0=1,q1=0>."""
    v = np.zeros(4)
    v[0b01] = math.cos(theta / 2)
    v[0b10] = math.sin(theta / 2)
    return v


def header():
    return ["OPENQASM 2.0;", 'include "qelib1.inc";', "qreg q[2];", "creg c[2];"]


MEAS = ["measure q[0] -> c[0];", "measure q[1] -> c[1];"]
BASIS = {"Z": [], "X": ["h"], "Y": ["sdg", "h"]}


def basis_change(b0, b1):
    out = []
    for q, b in ((0, b0), (1, b1)):
        out += [f"{g} q[{q}];" for g in BASIS[b]]
    return out


def bell():
    return ["h q[0];", "cx q[0], q[1];"]


def main():
    H = h_matrix()
    evals = np.linalg.eigvalsh(H)
    thetas = np.linspace(0, 2 * math.pi, 20001)
    energies = [ansatz_state(t) @ H @ ansatz_state(t) for t in thetas]
    t_opt = float(thetas[int(np.argmin(energies))])
    jobs = []

    def add(name, group, lines, priority, **meta):
        jobs.append(dict(name=name, group=group, priority=priority, shots=SHOTS, n=2,
                         qasm=header() + lines + MEAS, **meta))

    # K. bit-order calibration: flip only q[0]
    add("K0_bitorder", "K", ["x q[0];"], 1, expected_ascending="10")

    # Q1. CHSH on a Bell pair (non-Clifford measurement angles)
    for label, a, b, sign in (("a0_b45", 0, 45, +1), ("a0_bm45", 0, -45, +1),
                              ("a90_b45", 90, 45, +1), ("a90_bm45", 90, -45, -1)):
        add(f"Q1_chsh_{label}", "CHSH",
            bell() + [f"ry({math.radians(-a):.9f}) q[0];", f"ry({math.radians(-b):.9f}) q[1];"],
            1, a_deg=a, b_deg=b, sign=sign)

    # Q2. Pauli correlators of the same Bell pair (Clifford-only measurements)
    for pp in ("XX", "ZZ", "XZ", "ZX"):
        add(f"Q2_pauli_{pp}", "PAULI", bell() + basis_change(pp[0], pp[1]), 1, pauli=pp)
    add("Q2_pauli_YY", "PAULI", bell() + basis_change("Y", "Y"), 2, pauli="YY")

    # Q3. Controlled-phase interference at non-Clifford angles
    for k in (1, 2, 3):
        th = k * math.pi / 4
        add(f"Q3_cphase_{k}pi4", "CPHASE",
            ["h q[0];", "h q[1];",
             f"u1({th / 2:.9f}) q[0];", "cx q[0], q[1];", f"u1({-th / 2:.9f}) q[1];",
             "cx q[0], q[1];", f"u1({th / 2:.9f}) q[1];",
             "h q[0];", "h q[1];"], 2, phase=th)

    # V. VQE energy, measured term by term
    t_mid = math.pi / 2                       # maximally entangled point
    t_3 = (t_opt + t_mid) / 2
    ans = lambda t: ["x q[1];", f"ry({t:.9f}) q[0];", "cx q[0], q[1];"]
    for tag, t, pri, bases in (("t1", t_opt, 1, ("Z", "X")),
                               ("t2", t_mid, 1, ("Z", "X", "Y")),
                               ("t3", t_3, 2, ("Z", "X"))):
        for b in bases:
            add(f"V_{tag}_{b}", "VQE", ans(t) + basis_change(b, b), pri, theta=t, basis=b, point=tag)
    for r in (2, 3):
        add(f"V_t1_Z_rep{r}", "VQE", ans(t_opt) + basis_change("Z", "Z"), 1,
            theta=t_opt, basis="Z", point="t1", repeat=r)

    cdir = os.path.join(HERE, "circuits")
    os.makedirs(cdir, exist_ok=True)
    for j in jobs:
        with open(os.path.join(cdir, j["name"] + ".qasm"), "w") as f:
            f.write("\n".join(j.pop("qasm")) + "\n")
        j["file"] = f"circuits/{j['name']}.qasm"
    man = {"hamiltonian_terms": H_TERMS, "exact_ground_energy": float(evals[0]),
           "theta_opt": t_opt, "ansatz_min_energy": float(min(energies)), "jobs": jobs}
    json.dump(man, open(os.path.join(HERE, "manifest.json"), "w"), indent=1)
    for pr in (1, 2):
        js = [j for j in jobs if j["priority"] == pr]
        print(f"priority {pr}: {len(js)} jobs, {sum(j['shots'] for j in js)} shots")
    print(f"exact ground energy {evals[0]:.6f} Ha, ansatz min {min(energies):.6f} at theta={t_opt:.4f}")


if __name__ == "__main__":
    main()
