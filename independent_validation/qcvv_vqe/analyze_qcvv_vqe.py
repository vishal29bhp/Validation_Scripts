"""Analyze the 2-qubit QCVV + VQE stress jobs and report what failed.

Save each job's export as results/<job name>.json (same names as circuits/),
then run:

    python analyze_qcvv_vqe.py                 # uses ./results
    python analyze_qcvv_vqe.py --results DIR --out report.txt

Needs numpy, and ../analyze_suite.py (it reuses its result loader and simulator).
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from analyze_suite import load_result, normalize_keys, simulate_qasm  # noqa: E402

PAULI = {"X": np.array([[0, 1], [1, 0]], dtype=complex),
         "Y": np.array([[0, -1j], [1j, 0]]),
         "Z": np.diag([1.0 + 0j, -1.0])}
HA_TO_KCAL = 627.509


def ry(t):
    c, s = math.cos(t / 2), math.sin(t / 2)
    return np.array([[c, -s], [s, c]], dtype=complex)


def chi2_sf_lower(x, k):
    """P(chi2_k <= x), Wilson-Hilferty approximation (good enough for flags)."""
    if k <= 0:
        return float("nan")
    z = ((x / k) ** (1 / 3) - (1 - 2 / (9 * k))) / math.sqrt(2 / (9 * k))
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


class Rep:
    def __init__(self):
        self.lines, self.flags = [], []

    def h(self, t):
        self.lines += ["", t, "-" * len(t)]

    def p(self, t=""):
        self.lines.append(t)

    def flag(self, cat, sev, t):
        self.flags.append((cat, sev, t))
        self.lines.append(f"  !! [{sev}] {t}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--bit-order", choices=["auto", "qiskit", "ascending"], default="auto")
    ap.add_argument("--out")
    a = ap.parse_args()
    man = json.load(open(os.path.join(HERE, "manifest.json")))
    jobs = {j["name"]: j for j in man["jobs"]}
    R = Rep()

    # ---------------------------------------------------------------- load
    raw, missing = {}, []
    for name, j in jobs.items():
        kind, data = load_result(os.path.join(a.results, name))
        if kind == "counts":
            raw[name] = normalize_keys(data, 2)
        elif kind == "rejected":
            R.p(f"  {name}: rejected -> {data[:100]!r}")
        else:
            missing.append(name)
    R.h("0. Data")
    R.p(f"  {len(raw)} results loaded, {len(missing)} not run yet.")
    if not raw:
        R.p("  No results yet. Save each export into the results folder (see README).")
        print("\n".join(R.lines))
        return
    short = [(n, sum(c.values())) for n, c in raw.items() if sum(c.values()) < 0.98 * jobs[n]["shots"]]
    if short:
        R.flag("integrity", "MEDIUM", f"{len(short)} job(s) returned fewer shots than requested "
               f"(e.g. {short[0][0]}: {short[0][1]}). Discarded shots bias every number below.")

    order = a.bit_order
    if order == "auto":
        if "K0_bitorder" in raw:
            top = max(raw["K0_bitorder"], key=raw["K0_bitorder"].get)
            order = "ascending" if top == "10" else "qiskit" if top == "01" else "qiskit"
            R.p(f"  Bit order from K0 (x on q[0] only): top outcome {top!r} -> {order}")
            if top not in ("10", "01"):
                R.flag("function", "HIGH", f"K0 put X on q[0] only, but the top outcome was {top!r}.")
        else:
            order = "qiskit"
            R.p("  K0 not run; assuming qiskit bit order (rightmost character = c[0]).")
    asc = {n: {(k[::-1] if order == "qiskit" else k): v for k, v in c.items()} for n, c in raw.items()}

    def probs(name):
        c = asc[name]
        tot = sum(c.values())
        return np.array([c.get(f"{i >> 1}{i & 1}", 0) / tot for i in range(4)]), tot

    def corr(name, which="joint"):
        p, tot = probs(name)
        sgn = {"joint": [1, -1, -1, 1], "q0": [1, 1, -1, -1], "q1": [1, -1, 1, -1]}[which]
        e = float(np.dot(sgn, p))
        return e, math.sqrt(max(1 - e * e, 1e-4) / tot)

    ideal = {n: simulate_qasm(os.path.join(HERE, jobs[n]["file"]))[1] for n in asc}

    # ---------------------------------------------------------------- variance
    R.h("1. Shot-noise variance (is the device sampling, or printing probabilities?)")
    chi_tot, dof_tot, exact_hits, considered = 0.0, 0, 0, 0
    for n in sorted(asc):
        p_id = ideal[n]
        if (p_id > 0.05).sum() < 2:
            continue
        cnt = np.array([asc[n].get(f"{i >> 1}{i & 1}", 0) for i in range(4)], dtype=float)
        N = cnt.sum()
        m = p_id > 1e-9
        e = N * p_id[m]
        chi_tot += float(((cnt[m] - e) ** 2 / e).sum())
        dof_tot += int(m.sum()) - 1
        considered += 1
        if np.all(np.abs(cnt[m] - np.round(e)) <= 1):
            exact_hits += 1
    if considered:
        lower = chi2_sf_lower(chi_tot, dof_tot)
        R.p(f"  Over {considered} jobs with random outcomes: chi2 = {chi_tot:.1f} on {dof_tot} dof "
            f"(an honest sampler gives ~{dof_tot}; real noise pushes it higher). P(chi2 this small) = {lower:.2g}")
        R.p(f"  Jobs whose counts equal N x ideal probability to within 1 count: {exact_hits}/{considered}")
        if lower < 1e-3 or exact_hits >= max(3, considered // 2):
            R.flag("simulator", "HIGH",
                   "The counts fluctuate LESS than random sampling allows. Real measurements, and even "
                   "a sampling simulator, show shot noise of about sqrt(N p (1-p)). Counts this close "
                   "to the exact probabilities are computed, not measured.")
    reps = [n for n in ("V_t1_Z", "V_t1_Z_rep2", "V_t1_Z_rep3") if n in asc]
    if len(reps) >= 2:
        tab = np.array([[asc[n].get(f"{i >> 1}{i & 1}", 0) for i in range(4)] for n in reps], float)
        tab = tab[:, tab.sum(0) > 0]
        exp = np.outer(tab.sum(1), tab.sum(0)) / tab.sum()
        chi = float(((tab - exp) ** 2 / exp).sum())
        dof = (tab.shape[0] - 1) * (tab.shape[1] - 1)
        lo = chi2_sf_lower(chi, dof) if dof else float("nan")
        R.p(f"  Identical job run {len(reps)} times: counts {[list(map(int, r)) for r in tab]}; "
            f"homogeneity chi2 = {chi:.2f} on {dof} dof")
        if dof and all((tab[0] == r).all() for r in tab[1:]):
            R.flag("simulator", "HIGH", "Repeated identical jobs returned exactly the same counts. "
                   "Independent quantum measurements cannot do that at 100 shots.")
        elif dof and lo > 0.999:
            R.flag("simulator", "MEDIUM", "Repeated jobs differ much more than shot noise allows "
                   "(drift or instability between runs).")
        elif dof and lo < 0.01:
            R.flag("simulator", "LOW", "Repeated jobs agree with each other more closely than shot noise allows.")

    # ---------------------------------------------------------------- CHSH
    R.h("2. CHSH Bell test (non-Clifford measurement angles)")
    chsh = [n for n in jobs if jobs[n]["group"] == "CHSH"]
    S = Svar = None
    if all(n in asc for n in chsh):
        S, Svar = 0.0, 0.0
        for n in chsh:
            e, s = corr(n)
            S += jobs[n]["sign"] * e
            Svar += s * s
            R.p(f"  {n:20s} E = {e:+.3f} +/- {s:.3f}  (ideal {np.cos(math.radians(jobs[n]['a_deg'] - jobs[n]['b_deg'])):+.3f})")
        S = abs(S)
        R.p(f"  |S| = {S:.3f} +/- {math.sqrt(Svar):.3f}   (classical limit 2, quantum max 2.828)")
        if S + 3 * math.sqrt(Svar) < 2:
            R.flag("entanglement", "HIGH", f"CHSH |S| = {S:.2f} is below the classical limit of 2. "
                   "No entanglement between the two qubits is demonstrated.")
        elif S - 3 * math.sqrt(Svar) > 2:
            R.p("  -> Bell violation: the two qubits are genuinely entangled.  PASS")
    else:
        R.p("  incomplete")

    # ---------------------------------------------------------------- consistency
    R.h("3. Do the Pauli and CHSH results describe the SAME quantum state?")
    T, Tsig = {}, {}
    for pp in ("XX", "ZZ", "XZ", "ZX", "YY"):
        n = f"Q2_pauli_{pp}"
        if n in asc:
            T[pp], Tsig[pp] = corr(n)
            R.p(f"  <{pp}> = {T[pp]:+.3f} +/- {Tsig[pp]:.3f}")
    if all(k in T for k in ("XX", "YY", "ZZ")):
        F = (1 + T["XX"] - T["YY"] + T["ZZ"]) / 4
        sF = 0.25 * math.sqrt(Tsig["XX"] ** 2 + Tsig["YY"] ** 2 + Tsig["ZZ"] ** 2)
        R.p(f"  Bell-state fidelity from Paulis = {F:.3f} +/- {sF:.3f}  (> 0.5 means entangled)")
    if all(k in T for k in ("XX", "ZZ", "XZ", "ZX")) and S is not None:
        worst = 0.0
        Spred, Spvar = 0.0, 0.0
        for n in chsh:
            j = jobs[n]
            cs = []
            for ang in (j["a_deg"], j["b_deg"]):
                Rm = ry(math.radians(-ang))
                O = Rm.conj().T @ PAULI["Z"] @ Rm
                cs.append({k: float(np.real(np.trace(O @ PAULI[k])) / 2) for k in "XZ"})
            ep = sum(cs[0][x] * cs[1][y] * T[x + y] for x in "XZ" for y in "XZ")
            vp = sum((cs[0][x] * cs[1][y] * Tsig[x + y]) ** 2 for x in "XZ" for y in "XZ")
            em, sm = corr(n)
            z = (em - ep) / math.sqrt(sm * sm + vp)
            worst = max(worst, abs(z))
            Spred += j["sign"] * ep
            Spvar += vp
            R.p(f"  {n:20s} measured {em:+.3f}, predicted from Pauli data {ep:+.3f}  (z = {z:+.1f})")
        R.p(f"  CHSH predicted from Pauli data |S| = {abs(Spred):.3f} vs measured {S:.3f}")
        if worst > 4:
            R.flag("nonclifford", "HIGH",
                   "Measuring at 45 degrees gives results that do NOT follow from the same state measured "
                   "along X and Z. In quantum mechanics a rotated measurement is a fixed mix of the X and "
                   "Z ones, for any state, noisy or not. The device handles Clifford (90 degree) operations "
                   "and arbitrary angles differently, as a Clifford/stabilizer engine would.")
        elif abs(Spred) > 2.2 and S < 2:
            R.flag("nonclifford", "HIGH",
                   f"The Pauli correlators imply |S| = {abs(Spred):.2f} > 2, but the CHSH jobs give {S:.2f}.")

    # ---------------------------------------------------------------- CPHASE
    R.h("4. Controlled-phase interference at non-Clifford angles")
    for n in sorted(x for x in asc if jobs[x]["group"] == "CPHASE"):
        p, tot = probs(n)
        th = jobs[n]["phase"]
        pid = (10 + 6 * math.cos(th)) / 16
        s = math.sqrt(pid * (1 - pid) / tot)
        z = (p[0] - pid) / s
        R.p(f"  {n:18s} P(00) = {p[0]:.3f}, ideal {pid:.3f} (z = {z:+.1f})")
        if abs(z) > 4 and abs(p[0] - pid) > 0.25:
            R.flag("nonclifford", "MEDIUM" if abs(round(th / (math.pi / 2)) - th / (math.pi / 2)) < 1e-6 else "HIGH",
                   f"{n}: P(00) = {p[0]:.2f} vs ideal {pid:.2f}. A controlled phase of "
                   f"{math.degrees(th):.0f} degrees is not applied correctly.")

    # ---------------------------------------------------------------- VQE
    R.h("5. VQE: H2 energy measured term by term")
    Ht = man["hamiltonian_terms"]
    E0 = man["exact_ground_energy"]
    R.p(f"  Exact ground energy of this Hamiltonian: {E0:.6f} Ha")
    from generate_qcvv_vqe import ansatz_state, h_matrix  # noqa: E402
    Hm = h_matrix()
    for pt in ("t1", "t2", "t3"):
        zn, xn = f"V_{pt}_Z", f"V_{pt}_X"
        if zn not in asc or xn not in asc:
            continue
        th = jobs[zn]["theta"]
        pz, nz = probs(zn)
        z0 = np.array([1, 1, -1, -1]); z1 = np.array([1, -1, 1, -1])
        v = Ht["ZI"] * z0 + Ht["IZ"] * z1 + Ht["ZZ"] * z0 * z1
        mz = float(pz @ v)
        vz = float(pz @ (v - mz) ** 2) / nz
        xx, sx = corr(xn)
        E = Ht["II"] + mz + Ht["XX"] * xx
        sE = math.sqrt(vz + (Ht["XX"] * sx) ** 2)
        Eid = float(ansatz_state(th) @ Hm @ ansatz_state(th))
        R.p(f"  theta={th:.3f}: E = {E:.4f} +/- {sE:.4f} Ha, ideal {Eid:.4f} "
            f"(error {1000 * (E - Eid):+.1f} mHa = {HA_TO_KCAL * (E - Eid):+.2f} kcal/mol)")
        if abs(E - Eid) > 5 * sE and abs(E - Eid) > 0.15:
            R.flag("vqe", "MEDIUM", f"theta={th:.3f}: energy {E:.3f} Ha is far from the {Eid:.3f} Ha this "
                   "ansatz angle must give (more than noise can explain). The rotation angle is not being "
                   "applied as written.")
        if E < E0 - 3 * sE - 1e-3:
            R.flag("vqe", "HIGH", f"theta={th:.3f}: measured energy {E:.4f} Ha is BELOW the exact ground "
                   f"energy {E0:.4f}. No physical state can do that (variational principle). The "
                   "numbers are not coming from a real measured state.")
        if pt == "t1":
            R.p(f"  -> distance from exact ground energy: {1000 * (E - E0):+.2f} mHa "
                "(chemical accuracy is 1.6 mHa; at 100 shots the statistical error alone is "
                f"{1000 * sE:.1f} mHa)")
            if abs(E - E0) < 0.2 * sE and sE > 0.002:
                R.flag("simulator", "LOW", "The VQE energy is much closer to exact than its own shot noise "
                       "allows. Check that the result is a real measurement.")
    if all(f"V_t2_{b}" in asc for b in "ZXY"):
        bz, _ = corr("V_t2_Z", "q0")
        bx, _ = corr("V_t2_X", "q0")
        by, _ = corr("V_t2_Y", "q0")
        r = math.sqrt(bx * bx + by * by + bz * bz)
        zz, _ = corr("V_t2_Z")
        xx, _ = corr("V_t2_X")
        yy, _ = corr("V_t2_Y")
        Fpsi = (1 + xx + yy - zz) / 4
        R.p(f"  theta=pi/2 (maximally entangled): q[0] alone has Bloch vector length {r:.3f} (ideal 0.00: "
            "a qubit that is entangled with another looks completely random on its own)")
        R.p(f"  Two-qubit fidelity with (|01>+|10>)/sqrt2 = {Fpsi:.3f} (> 0.5 means entangled)")
        if r > 0.5:
            R.flag("entanglement", "HIGH",
                   f"At the maximally entangled VQE point, q[0] on its own looks like a pure state "
                   f"(Bloch length {r:.2f}, should be ~0). The qubits are being treated as separate "
                   "single-qubit states, which matches 'reconstructing <X> from <Z> assuming a pure "
                   "state' rather than measuring an entangled pair.")
        if Fpsi < 0.5:
            R.flag("entanglement", "HIGH", f"VQE ansatz fidelity {Fpsi:.2f} < 0.5: the ansatz state is not entangled.")

    # ---------------------------------------------------------------- verdict
    R.h("VERDICT")
    titles = {"simulator": "Signs results are computed, not measured",
              "entanglement": "Signs there is no real two-qubit entanglement",
              "nonclifford": "Signs non-Clifford (arbitrary-angle) operations are not real",
              "vqe": "VQE physics violations", "function": "Basic function", "integrity": "Data integrity"}
    for cat, t in titles.items():
        fl = [f for f in R.flags if f[0] == cat]
        R.p(f"{t}: {len(fl)}")
        for _, sev, txt in fl:
            R.p(f"   - [{sev}] {txt[:230]}{'...' if len(txt) > 230 else ''}")
    if not R.flags:
        R.p("No failures found in the results provided.")
    R.p(f"\n({len(raw)} results, {len(missing)} not run; bit order {order}.)")
    out = "\n".join(R.lines)
    print(out)
    if a.out:
        open(a.out, "w").write(out + "\n")


if __name__ == "__main__":
    main()
