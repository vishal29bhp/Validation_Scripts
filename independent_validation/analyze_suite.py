"""Analyze Ojanvu validation-suite results and report what they mean.

Put each job's result in results/ named after its circuit, for example
results/A1_bitflip_336.json. The JSON export from the web compiler works, so
does a bare {"bitstring": count} dict, or a CSV with "bitstring,count" rows.
If a job was REJECTED (expected for A3_overcapacity_337 on a real 336-qubit
device), save the error text as results/A3_overcapacity_337.txt.

    python analyze_suite.py                      # uses ./results
    python analyze_suite.py --results my_dir --bit-order auto

Needs numpy. The XEB check simulates up to 24 qubits (about 256 MB of RAM).
"""

import argparse
import csv
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ============================================================================
# Loading counts
# ============================================================================


def _find_counts(data):
    """Dig a {bitstring: count} dict out of an export, whatever its wrapper."""
    for _ in range(6):
        if isinstance(data, list) and data:
            data = data[0]
        elif isinstance(data, dict):
            for key in ("counts", "qasm_result", "result", "results", "data"):
                if key in data:
                    data = data[key]
                    if isinstance(data, str):
                        data = json.loads(data)
                    break
            else:
                return data
        else:
            break
    return data


def load_result(stem):
    """Returns ('counts', {key: count}) or ('rejected', text) or (None, None)."""
    for ext in (".json", ".csv", ".txt"):
        path = stem + ext
        if not os.path.exists(path):
            continue
        text = open(path, encoding="utf-8", errors="replace").read()
        if ext == ".txt":
            try:
                data = json.loads(text)
            except ValueError:
                return "rejected", text.strip()
        elif ext == ".csv":
            data = {}
            for row in csv.reader(text.splitlines()):
                if len(row) >= 2 and re.fullmatch(r"[01 ]+|0x[0-9a-fA-F]+", row[0].strip()):
                    data[row[0].strip()] = data.get(row[0].strip(), 0) + int(float(row[1]))
        else:
            data = json.loads(text)
        data = _find_counts(data)
        if not isinstance(data, dict):
            return "rejected", text.strip()[:300]
        return "counts", data
    return None, None


def normalize_keys(raw, n):
    """Turn raw keys into plain bitstrings of the device's own width."""
    out = {}
    for k, v in raw.items():
        k = str(k).strip()
        if k.lower().startswith("0x"):
            k = bin(int(k, 16))[2:].zfill(n)
        k = k.replace(" ", "").replace("|", "").replace(">", "").replace("_", "")
        if set(k) - {"0", "1"}:
            raise ValueError(f"Unexpected count key {k[:40]!r}")
        out[k] = out.get(k, 0) + int(v)
    return out


def to_ascending(key, order):
    """Return the key written c[0]c[1]...c[n-1]."""
    return key[::-1] if order == "qiskit" else key


# ============================================================================
# A tiny OpenQASM 2 statevector simulator (for the XEB check only)
# ============================================================================


def _u3(t, p, l):
    c, s = math.cos(t / 2), math.sin(t / 2)
    return np.array([[c, -np.exp(1j * l) * s],
                     [np.exp(1j * p) * s, np.exp(1j * (p + l)) * c]], dtype=np.complex128)


_FIXED = {
    "h": np.array([[1, 1], [1, -1]]) / math.sqrt(2),
    "x": np.array([[0, 1], [1, 0]]),
    "y": np.array([[0, -1j], [1j, 0]]),
    "z": np.diag([1, -1]),
    "s": np.diag([1, 1j]),
    "sdg": np.diag([1, -1j]),
    "t": np.diag([1, np.exp(1j * math.pi / 4)]),
    "tdg": np.diag([1, np.exp(-1j * math.pi / 4)]),
}


def _angle(expr):
    return float(eval(expr, {"__builtins__": {}}, {"pi": math.pi}))


def _apply_1q(psi, g, q, n):
    v = psi.reshape(2 ** q, 2, -1)
    a0, a1 = v[:, 0, :].copy(), v[:, 1, :]
    v[:, 0, :] = g[0, 0] * a0 + g[0, 1] * a1
    v[:, 1, :] = g[1, 0] * a0 + g[1, 1] * a1


def _apply_2q(psi, name, a, b, n):
    lo, hi = min(a, b), max(a, b)
    v = psi.reshape(2 ** lo, 2, 2 ** (hi - lo - 1), 2, -1)
    if name == "cz":
        v[:, 1, :, 1, :] *= -1
        return
    # cx: flip target where control is 1
    if a < b:
        t = v[:, 1, :, 0, :].copy()
        v[:, 1, :, 0, :] = v[:, 1, :, 1, :]
        v[:, 1, :, 1, :] = t
    else:
        t = v[:, 0, :, 1, :].copy()
        v[:, 0, :, 1, :] = v[:, 1, :, 1, :]
        v[:, 1, :, 1, :] = t


def simulate_qasm(path, max_qubits=26):
    """Ideal output probabilities, indexed by the ascending bitstring c[0]..c[n-1]."""
    n = None
    psi = None
    pending = {}

    def flush(q):
        if q in pending:
            _apply_1q(psi, pending.pop(q), q, n)

    for ln in open(path).read().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith(("OPENQASM", "include", "creg", "measure", "//", "barrier")):
            continue
        m = re.match(r"qreg q\[(\d+)\];", ln)
        if m:
            n = int(m.group(1))
            if n > max_qubits:
                raise ValueError(f"{n} qubits is too many to simulate")
            psi = np.zeros(2 ** n, dtype=np.complex128)
            psi[0] = 1
            continue
        m = re.match(r"(\w+)(?:\(([^)]*)\))?\s+(.+);", ln)
        name, args = m.group(1), m.group(2)
        qs = [int(x) for x in re.findall(r"q\[(\d+)\]", m.group(3))]
        if name in ("cz", "cx"):
            for q in qs:
                flush(q)
            _apply_2q(psi, name, qs[0], qs[1], n)
            continue
        if name in ("u3", "u"):
            g = _u3(*[_angle(x) for x in args.split(",")])
        elif name == "ry":
            th = _angle(args)
            g = np.array([[math.cos(th / 2), -math.sin(th / 2)],
                          [math.sin(th / 2), math.cos(th / 2)]], dtype=np.complex128)
        elif name == "rx":
            th = _angle(args)
            g = np.array([[math.cos(th / 2), -1j * math.sin(th / 2)],
                          [-1j * math.sin(th / 2), math.cos(th / 2)]], dtype=np.complex128)
        elif name in ("rz", "u1", "p"):
            th = _angle(args)
            g = np.diag([np.exp(-1j * th / 2), np.exp(1j * th / 2)])
        elif name in _FIXED:
            g = np.asarray(_FIXED[name], dtype=np.complex128)
        else:
            raise ValueError(f"gate {name} not supported by the checker")
        q = qs[0]
        pending[q] = g @ pending.get(q, np.eye(2))
    for q in list(pending):
        flush(q)
    return n, np.abs(psi) ** 2


def ideal_probs(path, cache_dir):
    """simulate_qasm with an on-disk cache (the 24-qubit circuit takes ~1-2 min)."""
    os.makedirs(cache_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(path))[0]
    cache = os.path.join(cache_dir, stem + ".npy")
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(path):
        p = np.load(cache).astype(np.float64)
        return int(round(math.log2(len(p)))), p
    print(f"  (simulating {stem} ...)", file=sys.stderr)
    n, p = simulate_qasm(path)
    np.save(cache, p.astype(np.float32))
    return n, p


def ascending_index(bits):
    return int(bits, 2)   # c[0] is the most significant axis in simulate_qasm


# ============================================================================
# Statistics helpers
# ============================================================================


def changepoint(values, min_seg=8):
    """Best single split of a per-qubit series. Returns (index, left_mean, right_mean, z)."""
    v = np.asarray(values, dtype=float)
    n = len(v)
    best = None
    for k in range(min_seg, n - min_seg):
        l, r = v[:k], v[k:]
        se = math.sqrt(l.var(ddof=1) / len(l) + r.var(ddof=1) / len(r) + 1e-12)
        z = abs(l.mean() - r.mean()) / se
        if best is None or z > best[3]:
            best = (k, l.mean(), r.mean(), z)
    return best


def fit_decay(depths, vals):
    """Fit vals = A * lam**depth on the positive points. Returns (A, lam) or None."""
    pts = [(d, v) for d, v in zip(depths, vals) if v > 1e-3]
    if len(pts) < 2:
        return None
    d, v = np.array(pts).T
    slope, icpt = np.polyfit(d, np.log(v), 1)
    return math.exp(icpt), math.exp(slope)


class Report:
    def __init__(self):
        self.lines = []
        self.flags = []           # (category, severity, text)

    def h(self, text):
        self.lines += ["", text, "-" * len(text)]

    def p(self, text=""):
        self.lines.append(text)

    def flag(self, category, severity, text):
        self.flags.append((category, severity, text))
        self.lines.append(f"  !! [{severity}] {text}")

    def dump(self):
        return "\n".join(self.lines)


# ============================================================================
# Main analysis
# ============================================================================


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--manifest", default=os.path.join(HERE, "manifest.json"))
    ap.add_argument("--bit-order", choices=["auto", "qiskit", "ascending"], default="auto",
                    help="qiskit: rightmost character is c[0]. ascending: leftmost is c[0].")
    ap.add_argument("--out", help="also write the report to this file")
    ap.add_argument("--cache", default=os.path.join(os.path.expanduser("~"), ".cache", "ojanvu_suite"),
                    help="where simulated XEB probabilities are cached")
    a = ap.parse_args()

    man = json.load(open(a.manifest))
    base = os.path.dirname(os.path.abspath(a.manifest))
    jobs = {j["name"]: j for j in man["jobs"]}
    N = man["claimed_qubits"]
    R = Report()

    # ---------------------------------------------------------------- load
    res, rejected, missing, short = {}, {}, [], []
    R.h("0. Data integrity")
    for name, j in jobs.items():
        kind, data = load_result(os.path.join(a.results, name))
        if kind is None:
            missing.append(name)
            continue
        if kind == "rejected":
            rejected[name] = data
            R.p(f"  {name}: rejected / error -> {data[:120]!r}")
            continue
        counts = normalize_keys(data, j["n"])
        widths = {len(k) for k in counts}
        total = sum(counts.values())
        res[name] = counts
        msg = f"  {name}: {total} shots returned of {j['shots']} requested, {len(counts)} distinct outcomes"
        R.p(msg)
        if widths != {j["n"]}:
            R.flag("inflated", "HIGH",
                   f"{name}: result keys have {sorted(widths)} bits but the circuit measures {j['n']} "
                   "qubits. Bits were dropped or padded; the full register did not come back.")
        if total < 0.98 * j["shots"]:
            short.append((name, total, j["shots"]))
        elif total > 1.02 * j["shots"]:
            R.flag("integrity", "LOW", f"{name}: more shots than requested ({total}).")
    if short:
        kept = sum(t for _, t, _ in short) / sum(r for _, _, r in short)
        R.flag("integrity", "MEDIUM",
               f"{len(short)} job(s) returned fewer shots than requested (overall {kept:.0%} kept), e.g. "
               + ", ".join(f"{nm} {t}/{r}" for nm, t, r in short[:3])
               + ". Discarding shots ('faults rejected') post-selects the good ones and inflates every "
               "fidelity in this report. Ask Ojanvu exactly what the rejection rule is, and treat high "
               "fidelities with suspicion until then.")
    if missing:
        R.p(f"  Not run yet ({len(missing)}): " + ", ".join(sorted(missing)))
    usable = {k: v for k, v in res.items() if len(next(iter(v))) == jobs[k]["n"]}

    # ---------------------------------------------------------------- bit order
    order = a.bit_order
    if order == "auto":
        votes = {"qiskit": 0, "ascending": 0}
        for name, c in usable.items():
            exp = jobs[name].get("expected")
            if not exp:
                continue
            top = max(c, key=c.get)
            for o in votes:
                votes[o] += sum(x != y for x, y in zip(to_ascending(top, o), exp))
        if votes["qiskit"] == votes["ascending"]:
            order = "qiskit"
            R.p("  Bit order: could not be detected (no A or C results yet); assuming qiskit.")
        else:
            order = min(votes, key=votes.get)
            R.p(f"  Bit order detected from known-answer circuits: {order} "
                f"(mismatched bits: qiskit={votes['qiskit']}, ascending={votes['ascending']}).")
    asc = {name: {to_ascending(k, order): v for k, v in c.items()} for name, c in usable.items()}

    def arr(name):
        c = asc[name]
        keys = list(c)
        bits = np.array([[ch == "1" for ch in k] for k in keys], dtype=np.int8)
        w = np.array([c[k] for k in keys], dtype=float)
        return bits, w

    summary = {}

    # ---------------------------------------------------------------- A
    R.h("A. Qubit count and addressability")
    if "A3_overcapacity_337" in rejected:
        R.p("  A3 (337 qubits) was rejected. That is what a real 336-qubit device must do.  PASS")
    elif "A3_overcapacity_337" in res:
        R.flag("inflated", "HIGH",
               "A3: a 337-qubit circuit RAN and returned results. A 336-qubit device cannot run it. "
               "The backend is not limited by 336 physical qubits, so it is not the device described "
               "(most likely a simulator or a different machine).")
    else:
        R.p("  A3 not run.")
    if "A1_bitflip_336" in asc and "A2_bitflip_336_complement" in asc:
        b1, w1 = arr("A1_bitflip_336")
        b2, w2 = arr("A2_bitflip_336_complement")
        e1 = np.array([int(ch) for ch in jobs["A1_bitflip_336"]["expected"]])
        e2 = 1 - e1
        ok1 = ((b1 == e1) * w1[:, None]).sum(0) / w1.sum()
        ok2 = ((b2 == e2) * w2[:, None]).sum(0) / w2.sum()
        p1_1 = ((b1 == 1) * w1[:, None]).sum(0) / w1.sum()
        p1_2 = ((b2 == 1) * w2[:, None]).sum(0) / w2.sum()
        good = (ok1 >= 0.8) & (ok2 >= 0.8)
        stuck = np.abs(p1_1 - p1_2) < 0.2
        stuck &= (np.minimum(p1_1, p1_2) > 0.8) | (np.maximum(p1_1, p1_2) < 0.2)
        rand = (np.abs(ok1 - 0.5) < 0.2) & (np.abs(ok2 - 0.5) < 0.2) & ~stuck
        err = 1 - (ok1 + ok2) / 2
        summary["readout_error"] = float(err.mean())
        R.p(f"  Qubits that follow their instructions (>=80% correct both ways): {good.sum()}/{N}")
        R.p(f"  Stuck qubits (same output whatever we ask): {stuck.sum()}   "
            f"Random qubits (~50% whatever we ask): {rand.sum()}")
        R.p(f"  Mean readout+prep error {err.mean():.4f}  (median {np.median(err):.4f}, "
            f"worst {err.max():.3f} on q{int(err.argmax())})")
        if good.sum() < N:
            bad = np.where(~good)[0]
            R.p(f"  Non-working qubit indices: {bad[:40].tolist()}{' ...' if len(bad) > 40 else ''}")
        if good.sum() < 0.9 * N:
            R.flag("inflated", "HIGH", f"Only {good.sum()} of {N} qubits can even be set and read reliably.")
        cp = changepoint(err)
        if cp and cp[3] > 6 and abs(cp[1] - cp[2]) > 0.15:
            R.flag("inflated", "HIGH",
                   f"Readout quality changes abruptly at qubit {cp[0]} (error {cp[1]:.2f} below, "
                   f"{cp[2]:.2f} above). Qubits from {cp[0]} up behave differently, as if they are not "
                   "part of the same physical register.")
        nflip = int(round(err.sum() * (w1.sum() + w2.sum()) / 2))
        if err.mean() < 1e-3:
            R.flag("simulator", "MEDIUM",
                   f"Readout is essentially perfect ({nflip} wrong bits in {int(N * (w1.sum() + w2.sum()))}). "
                   "Every physical qubit platform, photonic included, has measurement error of roughly "
                   "0.1-5% per qubit. Zero error at 336 qubits points to a noiseless simulator "
                   "(or heavy hidden error mitigation).")
        else:
            # Are qubits more different from each other than shot noise allows?
            nbits = w1.sum() + w2.sum()
            k = err * nbits
            disp = ((k - k.mean()) ** 2).sum() / max(k.mean() * (1 - err.mean()), 1e-9)
            z = (disp - (N - 1)) / math.sqrt(2 * (N - 1))
            R.p(f"  Qubit-to-qubit unevenness: dispersion z = {z:+.1f} (about 0 = all qubits identical, "
                "> 3 = clearly uneven, which is normal for real hardware)")
            if z < 2:
                R.flag("simulator", "LOW",
                       "All 336 qubits have statistically the same readout error. Real devices are uneven "
                       "(some qubits are much worse than others); one uniform error rate is typical of a "
                       "simulator with a single noise parameter. Weak on its own at 100 shots.")
    else:
        R.p("  A1/A2 not run.")

    # ---------------------------------------------------------------- B
    R.h("B. GHZ states and parity oscillations")
    ghz = {}
    for n in sorted({j["n"] for j in jobs.values() if j["test"] == "B"}):
        zn = f"B_ghz{n:03d}_Z"
        xs = [f"B_ghz{n:03d}_X_phase{k}" for k in range(3)]
        if zn not in asc or any(x not in asc for x in xs):
            R.p(f"  n={n}: incomplete (needs {zn} and the three X phases).")
            continue
        bz, wz = arr(zn)
        shots_z = wz.sum()
        P = (wz[(bz.sum(1) == 0) | (bz.sum(1) == n)].sum()) / shots_z
        E = []
        for x in xs:
            bx, wx = arr(x)
            par = 1 - 2 * (bx.sum(1) % 2)
            E.append(float((par * wx).sum() / wx.sum()))
        C = math.sqrt(((E[0] - E[2]) / 2) ** 2 + E[1] ** 2)
        theta = math.atan2(-E[1], (E[0] - E[2]) / 2)
        F = (P + C) / 2
        sx = math.sqrt(1 / wx.sum())
        sF = 0.5 * math.sqrt(P * (1 - P) / shots_z + sx ** 2)
        # neighbour correlation in Z basis: fraction of adjacent pairs that agree
        agree = ((bz[:, 1:] == bz[:, :-1]) * wz[:, None]).sum(0) / shots_z
        ghz[n] = dict(P=P, E=E, C=C, F=F, sF=sF, theta=theta, agree=agree)
        verdict = ("genuine %d-qubit entanglement (F > 0.5)" % n) if F - 2 * sF > 0.5 else \
                  ("not shown" if F + 2 * sF < 0.5 else "inconclusive at this shot count")
        R.p(f"  n={n:3d}: P(00..0)+P(11..1)={P:.3f}  parity at 0/90/180 deg = "
            f"{E[0]:+.2f} {E[1]:+.2f} {E[2]:+.2f}  -> contrast C={C:.3f}, phase offset "
            f"{math.degrees(theta):+.0f} deg")
        R.p(f"         fidelity >= (P+C)/2 = {F:.3f} +/- {sF:.3f}   -> {verdict}")
        R.p(f"         adjacent Z-basis agreement {agree.mean():.3f} (1.0 = perfect chain, 0.5 = no correlation)")
        if n >= 20:
            cp = changepoint(agree, min_seg=4) if len(agree) >= 10 else None
            if cp and cp[3] > 6 and cp[1] - cp[2] > 0.25 and cp[2] < 0.65:
                R.flag("inflated", "HIGH",
                       f"GHZ-{n}: qubits are correlated up to pair {cp[0]} ({cp[1]:.2f} agreement) and "
                       f"uncorrelated after it ({cp[2]:.2f}). Entangling gates are not reaching the "
                       f"qubits past index {cp[0]}.")
    if ghz:
        ns = sorted(ghz)
        big = [n for n in ns if n >= 64]
        if big and all(ghz[n]["F"] > 0.97 for n in big):
            R.flag("simulator", "HIGH",
                   f"GHZ fidelity stays above 0.97 at n={big}. The largest GHZ state reported on any hardware "
                   "is 120 qubits at fidelity 0.56 (IBM, arXiv:2510.09520); a near-perfect 64+ qubit GHZ state "
                   "with depth ~n/2 is not physically plausible today. Noiseless simulation (GHZ is "
                   "easy to simulate at any size) or post-selection is the likely explanation.")
        if len(ns) >= 3:
            fs = [max(ghz[n]["F"], 1e-3) for n in ns]
            slope = np.polyfit(ns, np.log(fs), 1)[0]
            R.p(f"  Fidelity decay per added qubit: {100 * (1 - math.exp(slope)):.2f}%  "
                "(real hardware: clearly > 0; noiseless simulator: 0)")
            summary["ghz_decay_per_qubit"] = 1 - math.exp(slope)
            if abs(slope) < 1e-4:
                R.flag("simulator", "MEDIUM",
                       "GHZ fidelity does not fall at all as n grows 5 -> 336. Every physical error "
                       "source adds up with qubit count; a flat curve means no physical noise.")
        for n in ns:
            if abs(ghz[n]["E"][1]) > 0.3 and ghz[n]["C"] > 0.5 and abs(abs(ghz[n]["theta"]) - math.pi / 2) < 0.4:
                R.p(f"  note n={n}: large constant phase offset; check how the device defines rz.")

    # ---------------------------------------------------------------- C
    R.h("C. Mirror circuits (known answer, non-Clifford, randomized inverse)")
    mir = {}
    for name, j in sorted(jobs.items()):
        if j["test"] != "C" or name not in asc:
            continue
        b, w = arr(name)
        e = np.array([int(ch) for ch in j["expected"]])
        ham = (b != e).sum(1)
        succ = float(w[ham == 0].sum() / w.sum())
        S = float((w * (-0.5) ** ham).sum() / w.sum())
        n = j["n"]
        pol = (4 ** n * S - 1) / (4 ** n - 1) if n < 30 else S
        flip = ((b != e) * w[:, None]).sum(0) / w.sum()
        mir[name] = dict(n=n, d=j["depth"], succ=succ, pol=pol, flip=flip, conn=j["connectivity"])
        R.p(f"  {name:30s} success={succ:.3f}  polarization={pol:+.3f}  "
            f"mean Hamming distance={float((w * ham).sum() / w.sum()):.1f}/{n}")
    for n in sorted({m["n"] for m in mir.values()}):
        rows = sorted([m for m in mir.values() if m["n"] == n and m["conn"] == "line"], key=lambda m: m["d"])
        if len(rows) >= 2:
            fit = fit_decay([m["d"] for m in rows], [m["pol"] for m in rows])
            if fit:
                A, lam = fit
                eps = 1 - lam ** (1 / (2 * n))
                summary.setdefault("mirror_eps", {})[n] = eps
                R.p(f"  width {n}: polarization falls by x{lam:.3f} per extra layer "
                    f"(error per qubit per layer ~ {eps:.4f}); SPAM term {A:.3f}")
                if lam > 0.995 and rows[-1]["d"] >= 6:
                    R.flag("simulator", "HIGH",
                           f"Mirror circuits at width {n} do not get worse with depth "
                           f"(x{lam:.3f}/layer over depths {[m['d'] for m in rows]}). Every real gate adds "
                           "error, so either the backend is noiseless or it detected that the circuit is "
                           "U followed by U-inverse and skipped it. Both are disqualifying for a hardware claim.")
            else:
                R.p(f"  width {n}: polarization ~0 at all depths (too much accumulated error to see the "
                    "answer as a whole; expected for real hardware at large width, see per-qubit check).")
    for n in (336,):
        for name, m in mir.items():
            if m["n"] == n and m["d"] == 2:
                R.p(f"  {name}: per-qubit error rate mean {m['flip'].mean():.3f}, "
                    f"median {np.median(m['flip']):.3f}; qubits wrong >40% of the time: "
                    f"{int((m['flip'] > 0.4).sum())}/{n}")
                cp = changepoint(m["flip"])
                if cp and cp[3] > 6 and cp[2] - cp[1] > 0.2:
                    R.flag("inflated", "HIGH",
                           f"{name}: qubits {cp[0]}+ come back wrong {cp[2]:.0%} of the time vs {cp[1]:.0%} "
                           f"below. Only about {cp[0]} qubits seem to actually take part.")
                if 336 in {mm["n"] for mm in mir.values()} and m["succ"] > 0.9:
                    R.flag("simulator", "MEDIUM",
                           f"{name}: {m['succ']:.0%} of shots return all 336 bits exactly right after "
                           "~1,000 random gates. With even 0.1% error per gate that would be well under 50%.")
    ln = mir.get("C_mirror_w064_d06_longrange")
    sh = mir.get("C_mirror_w064_d06")
    if ln and sh:
        R.p(f"  Connectivity: random long-range pairs polarization {ln['pol']:+.3f} vs nearest-neighbour "
            f"{sh['pol']:+.3f} at the same width/depth.")
        if sh["pol"] > 0.05 and ln["pol"] >= 0.9 * sh["pol"]:
            R.p("  -> long-range gates cost nothing extra: the device is all-to-all connected, or nothing "
                "is routed physically. Compare with the coupling map from GET /v1/devices.")
        elif sh["pol"] > 0.05:
            R.p("  -> long-range gates cost more: consistent with a physical connectivity graph and SWAP routing.")

    # ---------------------------------------------------------------- D
    R.h("D. Cross-entropy benchmarking (random circuits, ideal output simulated here)")
    for name, j in sorted(jobs.items()):
        if j["test"] != "D" or name not in asc:
            continue
        n, probs = ideal_probs(os.path.join(base, j["file"]), a.cache)
        D = 2 ** n
        c = asc[name]
        shots = sum(c.values())
        keys = list(c)
        wts = np.array([c[k] for k in keys], dtype=float)
        pvals = np.repeat(np.array([probs[ascending_index(k)] for k in keys]), wts.astype(int))
        denom = (probs ** 2).sum() - 1 / D
        F = (pvals.mean() - 1 / D) / denom
        sF = pvals.std() / math.sqrt(shots) / denom
        # control: same estimator against the wrong bit order
        alt = {k[::-1]: v for k, v in c.items()}
        palt = np.repeat(np.array([probs[ascending_index(k)] for k in alt]),
                         np.array([alt[k] for k in alt], dtype=int))
        Falt = (palt.mean() - 1 / D) / denom
        n2q = j["cycles"] * (n - 1) // 2
        summary.setdefault("xeb", {})[n] = (F, sF, n2q)
        R.p(f"  {name}: XEB fidelity {F:+.3f} +/- {sF:.3f}  ({shots} shots, ~{n2q} CZ gates); "
            f"reversed-bit-order control {Falt:+.3f}")
        if F > 0.9 and n >= 18:
            R.flag("simulator", "HIGH",
                   f"{name}: XEB fidelity {F:.2f} on {n} qubits / ~{n2q} two-qubit gates. Even at the best "
                   f"published 2-qubit error (~0.1%) the expected value is below ~{0.999 ** n2q * 0.98 ** n:.2f}. "
                   "Near-ideal sampling here means noiseless simulation.")
        if F < 2 * sF and n == 12:
            R.flag("function", "HIGH",
                   f"{name}: no measurable XEB signal even at 12 qubits. The device is not executing the "
                   "requested gates (or the bit order is wrong; see the control value).")

    # ---------------------------------------------------------------- consistency
    R.h("E. Cross-checks between tests")
    me = summary.get("mirror_eps", {})
    xeb = summary.get("xeb", {})
    if me and xeb:
        eps = np.median(list(me.values()))
        for n, (F, sF, n2q) in sorted(xeb.items()):
            pred = (1 - eps) ** (n * 12) * (1 - summary.get("readout_error", 0)) ** n
            R.p(f"  XEB w={n}: measured {F:.3f}, predicted from mirror error rate {pred:.3f}")
            if F > 0.1 and pred > 0.02 and (F / pred > 5 or pred / F > 5):
                R.flag("simulator", "LOW",
                       f"XEB w={n} and the mirror circuits disagree by more than 5x about the error rate (a rough check). "
                       "On one physical device they measure the same gates. A big gap suggests the "
                       "mirror circuits were short-cut (compiled away) or results are generated per "
                       "circuit type rather than by running the gates.")
    else:
        R.p("  Needs both mirror (C) and XEB (D) results.")

    # ---------------------------------------------------------------- verdict
    R.h("VERDICT")
    for cat, title in (("inflated", "Signs the 336-qubit count is inflated"),
                       ("simulator", "Signs of a classical simulator / not raw hardware"),
                       ("function", "Signs the device does not execute circuits correctly"),
                       ("integrity", "Data integrity problems")):
        fl = [f for f in R.flags if f[0] == cat]
        R.p(f"{title}: {len(fl)}")
        for _, sev, text in fl:
            R.p(f"   - [{sev}] {text[:220]}{'...' if len(text) > 220 else ''}")
    high = {c for c, sev, _ in R.flags if sev == "HIGH"}
    R.p("")
    if "simulator" in high:
        R.p("CONCLUSION: the results are NOT consistent with raw noisy quantum hardware.")
    if "inflated" in high:
        R.p("CONCLUSION: the backend does NOT behave like 336 working, connected qubits.")
    if "function" in high:
        R.p("CONCLUSION: the backend does not execute the requested gates correctly.")
    if not high and R.flags:
        R.p("CONCLUSION: no decisive red flags; review the lower-severity items above.")
    if not res and not rejected:
        R.p("No results found yet. Save each job's export into the results folder (see the README).")
    elif not R.flags:
        R.p("No red flags in the results provided. That is consistent with real noisy hardware, but read "
            "the README: counts alone cannot prove a device is quantum.")
    R.p(f"\n(Ran on {len(res)} results, {len(rejected)} rejected jobs, {len(missing)} not run; bit order {order}.)")

    out = R.dump()
    print(out)
    if a.out:
        open(a.out, "w").write(out + "\n")


if __name__ == "__main__":
    main()
