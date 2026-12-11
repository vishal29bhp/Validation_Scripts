# Ojanvu 336-qubit validation suite

Ojanvu claims a 336-qubit programmable quantum computer (Planck 2). This suite checks
three things using only what the web compiler returns, which is shot counts:

1. **Does it really have 336 working qubits?** (tests A, plus per-qubit checks in B and C)
2. **Is it noisy physical hardware, or a classical simulator?** (tests B, C, D and the cross-checks)
3. **Does it actually run the gates you send?** (tests C and D)

There are 32 OpenQASM 2.0 circuits. Together they use **4,400 shots**, which leaves 600 of the
5,000-shot monthly quota for re-runs. Nothing here submits jobs. You paste each circuit into the
compiler yourself.

## Files

| File | What it is |
|---|---|
| `circuits/*.qasm` | The 32 circuits. Paste one per job. |
| `manifest.json` | Shots, priority and expected answer for every circuit. |
| `analyze_suite.py` | Reads your results and writes the report, ending with a verdict. Needs `numpy`. |
| `generate_suite.py` | Rebuilds the circuits exactly (fixed seed). You don't need to run it. |
| `selftest/` | A fake-data generator and four example reports: ideal simulator, real-looking hardware, inflated qubit count, post-selected. |

## How to run it

1. Check how much of the quota is left this month. The earlier 5,000-shot GHZ job may already have used it.
2. In the web compiler, pick **Manual device selection** if you can, and write down the device name and ID.
   Use the same device for every job.
3. For each circuit, paste the file, set **Shots** to the value in the table below (100, or 500 for D), and run it.
4. Export the result as JSON and save it as `results/<circuit name>.json`, for example
   `results/C_mirror_w336_d06.json`. A CSV with `bitstring,count` rows also works.
5. If a job is **rejected** (A3 should be), save the error message as `results/<name>.txt`.
6. Write down the run time and queue time of each job. The script can't see them, but they matter (see "Beyond counts").
7. Run:
   ```bash
   pip install numpy
   python analyze_suite.py --out report.txt
   ```
   The first run takes 1–2 minutes because it simulates the 24-qubit XEB circuit. After that it's cached.

You can run the analysis after any subset of jobs. It skips what's missing.

### Run order and shot budget

| Priority | Jobs | Shots | What you get |
|---|---|---|---|
| **1** | A1, A2, A3; GHZ n=20 and n=336 (4 jobs each); mirror w16 d6 and all three w336 depths; XEB w24 | **2,000** | Qubit count, a simulator check at every scale, and one verified random circuit |
| 2 | GHZ n=5 and n=64; the other mirror circuits; XEB w12 and w18 | 2,300 | Decay curves, so you can measure error rates instead of just spotting red flags |
| 3 | Mirror w64 d6 with long-range pairs | 100 | Connectivity comparison |

If the quota is tight, run priority 1 first. On real hardware, a clear failure there settles most questions.

## The tests, and what each result means

### A. Qubit count and addressability (300 shots)

- **A1 / A2** put a random 0/1 pattern on all 336 qubits (A2 uses the opposite pattern) and measure.
  This finds each qubit's readout error and catches qubits that are **stuck** (same output either way)
  or **random** (about 50% whatever you ask).
- **A3** asks for **337** qubits. A real 336-qubit device must reject it.

| Result | Meaning |
|---|---|
| Results have fewer than 336 bits | The register is not really 336 wide. **Inflated.** |
| Many stuck or random qubits, or a sharp quality change at some qubit index | Only the qubits below that index are real. **Inflated.** |
| A3 runs and returns counts | The backend isn't limited to 336 physical qubits, so it isn't the device described. **Simulator or a different machine.** |
| Readout error is exactly 0 on all 336 qubits | No physical platform measures perfectly. **Simulator**, or hidden error mitigation. |
| Every qubit has the same error rate, within shot noise | One uniform noise setting is typical of a simulator. Real chips are uneven. (Weak evidence on its own.) |
| A few percent error, uneven across qubits, A3 rejected | **What real hardware looks like.** |

### B. GHZ states with parity oscillations (1,600 shots)

GHZ states with n = 5, 20, 64 and 336. Each n has one Z-basis job and three X-basis jobs. Each X job
rotates every qubit by φ = 0, π/2n and π/n, so the parity should be cos(nφ) = +1, 0, −1. That
oscillation at frequency **n** is what only an n-qubit entangled state produces. The script reports:

- **P** = P(00…0) + P(11…1), the population;
- **C** = contrast of the oscillation (this is robust to a constant phase offset);
- **F ≥ (P + C)/2**, a fidelity lower bound. **F > 0.5 proves genuine n-qubit entanglement.**

| Result | Meaning |
|---|---|
| F falls steadily as n grows, and F > 0.5 holds up to some n | **Real hardware.** The largest n with F > 0.5 is a fair headline number for the device. |
| F ≈ 1 at n = 64 and 336 | The largest GHZ state reported on any hardware is 120 qubits at fidelity 0.56 ([IBM, Oct 2025](https://arxiv.org/abs/2510.09520)). Near-perfect at 336 is **not physically plausible**. This points to a simulator (GHZ is trivial to simulate at any size) or to shots being thrown away. |
| F doesn't drop at all from n=5 to n=336 | No physical noise. **Simulator.** |
| In the n=336 Z-basis job, neighbouring qubits agree up to some index and are 50/50 beyond it | Entangling gates don't reach those qubits. **Inflated.** |
| F ≈ 0 at n=336 but the chain is still locally correlated | **Normal for real hardware.** A 336-qubit GHZ state is beyond any current machine. |

The earlier n=5 run gave a mean parity of 0.978. That's plausible on its own, but read it together
with the "faults rejected" note (see Data integrity).

### C. Mirror circuits (1,000 shots)

Each circuit runs a random layered circuit U and then its inverse, so the ideal output is one known
bitstring. That's how we check a 336-qubit circuit without simulating it. The single-qubit gates are
Haar-random, so they're **non-Clifford** and a stabilizer simulator can't run them efficiently. The
inverse half is written with a **random Pauli frame**, so it doesn't look like U† gate for gate,
and a compiler can't just cancel the two halves by matching patterns. Widths 16, 64 and 336, at
depths 2, 6 and 12, plus one long-range version.

The script reports success probability, **polarization** (a success measure that gives partial
credit by Hamming distance, as in Proctor et al.'s mirror benchmarking), error per qubit per layer,
and per-qubit error at w=336.

| Result | Meaning |
|---|---|
| Polarization falls exponentially with depth, faster at larger width | **Real hardware.** |
| Polarization stays flat as depth goes 2 → 12 | Either there's no noise, or the backend noticed U·U† and skipped it. **Not a faithful hardware run.** |
| w=336 returns all 336 bits exactly right in most shots | After about 1,000 random gates, that would need far less than 0.1% error per gate. **Simulator.** |
| At w=336 d=2, qubits above some index are wrong ~50% of the time and the ones below are mostly right | **Inflated.** |
| Long-range pairs are as good as nearest-neighbour pairs | The machine is all-to-all connected (possible for photonic hardware), or nothing is routed physically. Compare with the coupling map from `GET /v1/devices`. |

### D. Cross-entropy benchmarking (1,500 shots)

Random circuits on 12, 18 and 24 qubits, 12 cycles each. The script simulates each one exactly and
measures how closely the samples follow the ideal distribution. That's the **XEB fidelity**:
1 means ideal, 0 means pure noise. It uses the normalized estimator, so it stays valid even though
a 1D circuit this shallow doesn't fully scramble. It also prints a reversed-bit-order control, which should be near 0.

| Result | Meaning |
|---|---|
| F around 0.2–0.7, falling with width | **Real hardware** with good gates. |
| F > 0.9 at 18–24 qubits | That needs two-qubit error well below the best published (~0.1%). **Simulator.** |
| F ≈ 0 even at 12 qubits, with the control also ≈ 0 | The device isn't applying the gates you asked for. |

### E. Cross-checks

On one device, mirror circuits and XEB measure the same gates. The script predicts XEB fidelity
from the mirror error rate and flags a gap larger than 5×. A big gap means one kind of circuit is
being handled differently, for example mirror circuits short-cut by the compiler.

### Data integrity (every job)

- **Fewer shots returned than requested.** The earlier X-basis report listed 4,000 of 5,000 measurements as
  "faults rejected". Throwing away 80% of shots and keeping the good ones can make any noisy (or
  fake) device look near-perfect. If this happens, the script flags it. Ask Ojanvu exactly what rule
  decides a "fault", and whether you can get the raw, unfiltered shots.
- **Wrong key width.** If the result keys don't have the circuit's full number of bits, the register was truncated.
- **Bit order** is detected automatically from the known-answer circuits. Override it with `--bit-order qiskit|ascending`.

## What I tested

`selftest/make_fake_results.py` produces four kinds of fake data. The reports are in `selftest/example_reports/`:

| Scenario | Verdict from the script |
|---|---|
| Noiseless simulator | Flagged on A3, readout, GHZ, mirror depth and XEB. "NOT consistent with raw noisy quantum hardware." |
| Plausible noisy hardware | No red flags. Error rates from mirror and XEB agree. |
| Only 120 real qubits | Five inflated-count flags, each locating the cutoff at qubit 120. |
| 80% of shots post-selected | Integrity flag plus the simulator flags, because the kept shots look ideal. |

I also checked the circuits themselves by exact simulation. Every mirror circuit up to 16 qubits
returns its expected bitstring with probability 1.0000. The GHZ parities come out at exactly +1, 0 and −1.

These fake devices are only models for testing the script. They don't predict what Ojanvu will return.

## Limits: what counts can and can't prove

- **Counts alone can't prove a machine is quantum.** Anything we can verify classically, a
  determined spoofer could also compute. GHZ, A and Clifford circuits are cheap to simulate at any
  size. XEB at 24 qubits runs on a laptop. The 336-qubit non-Clifford mirror circuits are the
  hardest to fake, but a spoofer who recognises the mirror structure could still shortcut them.
  What this suite does well is catch **lazy** fakes, and show whether the noise behaves like
  physics: it grows with size and depth, it's uneven across qubits, and it's consistent between tests.
- **There's no randomized benchmarking (RB) job.** Single-qubit RB doesn't survive compilation,
  because any compiler merges a sequence of single-qubit gates into one gate before it runs. The
  mirror depth sweep (C) is the RB-style measurement that a compiler can't collapse.
- **Connectivity and native gates aren't published.** The circuits use only `u3`, `cz`, `cx`, `h`,
  `rz` and `x` from `qelib1.inc`, with nearest-neighbour pairs on a line (except the long-range job),
  so they should compile on any layout.

### Beyond counts (ask Ojanvu for these)

- **Run times.** A statevector simulator's run time roughly doubles with each added qubit beyond
  about 30. Hardware time hardly changes with width. Compare the times of XEB w12 vs w24 and mirror
  w16 vs w336. Note, though, that a stabilizer or mirror-aware shortcut would also stay fast.
- **The `/v1/devices` calibration data and coupling map**, so you can compare them with the per-qubit errors from A.
- **Raw per-shot data without "fault rejection"**, and the exact rejection rule.
- **The site's own status pill said "Hardware Offline"** when the docs were read. Ask which device ran each job.
- The strongest evidence is a **supervised run**: circuits Ojanvu hasn't seen before, submitted
  while you watch, ideally with an independent auditor present.
