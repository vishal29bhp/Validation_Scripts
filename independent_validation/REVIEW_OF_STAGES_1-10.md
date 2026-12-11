# Review: vishal29bhp/Validation_Scripts

This review covers commit `01fc705` of 8 Dec 2026, by SiddhuChelluru-founder. The README clones the repo from
`ojanvuquantumlabs/Validation_Scripts`, so this is **Ojanvu's own self-validation suite**, not an
independent one. I read every stage and the reference results. I didn't run anything against the API.

## Bottom line

1. **Ojanvu's own documents say the machine isn't a 336-qubit quantum computer in the usual sense.**
   `SCOPE.md` §1 says: "Multi-qubit Clifford and measurement-based stabilizer evolution runs in an
   `O(N^2)` classical control frame" and "It does **not** implement multi-qubit non-Gaussian
   entanglement." Their own CHSH result is |S| = 1.43, below the classical limit of 2, and their
   Quantum Volume is 1. In plain terms, by their own account, the multi-qubit results come from a
   classical stabilizer computation plus single-qubit optical readouts. That fits the near-perfect
   64-qubit and 128-qubit GHZ numbers. A stabilizer simulator produces those for free.
2. **Most of the scripts can't tell hardware apart from a simulator.** They mostly check that results are
   near-ideal, or that the metadata the server reports about itself looks right. A noiseless simulator
   passes them all.
3. **The scripts work as code.** The API calls, polling and retry handling look sound, the CHSH angles
   are right (ideal |S| = 2√2), and the GHZ and BV circuits are correct. The problems are in what the
   tests measure, not in bugs.

## Stage-by-stage

| Stage | What it claims | Problem |
|---|---|---|
| 1 Bridge/solver | Bell pair, QUBO N=32 and 336 | To pass, the server has to *report* `architecture` = `HYBRID_CQO_MBQC_ADAPTIVE`, `qec_enabled` = true and `solver` = `ON_BOARD_TEENSY_DMAMEM_336`. Those are labels the server reports about itself, not measurements. A Teensy is a microcontroller board, so the QUBO solver is classical, which `SCOPE.md` §3 also says. The Bell test only checks Z-basis 00/11, which classical correlated bits also pass. |
| 2 SPAM/Born/RNG | Readout fidelity, Born rule, NIST tests | These are single-qubit tests. 2,048 bits is far too few for NIST (the README admits it needs ≥1,000,000), and a software PRNG passes them anyway. Born-rule R² = 0.96 is actually poor for a 1-qubit rotation. |
| 3 "QEC / GKP" | 3:1 chromatic fault rejection, GKP decoding, d=1/3/5 scaling | "GKP decoding" here means mapping a single qubit's measured P(0) onto a lattice coordinate (`gkp_modular_decode`). That isn't a GKP code. The repetition "code" is classical majority voting. "Faults rejected" means throwing away shots, which is post-selection. In the 336-qubit Hadamard reference run, **1008 of 1008** measurements were "rejected" and results still came back. |
| 4 QCVV | pyGSTi, RB, mirror 2–32Q, CHSH, QV | `SCOPE.md` §2 admits that RB/GST gate sequences are combined classically before one optical readout, so they don't measure gate errors. The mirror circuits are the literal gate-by-gate inverse, only 2 layers deep, with an all-zeros target, at 30 shots and with no pass rule. Any compiler can cancel them. CHSH = 1.43 and QV = 1 are reported as "negative controls", but they're the most informative results in the repo. |
| 5 Gate suites | QASMBench / QED-C / MQT | 40 shots each. The README says non-Clifford multi-qubit circuits "fail as expected", which is consistent with a stabilizer engine. |
| 6–7 Q-Score, QUBO/Ising | "Q-Score 336", beats SA | This is a classical solver (see Stage 1) compared against a classical heuristic. It says nothing about qubits. |
| 8 VQE | H2, LiH within 0.005 kcal/mol | These are 2×2 (1-qubit) Hamiltonians, and `<X>` is *computed* from `<Z>` under a pure-state assumption rather than measured. That's an analytic result with one physical measurement. |
| 9 Stability/energy | 30-job loop, ≤230 J/solve | The energy figure is server-reported time × 50 W. It's fine as a stability log and isn't evidence of quantum behaviour. |
| 10 Capacity | 336Q P/~P, H on 336Q, GHZ-64/128, BV-128, runtime scaling | **3–5 shots per test.** The GHZ test is Z-basis only, which a random bit copied to every qubit passes. GHZ, BV and P/~P are all Clifford, so a classical machine simulates them instantly. The pass thresholds (≥ 0.99) reward noiseless output. The "hardware interlock" check only requires the server's reported time to be *slow* (≥ 100 ms). The reference `mean_s1` = 1.04 and `mean_s2` = 1.24 are Stokes-like values above 1, which is unphysical if they're normalised Stokes parameters. |

## Where they overlap with my suite, and what's missing

| | Their repo | My suite |
|---|---|---|
| 336-qubit P / ~P addressability | Yes, 3 shots | Yes, 100 shots, per-qubit error, stuck/random detection |
| Reject a 337-qubit circuit | No | Yes (A3) |
| GHZ entanglement proof | Z-basis only (not a proof) | Z + 3 X-basis phases → fidelity bound, F > 0.5 = entanglement, at n = 5–336 |
| Mirror circuits | Literal inverse, 2 layers, 2–32Q | Random Pauli-frame inverse, non-Clifford, depth sweep 2/6/12, up to 336Q |
| Non-Clifford multi-qubit test | Only implicitly (Stage 5 "expected failures") | XEB at 12–24Q (checked here by exact simulation), and non-Clifford mirror circuits up to 336Q |
| Noise scaling with size/depth | No | Yes. A flat curve flags a simulator |
| Detecting post-selection | No (it reports "faults rejected" as a feature) | Flags any job that returns fewer shots than requested |
| CHSH | Yes, done correctly | No. Worth keeping theirs: S ≤ 2 rules out entanglement on 2 qubits |

**What both are missing:** a supervised blind run (circuits they haven't seen, submitted while you
watch), raw unfiltered shots, and an explanation of the timing (see below).

## Practical notes for running my suite

- The reference runs report about **90 ms per qubit per shot**, which is consistent with the wall-clock time.
  On that basis each 100-shot, 336-qubit job takes about **50 minutes**. The whole suite would take about **11 hours** of device
  time, and priority 1 alone about 9 hours. Physical time-multiplexed photonics runs at ns–µs per slot,
  so 90 ms per qubit is itself something to ask about.
- **Prediction from their own scope:** if `SCOPE.md` is accurate, my GHZ X-basis phases φ = π/2n,
  the non-Clifford mirror circuits and XEB should all **fail**. That would show the 336 "qubits" aren't jointly
  quantum. The Z-basis and P/~P tests should pass almost perfectly, which is what a stabilizer engine produces.
- Re-running their CHSH test yourself costs only 4 × 60 shots, and it's the cheapest independent check.
