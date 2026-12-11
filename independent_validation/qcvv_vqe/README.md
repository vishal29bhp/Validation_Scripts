# QCVV + VQE stress jobs (2 qubits)

These are 22 small OpenQASM 2.0 jobs that you paste into the Ojanvu compiler. They target the gaps that Ojanvu's own
`SCOPE.md` admits to:

- multi-qubit gates run "in a classical control frame";
- the machine does not do real multi-qubit entanglement;
- VQE `<X>` is reconstructed from `<Z>` by assuming a pure state.

A real quantum computer, even a noisy one, passes these tests. A classical stabilizer engine, a
pure-state shortcut, or a service that prints probabilities instead of measuring them fails specific ones.

Every job uses **2 qubits and 100 shots**. That's about 20 s each at Ojanvu's reported ~90 ms per qubit per shot.

| Priority | Jobs | Shots |
|---|---|---|
| 1 | 16 | 1,600 |
| 2 | 6 | 600 |

## How to run

1. Paste each `circuits/<name>.qasm` into the compiler and run it with **100 shots**.
2. Save the JSON export as `results/<name>.json`, using the same name as the circuit.
3. Run `python analyze_qcvv_vqe.py --out report.txt`. It needs `numpy` and the parent folder's `analyze_suite.py`.

Run the jobs **as separate submissions**, especially the three copies of `V_t1_Z`. Don't batch or duplicate results.

## What each job tests, and how it fails

| Jobs | Test | A real quantum device | Fails if… |
|---|---|---|---|
| `K0_bitorder` | X on q[0] only | Shows the bit order | The output doesn't follow the gate |
| `Q1_chsh_*` (4) | CHSH Bell test with measurement angles of 0/90° and ±45° | \|S\| > 2. Ideal is 2.83, typical hardware is 2.3–2.7 | **\|S\| ≤ 2: no entanglement.** Ojanvu's own run got 1.43. |
| `Q2_pauli_*` (5) | The same Bell pair measured as XX, ZZ, XZ, ZX, YY (all Clifford) | Fidelity > 0.5 | **Consistency check:** a rotated measurement is always a fixed mix of the X and Z measurements, for any state, noisy or not. So the Pauli data predict the CHSH values. If XX and ZZ look perfect but the 45° jobs don't match the prediction, the device handles Clifford and arbitrary angles differently. That's the signature of a stabilizer engine. A noisy real device can't fail this, because noise affects both the same way. |
| `Q3_cphase_*` (3) | Two-qubit interference through a controlled phase of 45°, 90° and 135° | P(00) = 0.89, 0.63, 0.36 | P(00) far from the ideal value. Arbitrary-angle two-qubit phases aren't being applied. |
| `V_t1_Z/X` | H2 VQE (2-qubit, R = 0.735 Å) at the optimal ansatz angle, with the energy measured term by term | E ≈ −1.857 Ha plus noise | **E below −1.8573 Ha (the exact ground energy) by more than the error.** That breaks the variational principle, so no real state can produce it. |
| `V_t2_Z/X/Y` | The same ansatz at θ = π/2, which is maximally entangled | Each qubit **on its own** looks random (Bloch length ≈ 0), while the pair has fidelity > 0.5 | **q[0] looks like a pure single-qubit state (Bloch length near 1).** That's what "reconstructing `<X>` from `<Z>` assuming a pure state" gives, and real entanglement can't. |
| `V_t3_Z/X` | A third ansatz angle | Energy follows the ideal curve | Energy far from what the angle must give |
| `V_t1_Z`, `_rep2`, `_rep3` | **Variance test:** the same job three times | Counts differ run to run by shot noise, about ±√(Np(1−p)) | **Identical counts every time, or less spread than sampling allows.** The results are computed, not measured. Much *more* spread than shot noise means drift. |
| All jobs | **Shot-noise check:** χ² of counts against the ideal probabilities | χ² at least equal to the degrees of freedom (noise only makes it larger) | χ² far *below* the degrees of freedom. The counts sit closer to the exact probabilities than random sampling ever does. |

## Self-test

`make_fake_results.py` produces four fake devices. Their reports are in `example_reports/`:

| Fake device | Result |
|---|---|
| Noisy real hardware (5% depolarizing, 2% readout) | No failures. CHSH 2.68, VQE within noise |
| Prints exact probabilities | Fails both variance tests |
| Snaps angles to multiples of 90° (Clifford-only) | Fails the consistency check, the controlled phase and the VQE angle test |
| Independent qubits (no entanglement) | Fails CHSH (\|S\| = 0.04) and VQE entanglement |

These fake devices only test the script. They don't predict Ojanvu's results.

## Notes

- The Hamiltonian is the 2-qubit H2 Hamiltonian from the Qiskit VQE example (parity mapping, 0.735 Å). The
  script computes its exact ground energy itself (−1.857275 Ha), so the tests don't depend on the chemistry.
- At 100 shots the VQE energy has about ±0.04 Ha of shot noise, so this isn't a chemical-accuracy test.
  It checks whether the physics is right. If Ojanvu reports chemical accuracy from 100 shots, that's suspicious in itself.
- Ojanvu's `/v1/solve/hamiltonian` endpoint is their own 1-qubit VQE. These jobs deliberately go through
  the ordinary QASM compiler instead, so you measure every term yourself.
