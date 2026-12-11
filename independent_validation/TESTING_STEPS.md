# Independent validation: step-by-step testing

This folder holds tests written **independently of Ojanvu's Stages 1–10**. Those stages mostly check
that results look ideal, or that the server's own metadata looks right, and a classical simulator
passes them. These tests are designed to **fail** on a classical engine, on a register smaller than
claimed, and on results that are computed rather than measured. A real quantum computer, even a noisy
one, passes them. See `REVIEW_OF_STAGES_1-10.md` for the review of the existing stages.

| Set | Folder | Jobs | Shots | Device time* | What it decides |
|---|---|---|---|---|---|
| **QCVV + VQE** | `qcvv_vqe/` | 22 (2 qubits each) | 2,200 | about 5 min | Real entanglement? Real arbitrary-angle gates? Real sampling (variance)? Physically valid VQE? |
| **Scale suite** | `./` | 32 (5–337 qubits) | 4,400 | about 11 h | Are there 336 working qubits? Does noise grow with size like physics says? |

\*Estimated from the ~90 ms per qubit per shot in Ojanvu's own reference runs.

The monthly quota is 5,000 shots, so you can't run both full sets in one month. Start with **QCVV + VQE
priority 1 (1,600 shots)**. It's quick and decisive.

---

## Step 0. Setup (once)

```bash
git clone https://github.com/vishal29bhp/Validation_Scripts.git
cd Validation_Scripts
python3 -m venv .venv && source .venv/bin/activate
pip install numpy                 # all these tests need
export OJANVU_API_KEY="oj_live_..."   # only if you submit through the API (Step 2B)
```

## Step 1. Check the tests offline (free, no shots)

Run these first. They show what each kind of fake device looks like, so you know what to look for.

```bash
# QCVV + VQE: four fake devices
for s in hardware exact clifford product; do
  python3 independent_validation/qcvv_vqe/make_fake_results.py $s /tmp/fake_$s
  python3 independent_validation/qcvv_vqe/analyze_qcvv_vqe.py --results /tmp/fake_$s | sed -n '/^VERDICT/,$p'
done

# Scale suite: four fake devices (the first run takes ~2 min to simulate the 24-qubit circuit)
for s in ideal hardware inflated postselect; do
  python3 independent_validation/selftest/make_fake_results.py $s /tmp/suite_$s
  python3 independent_validation/analyze_suite.py --results /tmp/suite_$s | sed -n '/^VERDICT/,$p'
done
```

What you should see: `hardware` shows no failures. `exact` fails the variance tests. `clifford` fails
the consistency and angle tests. `product` fails CHSH and entanglement. `ideal` and `postselect` are flagged as simulators,
and `inflated` is flagged at qubit 120. Saved copies are in `qcvv_vqe/example_reports/` and `selftest/example_reports/`.

## Step 2. Run the jobs on Ojanvu

Choose **one** of these two ways.

### 2A. Web compiler (no code)

1. If you can, pin one device (manual selection) and write down its name and ID. Use the same one for every job.
2. For each file in `qcvv_vqe/circuits/` (start with the priority-1 jobs listed in `qcvv_vqe/manifest.json`):
   paste it, set **Shots = 100**, run it, and export the result as JSON.
3. Save each export as `qcvv_vqe/results/<same name as the circuit>.json`.
4. Submit the three `V_t1_Z*` jobs **separately**. The variance test depends on them being independent runs.
5. If a job is refused, save the error text as `results/<name>.txt`.

### 2B. API (same jobs, automatic)

```bash
# See the plan first: jobs, shots and estimated time. Nothing is submitted.
python3 independent_validation/submit_jobs.py --set qcvv_vqe --priority 1
# Submit for real (uses quota). Results go to qcvv_vqe/results/. Safe to stop and re-run; finished jobs are skipped.
python3 independent_validation/submit_jobs.py --set qcvv_vqe --priority 1 --submit
```

It uses the same `OJANVU_API_KEY`, `OJANVU_API_BASE` and `OJANVU_DEVICE_ID` settings as the stage scripts.
Every job ID and its wall-clock time go into `results/submission_log.jsonl`.

## Step 3. Analyze

```bash
python3 independent_validation/qcvv_vqe/analyze_qcvv_vqe.py --out qcvv_report.txt
```

The report ends with a **VERDICT** that lists each failed check and what it means. You can analyze after any
subset of jobs, because missing ones are skipped.

## Step 4. Read the result

| Check | Passes on a real QC | What a failure means |
|---|---|---|
| CHSH \|S\| | > 2 (2.3–2.7 typical) | No two-qubit entanglement (Ojanvu's own run: 1.43) |
| Pauli vs 45° consistency | Agree within noise | Arbitrary angles aren't real rotations, which is how a Clifford/stabilizer engine behaves |
| Controlled phase 45/90/135° | P(00) ≈ 0.89 / 0.63 / 0.36 | Two-qubit phases aren't applied |
| VQE energy | ≥ −1.8573 Ha (exact ground), within noise of the ideal curve | Below the ground energy is physically impossible. Far from the curve means the angle is ignored |
| VQE entangled point | q[0] alone looks random (Bloch length ≈ 0) | Qubits treated as separate pure states (the "pure-state reconstruction" shortcut) |
| Repeated job variance | Counts differ by about √(Np(1−p)) | Identical or too-tight counts mean results are computed, not measured |
| χ² against ideal | At least the degrees of freedom | Far below means less randomness than sampling allows |

## Step 5. Scale suite (next quota month)

Same steps, with `--set suite` and `analyze_suite.py`. Read `SUITE_README.md` first. A 336-qubit,
100-shot job takes about 50 minutes at Ojanvu's reported speed. The 337-qubit job **should be
rejected**. If it isn't, that's a finding.

```bash
python3 independent_validation/submit_jobs.py --set suite --priority 1           # plan
python3 independent_validation/submit_jobs.py --set suite --priority 1 --submit  # run
python3 independent_validation/analyze_suite.py --results independent_validation/results --out suite_report.txt
```

## What to record for your report

- The device ID and name for every job, plus job IDs and run times (`submission_log.jsonl` does this for API runs).
- Whether any job returned fewer shots than requested ("faults rejected").
- Both analysis reports, unedited.
