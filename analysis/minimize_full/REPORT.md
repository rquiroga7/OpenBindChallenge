# Experimental-pose minimization: scoring vs sampling

## Question

For the 116 ligands that did not redock below 2 Å, is the failure caused by

1. the search not finding the crystal binding mode (sampling), or
2. the 2vinardo scoring function genuinely preferring a different minimum
   (scoring)?

## Method

For every miss we ran, on the same source receptor and with the same ligand
preparation:

1. **score-only** — evaluate the deposited crystal pose;
2. **minimize** — BFGS local minimization starting from the crystal pose,
   without global docking (`--docking_mode pso_mc --minimize`);
3. compare the minimized crystal energy with the docked global-minimum energy
   (`--exhaustiveness dock`, seed 42, ligand-bound autobox).

If the minimized crystal pose is **lower** than the docked pose, the search
missed a lower minimum (sampling failure). If it is **higher**, the scoring
function genuinely prefers the docked pose (scoring failure).

## Result

| Diagnosis | Count |
|---|---:|
| Scoring failure (docked basin lower) | **102 / 116 (88%)** |
| Sampling failure (crystal basin lower) | **9 / 116 (8%)** |
| Degenerate (within 0.1 kcal/mol) | 5 / 116 (4%) |

Energy (kcal/mol, median):

| Quantity | Median | Range |
|---|---:|---:|
| Crystal pose, score-only | −2.49 | −7.41 .. +11.00 |
| Crystal pose, BFGS-minimized | −3.46 | −8.32 .. +0.51 |
| Docked global minimum | −4.42 | −8.62 .. −0.01 |
| Minimized − docked | **+0.75** | −2.72 .. +4.16 |

The crystal pose remains within **2 Å of the deposited coordinates after
minimization for 100/116 ligands**, so it is usually a genuine local minimum;
the docked pose is simply a *lower* minimum under the scoring function.

## By ligand size

| Heavy atoms | n | Scoring | Sampling | Degenerate |
|---|---:|---:|---:|---:|
| ≤12 | 35 | 34 | 0 | 1 |
| 13–18 | 40 | 39 | 0 | 1 |
| 19–25 | 17 | 13 | 4 | 0 |
| >25 | 24 | 16 | 5 | 3 |

Sampling failures are concentrated in the larger ligands (≥19 heavy atoms);
small fragments are almost always scoring failures.

## By miss type

| Miss type | n | Scoring | Sampling | Degenerate |
|---|---:|---:|---:|---:|
| Translation | 103 | 93 | 5 | 5 |
| Conformation + placement | 13 | 9 | 4 | 0 |

## Largest sampling failures

These are the cases where more search, more altloc states or a different
sampling strategy could help:

| Ligand | PDB | Residue | Heavy | Minimized | Docked | Gap | Min. RMSD to crystal |
|---|---|---|---:|---:|---:|---:|---:|
| lig_130 | 7HPD | A1B | 24 | −6.95 | −4.23 | **−2.72** | 0.06 |
| lig_128 | 7HPB | A1B | 25 | −4.67 | −2.53 | **−2.14** | 0.04 |
| lig_175 | 7IAA | A1B | 30 | −7.50 | −6.01 | −1.49 | 0.06 |
| lig_181 | 7IAG | A1B | 27 | −7.32 | −6.92 | −0.40 | 0.72 |
| lig_243 | 9RM6 | A1J | 22 | −7.80 | −7.43 | −0.37 | 0.45 |
| lig_159 | 7I9U | A1B | 28 | −8.32 | −8.05 | −0.27 | 0.59 |
| lig_164 | 7I9Z | A1B | 26 | −5.94 | −5.68 | −0.26 | 0.11 |
| lig_162 | 7I9X | A1B | 22 | −7.37 | −7.23 | −0.14 | 0.15 |
| lig_226 | 7ZLC | IXU | 32 | −7.48 | −7.37 | −0.11 | 0.37 |

## Largest scoring failures

These cannot be fixed by more search; the docked basin is genuinely lower:

| Ligand | PDB | Residue | Heavy | Minimized | Docked | Gap | Min. RMSD to crystal |
|---|---|---|---:|---:|---:|---:|---:|
| lig_123 | 7HP5 | A1B | 44 | −0.47 | −4.63 | **+4.16** | 5.40 |
| lig_037 | 7DOC | HHC | 22 | −1.48 | −5.39 | **+3.91** | 3.37 |
| lig_215 | 8AQA | V8N | 11 | +0.19 | −2.65 | +2.84 | 9.28 |
| lig_223 | 7VXY | DAR | 11 | +0.51 | −2.24 | +2.75 | 7.83 |
| lig_133 | 7HPG | A1B | 23 | −3.77 | −6.46 | +2.69 | 0.35 |
| lig_210 | 7IB7 | A1C | 11 | −0.82 | −3.35 | +2.53 | 0.34 |

Several of the worst scoring failures (lig_215, lig_223, lig_216, lig_003)
move 7–10 Å during minimization, i.e. the deposited crystal pose is not even a
local minimum of the scoring function. Those are strained/protonation cases,
not meaningful pose comparisons.

## Interpretation

- **The dominant limitation is the scoring function, not sampling.** For 88%
  of misses, the docked pose is a genuinely lower 2vinardo minimum than the
  minimized crystal pose (median gap +0.75 kcal/mol).
- **More seeds, more conformations or more altloc states will not fix most
  misses.** Only 9/116 are sampling failures, and they are concentrated in
  ligands with ≥19 heavy atoms.
- **The 9 sampling failures are actionable**: more search effort or a
  template/analogue-guided box could recover them.
- **The 16 poses that move >2 Å on minimization** should be treated as
  strained or protonation-mismatched; their raw score-only values are not a
  fair reference.

## Files

- `analysis/minimize_full/minimized_poses.csv` — per-ligand scores, gaps,
  minimized-pose RMSDs and diagnosis.
- `scripts/minimize_experimental_poses.py` — score-only + BFGS minimization.
- `scripts/summarize_minimization.py` — the tables above.
