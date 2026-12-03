# Crystal-ligand minimization diagnostics

Question: are the pose differences seen for the public analogues US7, U4C,
JOV, WKY and W3S caused by search/convergence, the docking box, or the
Vinardo scoring function?

Five public ligands were transformed into the `29HN` frame and passed
through three calculations with the production receptor, box
(`center = 13.0785,17.0475,14.138`, `size = 22.607,21.249,28.640`) and
ligand preparation:

1. **score-only** — evaluate the crystal pose as deposited;
2. **minimize** — BFGS local minimization starting from the crystal pose;
3. **dock** — the production protocol (standard recipe, 20 conformations,
   20 independent seeds).

RMSDs are symmetry-corrected (RDKit `GetBestRMS`) against the transformed
crystal ligand.

## Results

| Ligand | Crystal score | Minimized score | Min. RMSD | Best docked score | Median docked score | Best-pose RMSD | Seeds <1 Å | Seeds <2 Å | Crystal inside box |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| US7 | −0.88 | −3.66 | 0.03 | −5.53 | −5.53 | 0.61 | 20/20 | 20/20 | 100% |
| U4C | −5.00 | −5.13 | 0.00 | −5.18 | −5.15 | 0.00 | 20/20 | 20/20 | 100% |
| JOV | +10.15 | −0.76 | 1.11 | −4.67 | −4.31 | 0.79 | 12/20 | 20/20 | 100% |
| WKY | −2.39 | −3.62 | 0.63 | −4.10 | −4.10 | 0.56 | 20/20 | 20/20 | 100% |
| W3S | −3.27 | −3.53 | 0.00 | −4.71 | −4.71 | 0.00 | 20/20 | 20/20 | 100% |

Per-seed energies and RMSDs are in `dock_seeds.csv`.

## Interpretation

### Box definition — not the problem

Every crystal ligand is **100% inside** the production box. The box covers
the complete crystallographic binding mode for all five ligands.

### Convergence — not the problem for the exact ligands

Docking the exact public ligand recovers the crystal pose in **20/20 seeds
within 2 Å** for every ligand, and in **20/20 within 1 Å** for US7, U4C,
WKY and W3S (JOV: 12/20 within 1 Å, 20/20 within 2 Å). The search is
therefore capable of finding these binding modes with the production
settings. The earlier analogue table compared *different* challenge
compounds to these crystal ligands; those differences are not evidence of
a search failure for the exact ligands.

### Scoring function — favours the crystal binding mode

Minimization starting from each crystal pose stays in the same basin:
0.00–1.11 Å RMSD. The docked poses are even closer to the crystal
(0.56–0.79 Å) and have lower Vinardo energies. The scoring function
therefore prefers the crystallographic binding mode for these ligands.

The raw crystal scores vary a lot, especially JOV (+10.15 kcal/mol), but
this is a geometry/protonation artefact of the deposited coordinates, not
a scoring-function preference for a different pose: a 1.1 Å relaxation
lowers JOV to −0.76, and docking reaches −4.67 at 0.79 Å from the crystal.
US7 shows the same effect in the opposite direction (raw −0.88, minimized
−3.66, docked −5.53 without leaving the pose).

### Conclusion

For the available public ligands, the protocol has **no box, convergence
or scoring-function defect**: the exact ligands dock back to their crystal
poses with good energies. The different poses found for the challenge
analogues are best explained by the chemical differences between the
analogues (substituent/protonation/steric effects), not by a general
failure of the docking setup.

The remaining uncertainty is per-compound: the blinded challenge compounds
are not the public ligands, and some substituent changes can switch the
preferred sub-pocket. `blind_challenge_098`, `_354` and `_362` remain the
weakest cases from the analogue comparison.

## WED

`WED` is not present in the 267-entry Zika NS2B–NS3 holo set; the RCSB
chemical component exists (a chlorophenyl cyclohexylacetic acid) but has
no deposited PDB entries. It was therefore excluded. If a specific PDB
entry was intended, it needs to be supplied.

## Files

- `crystal_ligands/` — the five public ligands in the `29HN` frame.
- `summary.csv` — the table above.
- `dock_seeds.csv` — per-seed energies and RMSDs (20 seeds per ligand).
- `*/` run directories — score-only, minimization and docking runs
  (gitignored).
