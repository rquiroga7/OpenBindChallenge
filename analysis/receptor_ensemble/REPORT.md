# Receptor-ensemble cross-docking vs single-receptor docking

## Important correction

The first version of this analysis produced implausibly high RMSDs because of a
receptor-preparation bug:

- The receptor PDB writer sorted atoms alphabetically and used non-standard
  atom-name alignment. Open Babel therefore assigned different PDBT atom types
  and charges (e.g. `Ns` instead of `Nf`), and the resulting receptor grids
  were not equivalent to the production receptor.
- The writer also kept only altloc A, discarding the B/C/D pocket states.

After fixing the writer to preserve the 29HN atom-name/element fields and
building altloc-separated receptors, the same self-docking test gives:

| Receptor | `blind_challenge_042` RMSD to VWJ |
|---|---:|
| 29HN altloc A | 4.30 Å |
| **29HN altloc B** | **0.27 Å** |
| production receptor (both altlocs) | 0.27 Å |

The corrected results are in `public_crossdock_metrics_altloc.csv` and
`challenge_analog_metrics_altloc.csv`. The older files without `_altloc` are
pre-correction and should not be used.

## Ensemble construction

We clustered the 201 well-aligned Zika holo structures on the side-chain atoms
of the flexible pocket residues:

- B:TRP50, B:LYS54, B:ASP129, B:TYR150, B:VAL154, B:ASN158, B:SER160.

The main pocket states and medoids were:

| Cluster | Size | Medoid |
|---|---:|---|
| 1 | 39 | 7IAS |
| 2 | 2 | 6KK5 |
| 3 | 1 | 7H2R |
| 4 | 1 | 9QSP |
| 5 | 23 | 7ZYS |
| 6 | 133 | 7HOO |
| 7 | 1 | 7H26 |
| 8 | 1 | 5H6V |

We then built **one receptor per altloc letter** (A/B/C/D where present) for
29HN and each medoid, giving **22 receptor states**. All receptor PDBTs were
generated from PDBs with the standard 29HN atom-name/element fields.

## Inputs

- **Public ligands**: 155 active-site ligands from 142 PDB entries. The new
  binary asserts on boron atom types, so 79 boron-containing ligands
  (A1B/A1J/JQI) were excluded, leaving **76** dockable public ligands.
- **Challenge analogues**: the 7 unique compounds in the 9 high-Tanimoto pairs
  (`042`, `098`, `099`, `330`, `345`, `354`, `362`).
- Each ligand was docked on all 22 altloc receptors with
  `vinardock-26-10-4 --exhaustiveness dock`, seed 42.

## Public-ligand cross-docking (76 ligands)

Direct atom-name RMSD to the experimental crystal pose:

| Selection | Median RMSD | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| Single `29HN_A` | 5.49 Å | 13/76 | 10/76 |
| Single `29HN_B` | 6.65 Å | 10/76 | 8/76 |
| Best docking energy | 8.83 Å | 13/76 | 8/76 |
| Largest pose cluster | 4.62 Å | 16/76 | 12/76 |
| **Ensemble oracle** | **2.22 Å** | **37/76** | **29/76** |

The corrected ensemble is a real improvement: the oracle is much better than
any single receptor, and consensus selection improves to 16/76. Energy-only
selection remains poor.

## The 9 high-Tanimoto analogue pairs

Frame-consistent scaffold RMSD to the experimental analogue:

| Public | Challenge | Tan | Single A | Single B | Best energy | Oracle | SuCOS-selected |
|---|---|---|---:|---:|---:|---:|---:|
| T6R | `blind_challenge_345` | 0.72 | 2.85 | 2.85 | 4.08 | 2.63 (7H2R_A) | 3.68 (7ZYS_A) |
| US7 | `blind_challenge_330` | 0.69 | 4.47 | 4.47 | 8.30 | 4.47 (29HN_A) | 7.40 (6KK5_A) |
| WKY | `blind_challenge_362` | 0.66 | 10.81 | 11.24 | 13.44 | 4.24 (9QSP_B) | 4.73 (7H26_A) |
| VWJ | `blind_challenge_042` | 0.65 | 4.30 | **0.27** | 15.70 | **0.27 (29HN_B)** | **0.27 (29HN_B)** |
| 7HQ | `blind_challenge_345` | 0.61 | 1.95 | 1.96 | 3.19 | 1.90 (5H6V_A) | 2.29 (7H2R_A) |
| U4C | `blind_challenge_098` | 0.61 | 4.73 | 10.32 | 4.65 | 4.64 (7ZYS_A) | 4.77 (9QSP_B) |
| UWD | `blind_challenge_354` | 0.57 | 11.35 | 11.55 | 11.64 | **0.66 (7HOO_A)** | **0.66 (7HOO_A)** |
| W3S | `blind_challenge_354` | 0.53 | 12.46 | 12.67 | 12.75 | 2.81 (7HOO_A) | 3.13 (9QSP_B) |
| JOV | `blind_challenge_099` | 0.52 | 6.57 | 5.67 | 2.81 | 2.81 (7H2R_C) | 2.81 (7H2R_C) |

Success rates (<2 Å):

| Method | <2 Å |
|---|---:|
| Single `29HN_A` | 1/9 |
| Single `29HN_B` | 2/9 |
| Ensemble best energy | 0/9 |
| Ensemble oracle | 3/9 |
| SuCOS to closest public analogue | 2/9 |

Key corrected cases:

- **`042`** is fixed by altloc B: 0.27 Å and SuCOS 0.80. The old production
  receptor with both altlocs also gives 0.27 Å; clean altloc A gives 4.30 Å.
- **`354/UWD`** is recovered by 7HOO_A at **0.66 Å**, a dramatic improvement
  over the 11.35 Å single-receptor pose.
- **`354/W3S`** improves to 2.81 Å (oracle) / 3.13 Å (SuCOS selection).
- **`099/JOV`** improves to 2.81 Å with 7H2R.
- **`362/WKY`** improves from 10.8 Å to 4.24 Å with 9QSP_B.
- **`345`** improves to 1.90–2.63 Å; **`330`** and **`098`** remain around
  4.5–4.7 Å and are not rescued by the current receptor states.

## What this means

1. **The high RMSDs were mostly a receptor-preparation bug, not biology.**
   The atom-name/element formatting produced wrong PDBT atom types/charges;
   altloc A-only receptors also discarded the correct pocket state.
2. **Altloc/pocket states matter.** 29HN altloc B is the correct state for
   `042`; the difference from altloc A is 4.0 Å.
3. **The corrected ensemble is useful.** The oracle for public cross-docking
   is 37/76 <2 Å (vs 13/76 for single A), and the oracle for the 9 analogues
   is 3/9.
4. **Selection is still the bottleneck.** Best-energy is the worst rule;
   consensus improves the public set but not all analogues; SuCOS-to-analogue
   picks `042` and `354/UWD` but misses `7HQ/345` and `330`.
5. **Public analogue coverage is limited.** Only 10/400 challenge compounds
   have max Tanimoto ≥0.5 to the current 47 public components (24/400 ≥0.4;
   median 0.23), so template/SuCOS selection can only help a small fraction
   until the public ligand set is expanded.

## Next steps

1. **Use the corrected altloc ensemble for all 400 challenge compounds** and
   select with a combination of consensus support + SuCOS-to-analogue where
   available; fall back to the static 20-seed pose otherwise.
2. **Build a selection model from the 76 public cross-docking results.**
   Features: score, cluster support, SuCOS to the closest public analogue,
   contacts, receptor pocket state, PoseBusters, ligand size/rotors. Validate
   leave-one-out; target the oracle gap (13 → 37/76).
3. **Expand the public PDB ligand set** to all non-water/non-ion ligands from
   all 267 Zika entries, to raise analogue coverage above 10/400.
4. **Keep altloc A/B/C/D separate**; never merge them into one receptor with
   duplicate atoms.
5. **Boron handling**: use the old static binary or exclude boron ligands from
   the public benchmark; challenge compounds do not contain boron.

## Files

- `analysis/receptor_ensemble/altloc_receptors/altloc_ensemble.json` — the
  22 receptor states.
- `analysis/receptor_ensemble/public_crossdock_metrics_altloc.csv` — corrected
  public cross-docking metrics.
- `analysis/receptor_ensemble/challenge_analog_metrics_altloc.csv` — corrected
  9-pair metrics.
- `analysis/receptor_ensemble/public_ligand_map_supported.csv` — 76 dockable
  public ligands.
- `scripts/build_receptor_ensemble.py`, `build_altloc_receptors.py`,
  `run_crossdock_altloc.py`, `evaluate_altloc_ensemble.py` — reproducible
  pipeline.
