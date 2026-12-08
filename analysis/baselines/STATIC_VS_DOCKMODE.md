# Static 20-seed vinardock vs `vinardock-26-10` dockmode

Comparison of the two vinardock baselines on the 400 challenge ligands.

- **static**: `vinardock` static build, standard PSO-MC, 20 conformations,
  20 seeds (42–61), hybrid pose selection.
- **dockmode**: `vinardock-26-10-4`, `--exhaustiveness dock`, 24-type
  parameter tables, 20 conformations, one seed (42).

Both use the same receptor, box and prepared ligands. Scores come from each
program's own `log.csv`; the scoring implementations are not guaranteed to
be numerically identical, so pose agreement and experimental-analogue
agreement are the more meaningful comparisons.

## Scores

| Metric | Result |
|---|---:|
| Pearson correlation (static vs dockmode) | 0.981 |
| Spearman correlation | 0.966 |
| Median energy change (dockmode − static) | +0.00 kcal/mol |
| Mean energy change | +0.08 kcal/mol |
| Dockmode more negative | 177/400 |
| Static more negative | 201/400 |
| \|ΔE\| > 0.5 kcal/mol | 18/400 |

The scores are nearly interchangeable. The largest dockmode improvements
are `blind_challenge_176` (−0.54), `_230` (−0.47), `_017` (−0.44) and
`_074` (−0.43); the largest regressions are `_278` (+1.40), `_210` (+1.34),
`_377` (+0.87) and `_113` (+0.84).

## Poses

Frame-consistent heavy-atom RMSD, symmetry-aware but without superposition:

| Metric | Result |
|---|---:|
| Median / mean / max RMSD | 0.10 / 2.08 / 16.82 Å |
| ≤0.5 Å | 241/400 |
| >1 Å | 137/400 |
| >2 Å | 106/400 |
| >3 Å | 94/400 |
| >5 Å | 74/400 |

For most ligands the two protocols find essentially the same pose. The
74 >5 Å cases are alternative binding modes / local minima; their scores
are usually within 0.5 kcal/mol of each other, so the energy function does
not strongly distinguish them. Contact-set Jaccard is 1.00 for 217/400
ligands, <0.5 for 57 and 0.0 for 5.

Largest pose differences:

| Ligand | Pose RMSD | ΔE (dock − static) | Contact Jaccard | PB static/dock |
|---|---:|---:|---:|---:|
| `blind_challenge_244` | 16.82 Å | +0.06 | 0.20 | pass/pass |
| `blind_challenge_333` | 15.26 Å | +0.07 | 0.00 | pass/pass |
| `blind_challenge_113` | 14.14 Å | +0.83 | 0.14 | pass/pass |
| `blind_challenge_294` | 13.10 Å | +0.65 | 0.40 | pass/pass |
| `blind_challenge_118` | 12.74 Å | +0.42 | 0.29 | pass/pass |
| `blind_challenge_110` | 12.58 Å | +0.68 | 0.18 | pass/pass |
| `blind_challenge_156` | 12.22 Å | +0.43 | 0.41 | pass/pass |
| `blind_challenge_134` | 12.16 Å | +0.05 | 0.30 | pass/pass |
| `blind_challenge_020` | 11.98 Å | +0.08 | 0.00 | pass/pass |
| `blind_challenge_126` | 11.98 Å | −0.26 | 0.33 | pass/pass |

## PoseBusters and validator

| Check | Static | Dockmode |
|---|---:|---:|
| Official validator | 400/400 | 400/400 |
| PoseBusters | 399/400 | 398/400 |
| Failing ligands | `_098` (protein contact) | `_098` (protein contact), `_129` (internal clash) |

The only per-ligand PoseBusters difference is `blind_challenge_129`: static
passes, dockmode has an internal steric clash. `_098` fails the protein
distance check in both.

## High-Tanimoto experimental analogues

Frame-consistent RMSD to the crystal analogue and protein-frame SuCOS:

| Public | Challenge | Tanimoto | Static RMSD | Dockmode RMSD | Static SuCOS | Dockmode SuCOS |
|---|---|---:|---:|---:|---:|---:|
| T6R | `blind_challenge_345` | 0.72 | 2.84 Å | 2.85 Å | 39.4 | 39.4 |
| US7 | `blind_challenge_330` | 0.69 | 4.45 Å | 4.47 Å | 7.9 | 7.7 |
| WKY | `blind_challenge_362` | 0.66 | 10.82 Å | 10.82 Å | 0.0 | 0.0 |
| VWJ | `blind_challenge_042` | 0.65 | 0.26 Å | 0.27 Å | 80.7 | 80.4 |
| 7HQ | `blind_challenge_345` | 0.61 | 1.94 Å | 1.96 Å | 41.8 | 41.5 |
| U4C | `blind_challenge_098` | 0.61 | 4.73 Å | 4.73 Å | 29.3 | 29.2 |
| UWD | `blind_challenge_354` | 0.57 | 11.37 Å | 10.30 Å | 0.0 | 0.1 |
| W3S | `blind_challenge_354` | 0.53 | 12.48 Å | 11.29 Å | 0.0 | 0.0 |
| JOV | `blind_challenge_099` | 0.52 | 6.52 Å | 5.67 Å | 44.0 | 37.6 |

For the strong matches (VWJ/042, the two 345 analogues, U4C/098) the two
protocols are effectively identical. Dockmode is slightly better in RMSD
for the two 354 analogues and JOV/099, but SuCOS for JOV/099 is worse
(37.6 vs 44.0), so the evidence is mixed and not a systematic improvement.

## Conclusion

- The two protocols are highly correlated in score (Spearman 0.966) and
  find the same pose for ~60% of ligands.
- For ~74 ligands they settle into different minima with comparable
  scores; without experimental references these are ambiguous.
- Dockmode is not better on the high-Tanimoto experimental analogues and
  introduces one extra PoseBusters failure (`_129`).
- The static 20-seed ensemble is the more robust submission: it samples
  multiple seeds and has the better PoseBusters pass rate. Dockmode is a
  useful single-seed baseline but not an upgrade.

## Files

- `analysis/baselines/static_vs_dockmode.csv` — per-ligand scores, pose
  RMSD, contact Jaccard, Tyr150/Asp129 contacts, PoseBusters status.
- `analysis/baselines/static_vs_dockmode_analogs.csv` — the nine analogue
  comparisons.
