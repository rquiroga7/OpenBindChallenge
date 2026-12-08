# Scoring-failure mis-docking gallery

Every case is a **scoring failure**: BFGS minimization starting from the
crystal pose ends above the docked pose, and the large-box pose is still
>2 A from the crystal (`obrms` default, no alignment). Correct big-box
docks are excluded.

Open with `chimerax sessions/<case>.cxs` or `chimerax chimerax/<case>.cxc`.
Green = crystal ligand, magenta = big-box vinardock pose, tan = pocket
side chains.

| Bin (heavy atoms) | Case | PDB | Residue | Heavy | Tight box | Big box | Big box `-m` | Gap (kcal/mol) |
|---|---|---|---|---:|---:|---:|---:|---:|
| 12 | lig_005 | 5RHH | UQJ | 12 | 3.66 | **9.30** | 0.39 | +1.83 |
| 12 | lig_051 | 7G9X | ZV5 | 12 | 2.90 | **8.67** | 0.0 | +0.41 |
| 12 | lig_109 | 7H2O | UWD | 12 | 4.59 | **4.64** | 0.38 | +2.04 |
| 12 | lig_062 | 7H1H | NZ1 | 12 | 4.58 | **4.58** | 0.09 | +0.76 |
| 13-18 | lig_207 | 7IB5 | A1C | 14 | 5.40 | **12.13** | 0.6 | +1.58 |
| 13-18 | lig_102 | 7H2I | T1J | 18 | 6.33 | **8.73** | 1.5 | +2.00 |
| 13-18 | lig_230 | 7ZVV | 4CF | 13 | 5.82 | **8.51** | 1.02 | +2.45 |
| 13-18 | lig_061 | 7GA7 | ZW5 | 16 | 6.58 | **6.72** | 0.95 | +0.39 |
| 19-25 | lig_242 | 9RGG | A1J | 24 | 9.26 | **9.28** | 1.67 | +0.49 |
| 19-25 | lig_133 | 7HPG | A1B | 23 | 2.56 | **7.79** | 1.44 | +2.69 |
| 19-25 | lig_037 | 7DOC | HHC | 22 | 2.57 | **7.51** | 2.4 | +3.91 |
| 19-25 | lig_029 | 6JPW | C0F | 19 | 4.35 | **4.95** | 1.54 | +2.34 |
| >=25 | lig_211 | 7M1V | YO1 | 42 | 8.43 | **10.95** | 2.69 | +1.18 |
| >=25 | lig_227 | 7ZLD | IY3 | 42 | 8.43 | **8.28** | 4.69 | +1.09 |
| >=25 | lig_127 | 7HPA | A1B | 27 | 5.78 | **4.99** | 1.51 | +0.28 |
| >=25 | lig_123 | 7HP5 | A1B | 44 | 7.73 | **4.08** | 1.83 | +4.16 |

`obrms` is the no-alignment pose metric; `obrms -m` is the aligned
value. The gap is minimized-crystal minus docked energy: positive means
the scoring function genuinely prefers the docked pose.

## Files

- `pdbs/<case>_complex.pdb` — receptor + crystal (chain C, `CRY`) + docked (chain D, `DCK`).
- `chimerax/<case>.cxc` — reproducible ChimeraX commands.
- `sessions/<case>.cxs` — saved ChimeraX sessions.
- `cases.csv` — the table above.
