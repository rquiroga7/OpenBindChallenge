# Scoring-failure mis-docking gallery

Every case is a **scoring failure**: BFGS minimization starting from the
crystal pose ends above the docked pose, and the large-box pose is still
>2 A from the crystal (`obrms` default, no alignment). Correct big-box
docks are excluded.

Up to ten examples are shown per heavy-atom bin. The 12-heavy bin
contains all seven scoring failures at that exact size.

Open with `chimerax sessions/<case>.cxs` or `chimerax chimerax/<case>.cxc`.
Green = crystal ligand, magenta = big-box vinardock pose, tan = pocket
side chains.

| Bin (heavy atoms) | Case | PDB | Residue | Heavy | Tight box | Big box | Big box `-m` | Gap (kcal/mol) |
|---|---|---|---|---:|---:|---:|---:|---:|
| 12 | lig_005 | 5RHH | UQJ | 12 | 3.66 | **9.30** | 0.39 | +1.83 |
| 12 | lig_051 | 7G9X | ZV5 | 12 | 2.90 | **8.67** | 0.0 | +0.41 |
| 12 | lig_053 | 7G9Z | ZVB | 12 | 2.31 | **6.85** | 0.33 | +0.42 |
| 12 | lig_109 | 7H2O | UWD | 12 | 4.59 | **4.64** | 0.38 | +2.04 |
| 12 | lig_062 | 7H1H | NZ1 | 12 | 4.58 | **4.58** | 0.09 | +0.76 |
| 12 | lig_091 | 7H28 | A1A | 12 | 4.54 | **3.74** | 0.36 | +0.37 |
| 12 | lig_024 | 5ZMS | DAR | 12 | 2.13 | **2.36** | 1.26 | +1.54 |
| 13-18 | lig_207 | 7IB5 | A1C | 14 | 5.40 | **12.13** | 0.6 | +1.58 |
| 13-18 | lig_102 | 7H2I | T1J | 18 | 6.33 | **8.73** | 1.5 | +2.00 |
| 13-18 | lig_230 | 7ZVV | 4CF | 13 | 5.82 | **8.51** | 1.02 | +2.45 |
| 13-18 | lig_011 | 5RHO | UQV | 14 | 4.44 | **8.19** | 0.75 | +0.50 |
| 13-18 | lig_058 | 7GA4 | ZVK | 15 | 6.57 | **7.31** | 0.18 | +1.59 |
| 13-18 | lig_061 | 7GA7 | ZW5 | 16 | 6.58 | **6.72** | 0.95 | +0.39 |
| 13-18 | lig_108 | 7H2N | A1A | 14 | 5.25 | **5.26** | 0.39 | +0.85 |
| 13-18 | lig_104 | 7H2K | A1A | 14 | 5.13 | **4.73** | 0.84 | +0.89 |
| 13-18 | lig_105 | 7H2K | A1A | 14 | 4.90 | **4.67** | 1.31 | +2.17 |
| 13-18 | lig_115 | 7HOK | O2J | 15 | 6.21 | **4.57** | 0.95 | +0.10 |
| 19-25 | lig_242 | 9RGG | A1J | 24 | 9.26 | **9.28** | 1.67 | +0.49 |
| 19-25 | lig_030 | 6JPW | C0F | 19 | 2.29 | **8.63** | 1.44 | +2.08 |
| 19-25 | lig_133 | 7HPG | A1B | 23 | 2.56 | **7.79** | 1.44 | +2.69 |
| 19-25 | lig_037 | 7DOC | HHC | 22 | 2.57 | **7.51** | 2.4 | +3.91 |
| 19-25 | lig_029 | 6JPW | C0F | 19 | 4.35 | **4.95** | 1.54 | +2.34 |
| 19-25 | lig_126 | 7HP9 | A1B | 24 | 3.43 | **3.33** | 1.91 | +0.13 |
| 19-25 | lig_139 | 7I1O | A1B | 24 | 3.33 | **3.30** | 0.0 | +0.94 |
| 19-25 | lig_172 | 7IA7 | A1B | 23 | 3.16 | **3.13** | 1.46 | +0.64 |
| 19-25 | lig_154 | 7I9P | A1B | 23 | 2.78 | **3.00** | 2.15 | +0.73 |
| 19-25 | lig_184 | 7IAJ | A1B | 22 | 2.70 | **2.66** | 1.5 | +0.91 |
| >=25 | lig_211 | 7M1V | YO1 | 42 | 8.43 | **10.95** | 2.69 | +1.18 |
| >=25 | lig_125 | 7HP8 | A1B | 42 | 2.14 | **9.49** | 1.86 | +1.02 |
| >=25 | lig_227 | 7ZLD | IY3 | 42 | 8.43 | **8.28** | 4.69 | +1.09 |
| >=25 | lig_235 | 8RS7 | A1H | 39 | 3.53 | **6.03** | 2.8 | +0.99 |
| >=25 | lig_127 | 7HPA | A1B | 27 | 5.78 | **4.99** | 1.51 | +0.28 |
| >=25 | lig_123 | 7HP5 | A1B | 44 | 7.73 | **4.08** | 1.83 | +4.16 |
| >=25 | lig_027 | 6ADX | ADP | 27 | 2.92 | **4.05** | 1.63 | +1.62 |
| >=25 | lig_228 | 7ZMI | IXJ | 40 | 5.31 | **3.75** | 3.02 | +0.65 |
| >=25 | lig_028 | 6ADY | ADP | 27 | 2.71 | **3.75** | 1.14 | +0.60 |
| >=25 | lig_146 | 7I20 | A1B | 44 | 3.25 | **3.25** | 1.82 | +0.55 |

`obrms` is the no-alignment pose metric; `obrms -m` is the aligned
value. The gap is minimized-crystal minus docked energy: positive means
the scoring function genuinely prefers the docked pose.

## Files

- `pdbs/<case>_complex.pdb` — receptor + crystal (chain C, `CRY`) + docked (chain D, `DCK`).
- `chimerax/<case>.cxc` — reproducible ChimeraX commands.
- `sessions/<case>.cxs` — saved ChimeraX sessions.
- `cases.csv` — the table above.
