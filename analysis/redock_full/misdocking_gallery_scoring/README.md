# Scoring-failure mis-docking gallery — one session per size bin

Each ChimeraX session contains all scoring-failure cases in one heavy-atom
bin. The complexes are superposed onto 29HN and laid out in a grid (four
columns, row-major). Green = crystal ligand, magenta = big-box vinardock
pose, tan = pocket side chains.

Only the **in-frame `obrms`** (no alignment) is reported. The question is the
ligand pose, not its internal conformation, so aligned RMSD (`obrms -m`) is
deliberately not used.

Every case is a minimization-confirmed **scoring failure**: BFGS minimization
from the crystal pose ends above the docked pose. Correct big-box docks are
excluded.

| Session | Bin (heavy atoms) | Cases |
|---|---|---:|
| `group_12.cxs` | 12 | 7 |
| `group_13-18.cxs` | 13-18 | 10 |
| `group_19-25.cxs` | 19-25 | 10 |
| `group_ge25.cxs` | >=25 | 10 |

## Open

```bash
chimerax analysis/redock_full/misdocking_gallery_scoring/sessions/group_12.cxs
chimerax analysis/redock_full/misdocking_gallery_scoring/sessions/group_13-18.cxs
chimerax analysis/redock_full/misdocking_gallery_scoring/sessions/group_19-25.cxs
chimerax analysis/redock_full/misdocking_gallery_scoring/sessions/group_ge25.cxs
```

### 12 heavy atoms — 7 cases

| Case | PDB | Residue | Heavy | Tight box | Big box | Gap (kcal/mol) |
|---|---|---|---:|---:|---:|---:|
| lig_005 | 5RHH | UQJ | 12 | 3.66 | **9.30** | +1.83 |
| lig_051 | 7G9X | ZV5 | 12 | 2.90 | **8.67** | +0.41 |
| lig_053 | 7G9Z | ZVB | 12 | 2.31 | **6.85** | +0.42 |
| lig_109 | 7H2O | UWD | 12 | 4.59 | **4.64** | +2.04 |
| lig_062 | 7H1H | NZ1 | 12 | 4.58 | **4.58** | +0.76 |
| lig_091 | 7H28 | A1A | 12 | 4.54 | **3.74** | +0.37 |
| lig_024 | 5ZMS | DAR | 12 | 2.13 | **2.36** | +1.54 |

### 13-18 heavy atoms — 10 cases

| Case | PDB | Residue | Heavy | Tight box | Big box | Gap (kcal/mol) |
|---|---|---|---:|---:|---:|---:|
| lig_207 | 7IB5 | A1C | 14 | 5.40 | **12.13** | +1.58 |
| lig_102 | 7H2I | T1J | 18 | 6.33 | **8.73** | +2.00 |
| lig_230 | 7ZVV | 4CF | 13 | 5.82 | **8.51** | +2.45 |
| lig_011 | 5RHO | UQV | 14 | 4.44 | **8.19** | +0.50 |
| lig_058 | 7GA4 | ZVK | 15 | 6.57 | **7.31** | +1.59 |
| lig_061 | 7GA7 | ZW5 | 16 | 6.58 | **6.72** | +0.39 |
| lig_108 | 7H2N | A1A | 14 | 5.25 | **5.26** | +0.85 |
| lig_104 | 7H2K | A1A | 14 | 5.13 | **4.73** | +0.89 |
| lig_105 | 7H2K | A1A | 14 | 4.90 | **4.67** | +2.17 |
| lig_115 | 7HOK | O2J | 15 | 6.21 | **4.57** | +0.10 |

### 19-25 heavy atoms — 10 cases

| Case | PDB | Residue | Heavy | Tight box | Big box | Gap (kcal/mol) |
|---|---|---|---:|---:|---:|---:|
| lig_242 | 9RGG | A1J | 24 | 9.26 | **9.28** | +0.49 |
| lig_030 | 6JPW | C0F | 19 | 2.29 | **8.63** | +2.08 |
| lig_133 | 7HPG | A1B | 23 | 2.56 | **7.79** | +2.69 |
| lig_037 | 7DOC | HHC | 22 | 2.57 | **7.51** | +3.91 |
| lig_029 | 6JPW | C0F | 19 | 4.35 | **4.95** | +2.34 |
| lig_126 | 7HP9 | A1B | 24 | 3.43 | **3.33** | +0.13 |
| lig_139 | 7I1O | A1B | 24 | 3.33 | **3.30** | +0.94 |
| lig_172 | 7IA7 | A1B | 23 | 3.16 | **3.13** | +0.64 |
| lig_154 | 7I9P | A1B | 23 | 2.78 | **3.00** | +0.73 |
| lig_184 | 7IAJ | A1B | 22 | 2.70 | **2.66** | +0.91 |

### >=25 heavy atoms — 10 cases

| Case | PDB | Residue | Heavy | Tight box | Big box | Gap (kcal/mol) |
|---|---|---|---:|---:|---:|---:|
| lig_211 | 7M1V | YO1 | 42 | 8.43 | **10.95** | +1.18 |
| lig_125 | 7HP8 | A1B | 42 | 2.14 | **9.49** | +1.02 |
| lig_227 | 7ZLD | IY3 | 42 | 8.43 | **8.28** | +1.09 |
| lig_235 | 8RS7 | A1H | 39 | 3.53 | **6.03** | +0.99 |
| lig_127 | 7HPA | A1B | 27 | 5.78 | **4.99** | +0.28 |
| lig_123 | 7HP5 | A1B | 44 | 7.73 | **4.08** | +4.16 |
| lig_027 | 6ADX | ADP | 27 | 2.92 | **4.05** | +1.62 |
| lig_228 | 7ZMI | IXJ | 40 | 5.31 | **3.75** | +0.65 |
| lig_028 | 6ADY | ADP | 27 | 2.71 | **3.75** | +0.60 |
| lig_146 | 7I20 | A1B | 44 | 3.25 | **3.25** | +0.55 |

`obrms` is the symmetry-corrected, no-alignment pose RMSD. The gap is
minimized-crystal minus docked energy: positive means the scoring function
genuinely prefers the docked pose.

The 12-heavy bin contains all seven scoring failures at that exact size;
there are not ten.

## Files

- `sessions/group_*.cxs` — the four group sessions.
- `chimerax/group_*.cxc` — reproducible commands for each group session.
- `group_pdbs/<bin>/<case>.pdb` — 29HN-superposed, grid-translated complexes.
- `pdbs/<case>_complex.pdb` — per-ligand source complexes in their original frames.
- `cases.csv`, `group_cases.csv` — the tables above.
