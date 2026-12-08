# Big-box mis-docking gallery

This folder shows the 245-ligand public redock misses under a **large search
box** (autobox 8 Å around the crystallographic ligand) on the ligand's own
source receptor, in the original crystal frame.

Each case contains:

- the reference receptor (grey sticks),
- the crystallographic ligand (green),
- the big-box vinardock pose (magenta),
- the pocket side chains within 5 Å of the crystal ligand (tan).

Open a saved session:

```bash
chimerax sessions/<case>.cxs
```

or run the command file:

```bash
chimerax chimerax/<case>.cxc
```

The on-screen labels give the big-box `obrms` (no alignment), `obrms -m`
(aligned), the tight-box result from the 245-ligand redock, and the
minimization diagnosis.

## Cases

`obrms` is symmetry-corrected; the default has **no alignment** and is the
pose metric. `obrms -m` aligns the ligand and is shown only for comparison.

| Case | PDB | Residue | Heavy | Tight box | Big box | Big box `-m` | Diagnosis | Gap |
|---|---|---|---:|---:|---:|---:|---|---:|
| lig_242 | 9RGG | A1J | 24 | 9.26 | **9.28** | 1.67 | scoring | +0.49 |
| lig_061 | 7GA7 | ZW5 | 16 | 6.58 | **6.72** | 0.95 | scoring | +0.39 |
| lig_108 | 7H2N | A1A | 14 | 5.25 | **5.26** | 0.39 | scoring | +0.85 |
| lig_025 | 5ZMS | 2UE | 14 | 3.50 | **5.35** | 1.27 | scoring | +0.72 |
| lig_211 | 7M1V | YO1 | 42 | 8.43 | **10.95** | 2.69 | scoring | +1.18 |
| lig_227 | 7ZLD | IY3 | 42 | 8.43 | **8.28** | 4.69 | scoring | +1.09 |
| lig_130 | 7HPD | A1B | 24 | 9.71 | **0.63** | 0.54 | sampling | −2.72 |
| lig_164 | 7I9Z | A1B | 26 | 7.68 | **1.76** | 1.68 | sampling | −0.26 |
| lig_128 | 7HPB | A1B | 25 | 8.96 | **1.59** | 1.45 | sampling | −2.14 |
| lig_106 | 7H2L | TT3 | 14 | 6.01 | **0.92** | 0.61 | scoring | +0.72 |
| lig_226 | 7ZLC | IXU | 32 | 7.90 | **2.25** | 2.00 | sampling | −0.11 |

## Reading the gallery

**Still mis-docked with the big box (scoring failures).** `lig_242`, `lig_061`,
`lig_108`, `lig_025`, `lig_211`, `lig_227`. The pose remains 5–11 Å from the
crystal in the receptor frame while `obrms -m` is often <2 Å: the ligand keeps
its internal conformation but sits in a different, lower-energy position.
BFGS minimization starting from the crystal pose ends 0.4–1.2 kcal/mol higher
than the docked pose, so more search will not recover the crystal binding mode.

**Recovered by the big box (sampling failures).** `lig_130`, `lig_164`,
`lig_128`, `lig_226`. The minimized crystal pose is 0.1–2.7 kcal/mol **lower**
than the tight-box docked pose, and the bigger box finds a pose within 2 Å.
These are the cases where more search space or a different initial box helps.

`lig_106` is the mixed case: the minimization comparison against the tight-box
pose calls it a scoring difference, but the independent big-box search finds a
crystal-like pose at 0.92 Å. It is shown as a reminder that the diagnosis is
relative to the docked pose being compared.

## Files

- `pdbs/<case>_complex.pdb` — receptor + crystal (chain C, `CRY`) + docked
  (chain D, `DCK`).
- `pdbs/<case>_complex_{receptor,crystal,docked}.pdb` — separate components.
- `chimerax/<case>.cxc` — reproducible ChimeraX commands.
- `sessions/<case>.cxs` — saved ChimeraX sessions.
- `cases.csv` — the table above with the raw values.
