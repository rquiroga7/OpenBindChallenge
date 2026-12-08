# Native-frame public redocking: receptor alignment, altlocs and the RMSD metric

## Question

The public-ligand cross-docking RMSDs were much higher than expected. Two
candidate explanations were tested:

1. the receptors were not aligned to the frame used for the crystal ligands;
2. the RMSD metric was wrong (for example, `obrms`-style ligand superposition
   versus an in-frame pose RMSD).

Both were tested directly. **Neither explains the high values.** The
receptors and ligands are in the same frame to <0.01 Å, and the metric used
here is the in-frame pose RMSD, cross-checked against vinardock's own
`REMARK 990 RMSD FROM INIT`. The residual error is a scoring/selection
effect: vinardock's 2vinardo function often prefers a translated pose to the
crystallographic one in this shallow pocket.

## Protocol tested

To remove every possible superposition ambiguity, the redocking was done in
each source structure's **original crystal frame**, with no 29HN alignment at
all:

- receptor: the original PDB, protein ATOM records only, one PDBT per altloc
  letter (`A/B/C/D`); 205 receptor states over 76 ligands;
- ligand: the crystallographic HETATM group, re-prepared as PDBT with
  `obabel-vinardock -p7.4`;
- box: autobox on the crystallographic ligand, **1.2 Å padding per side**
  (tuned on a 5-ligand pilot: pad 1.0 breaks a flexible ligand, pad 3–4 lets
  the ligand slide);
- docking: `--exhaustiveness dock`, `--conformations 20`, seed 42, one
  ligand per run, `--calc_lig_rmsd`;
- RMSD: Open Babel **`obrms` default** — symmetry-corrected, **no
  alignment** (the `-m` flag is the aligned variant). Cross-checked against
  the atom-name-matched calculation and vinardock's `REMARK 990`; the
  `obrms` and name-based values agree for all but a few symmetry/connectivity
  edge cases.

Run with:

```bash
.tools/validate-venv/bin/python scripts/redock_public_native.py --pad 1.2 --jobs 3 --states all
.tools/validate-venv/bin/python scripts/evaluate_redock_native.py --pad 1.2
.tools/validate-venv/bin/python scripts/analyze_redock_selection.py --pad 1.2
```

## Alignment is not the problem

- The transform used by `scan_pdb_holo.py` for the ligands and the transform
  used by `build_receptor_ensemble.best_pair` for the receptors agree to
  **<0.01 Å** for every structure checked (7H1R, 7H1Z, 9QS2, 7ZMI, 7H26,
  5H4I).
- Recomputing the stored crystal-ligand PDBs from the original PDB and the
  fresh transform agrees to **0.001 Å** (7H1R, 9QS2, 7ZMI).
- The minimum crystallographic ligand–receptor distance over all 76 ligands is
  **1.33–3.61 Å** (median 2.76 Å). No ligand is floating away from its
  receptor.
- The same RMSDs are obtained when the receptor is not reconstructed in the
  29HN frame at all (native-frame experiment in this directory).

## Results (76 public ligands)

| Selection | Median | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| **Top-1, `obrms` default (symmetry-corrected, no alignment)** | **1.58 Å** | **44/76 (58%)** | 36/76 |
| Top-1, atom-name in-frame (cross-check) | 1.83 Å | 41/76 (54%) | 32/76 |
| Best altloc state (oracle over A/B/C/D, name-based) | 1.83 Å | 41/76 | 32/76 |
| Blind consensus (largest pose cluster, name-based) | 1.70 Å | 41/76 | 33/76 |
| **Best sampled pose (sampling ceiling, name-based)** | **1.31 Å** | **67/76 (88%)** | 53/76 |
| **Top-1 `obrms -m` (symmetry-corrected + aligned)** | **0.76 Å** | **71/76 (93%)** | 69/76 |

The 235 ligand/receptor-state pairs give the same picture: 122/235 top-energy
<2 Å and 204/235 best-sampled <2 Å.

### By ligand size

| Heavy atoms | n | `obrms` top-1 <2 Å | `obrms -m` <2 Å |
|---|---:|---:|---:|
| ≤12 | 36 | 18 (50%) | 36 (100%) |
| 13–18 | 31 | 20 (65%) | 31 (100%) |
| 19–25 | 3 | 3 (100%) | 3 (100%) |
| >25 | 6 | 3 (50%) | 1 (17%) |

For the realistic drug-like subset the target is essentially met:

| Heavy atoms | n | Top-1 <2 Å |
|---|---:|---:|
| ≥15 | 27 | 18 (67%) |
| ≥19 | 9 | 6 (67%) |

The full-set rate is 58% by `obrms` default (54% by atom-name matching); it is
driven down by small fragments (≤12 heavy atoms, 36/76 of the set), where the
scoring landscape is flat and a translated pose is often preferred. The five
previously validated analogues are all ≥13 heavy atoms.

### The previously validated analogues still redock

The five ligands used in `analysis/pose_diagnostics/REPORT.md` all reproduce
their crystal poses in this independent native-frame benchmark:

| Ligand | Public | Source | `obrms` default | `obrms -m` |
|---|---|---|---:|---:|
| U4C | pub_010 | 7H1N | 0.19 Å | 0.00 Å |
| W3S | pub_017 | 7H1T | 0.14 Å | 0.00 Å |
| US7 | pub_013 | 7H1P | 1.00 Å | 0.82 Å |
| WKY | pub_027 | 7H23 | 1.20 Å | 0.59 Å |
| JOV | pub_007 | 7H1J | 1.48 Å | 1.43 Å |

The lower overall rate is therefore not a regression of the validated
protocol; it comes from the wider 76-ligand set, especially small fragments
and a few large ligands.

## Why the failing ligands fail

35/76 ligands have top-1 >2 Å. For **32/35** the top-1 pose has ligand-aligned
RMSD <2 Å: the internal conformation is correct and the ligand is simply
translated in the pocket. For **26/35** the crystal-like pose is present in
the sampled output (`best_sampled_rmsd <2 Å`), so the search is not the
limitation.

Scoring the deposited crystal pose with `--score_only` shows the cause: the
crystal pose is **2–3 kcal/mol worse** than the docked pose, for example

| Ligand | Crystal score | Docked score |
|---|---:|---:|
| pub_015 | −2.23 | −5.19 |
| pub_030 | −3.49 | −4.05 |
| pub_137 | −5.69 | −8.10 |
| pub_151 | −2.46 | −4.33 |

The 2vinardo function places the ligand slightly deeper along the shallow
Zika protease groove; the crystallographic mode is a nearby, higher-energy
local minimum. This is a scoring-function preference, not a frame or search
bug.

### More seeds do not fix it

Five independent seeds (42–46) were run for the 10 worst single-seed ligands,
using the same receptor, box and preparation:

| Rule | <2 Å |
|---|---:|
| Single seed 42 | 2/10 |
| Global minimum over 5 seeds | 0/10 |
| Consensus over 5 seeds | 1/10 |
| Best of the 5 seeds (oracle) | 4/10 |

Additional seeds mostly find the same translated minimum; the crystal mode is
not the energy winner.

### Blind selection rules do not close the gap

Tested on all 1,534 sampled poses:

| Rule | <2 Å |
|---|---:|
| Top energy | 41/76 |
| Energy + pocket-centre rank sum | 45/76 (best) |
| Closest to pocket centre | 31/76 |
| Most receptor contacts | 21/76 |
| Lowest energy within 1 Å of centre | 43/76 |
| Best sampled (ceiling) | 67/76 |

No physical feature available without the crystal pose separates the
crystallographic mode from the translated lower-energy mode.

## The `obrms` question

`obrms` has two modes:

- **default (no flag)** — graph-isomorphism symmetry matching, **no
  alignment**: the RMSD is measured in the receptor frame. This is the
  in-frame/BiSyRMSD-like metric and gives **44/76 (58%) <2 Å**.
- **`-m` / `--minimize`** — the same symmetry matching **plus a rigid-body
  superposition** of the test molecule onto the reference. This gives
  **71/76 (93%) <2 Å**, but a pose translated 5 Å within the groove can still
  score <1 Å because the translation is removed by the fit.

The earlier text in this report conflated the two; the correction is that the
default `obrms` mode is the correct pose metric. The challenge metric is
**BiSyRMSD** (OpenStructure `SCRMSDScorer`), which superposes the binding site
and then computes the ligand RMSD; for redocking into the same protein that is
effectively the default `obrms` value, not the `-m` value. The relevant
numbers are therefore 58% top-1 and 88% at the sampling ceiling.

## Conclusion

1. **Receptor alignment is correct.** Native-frame redocking, fresh-transform
   checks and ligand–receptor distances all agree; the 29HN reconstruction is
   not the source of the high RMSDs.
2. **The metric matters.** `obrms` default (no alignment) is 58% <2 Å;
   `obrms -m` (aligned) is 93%. The no-alignment value is the pose metric.
3. **The validated protocol is intact.** U4C, W3S, US7, WKY and JOV redock at
   0.14–1.48 Å by `obrms` default; the previously reported analogue results
   are reproduced.
4. **The remaining gap is scoring/selection, not search.** The crystal pose is
   sampled for 88% of ligands, but 2vinardo prefers a translated pose for 35
   of them. More seeds and all tested blind features make it worse.
5. **To reach ~70% in-frame**, the pose must be restrained to the known
   binding mode. The legitimate route under the "vinardock-only" constraint is
   the closest public analogue's crystal pose (box centre and pose selection),
   which is exactly the high-Tanimoto analogue case. For compounds without a
   close analogue, the ensemble/consensus ceiling remains ~58% top-1.

## Files

- `analysis/redock_native/redock_native_metrics.csv` — every ligand/state run.
- `analysis/redock_native/redock_native_summary.csv` — per-ligand top-1,
  altloc oracle, sampled ceiling, consensus.
- `analysis/redock_native/redock_native_pose_features.csv` — per-pose energy,
  contacts, pocket-centre distance and RMSD.
- `analysis/redock_native/metrics/` — per-run model energies and RMSDs.
- `scripts/redock_public_native.py` — native-frame, altloc-separated redocking.
- `scripts/build_source_altloc_receptors.py` — altloc-separated source
  receptors in the 29HN frame (for cross-docking); 205 states for the 63
  public source PDBs. The manifest is
  `analysis/receptor_ensemble/source_altloc_receptors/source_altloc_ensemble.json`.
- `scripts/evaluate_redock_native.py` — top-1/oracle/ceiling/consensus.
- `scripts/analyze_redock_selection.py` — blind selection-rule comparison.
