# OpenBind Blind Challenge 1 — vinardock setup and docking

Docking run for the [OpenBind Blind Challenge 1](https://huggingface.co/spaces/openadmet/openbind-blind-challenge-1)
(Zika virus NS2B-NS3 protease, 400 compounds) using the
[vinardock-skill](https://github.com/arloa/vinardock-skill) pipeline.

**Nothing has been uploaded to the challenge.** The validated submission
zips are generated locally under `submission/`; submission is a separate,
manual step.

The repository is self-contained except for the large/generated pieces:
`vinardock-skill/`, `.tools/`, `runs/`, and the unpacked/zips under
`submission/` are gitignored. `setup.sh` recreates the toolchain and the
committed selection JSONs reproduce the selected poses.

## Quick start

```bash
./setup.sh                 # clone skill, install PLIP + validation env
./scripts/run_ensemble.sh  # dock 400 ligands with 20 seeds + select poses
```

## What was installed

| Component | Location |
|---|---|
| vinardock-skill (repo, static `vinardock` + `obabel-vinardock`, params) | `vinardock-skill/` (cloned by `setup.sh`) |
| OpenCode skill registration (symlink) | `.opencode/skills/vinardock-skill` |
| `uv` (used once to provision PLIP) | `.tools/uvbin/uv` |
| PLIP 3.0.1 analysis venv | `vinardock-skill/.tools/plip-venv` |
| Validation venv (MDAnalysis, RDKit, PoseBusters) | `.tools/validate-venv` |

The skill's bundled binaries are static linux-amd64 builds, so no separate
binary download was needed; they are used in place from `vinardock-skill/bin/`.

## Inputs (`data/`)

| File | Source |
|---|---|
| `openbind-blind-challenge-1-TEST-BLINDED.csv` | HF dataset `openadmet/openbind-blind-challenge-1` (400 SMILES) |
| `ligands.smi` | generated from the CSV (`SMILES<TAB>blind_challenge_NNN`) |
| `29HN.pdb` | RCSB — closed-conformation NS2B-NS3 construct named in the challenge (1.77 Å) |
| `autobox_ref.pdb` | ligand `7HS` from PDB `5H6V`, superposed onto `29HN` by Cα alignment |

`5H6V` is isomorphous with `29HN` (193 shared Cα, 0.26 Å RMSD) and its
dipeptide inhibitor spans the S1/S2 substrate cleft. The reference ligand
therefore defines the active-site box without relying on the blinded
compounds:

```
center = (13.0785, 17.0475, 14.138)
size   = (22.607, 21.249, 28.640)   # autobox 8 Å
```

## Protocol

* receptor prep: `--drop_hetatm` (removes 119 waters; the polymer is kept)
* recipe: `standard` (tricubic PSO-MC, 50 particles, up to 200 iterations)
* `--conformations 20`, `--pose 1`, `--calc_lig_rmsd` (pipeline default)
* 20 independent seeds (42–61), 24 threads
* all 400 ligands docked in every seed; no ligand failed

The run is fast (~80 s per seed after prep; prep is cached), so an ensemble
is affordable. Independent seeds land in different local minima: median
pairwise pose-1 RMSD is ~2.5 Å, and each seed is the lowest-energy run for
only ~20% of compounds. Poses are therefore selected across the ensemble,
not from a single run.

```bash
python3 vinardock-skill/scripts/pipeline.py workflow \
  --run_dir runs/zika_v1_std_s42 \
  --prepare_receptor data/29HN.pdb \
  --prepare_ligand data/ligands.smi \
  --prepare_autobox_ligand data/autobox_ref.pdb \
  --autobox 8 --recipe standard --drop_hetatm \
  --pose 1 --threads 24 --conformations 20 --seed 42
```

## Pose selection (`selection/`, `scripts/`)

Pose 1 from each of the 20 runs is clustered by heavy-atom RMSD (2 Å cutoff)
in the common receptor frame. The two base selections are:

* `consensus` — largest cluster (ties by its best energy), then its
  lowest-energy member;
* `global_min` — lowest energy across all 20 runs.

The recommended `hybrid` uses consensus when the largest cluster has at
least 8/20 seeds (the ensemble agrees), and the global minimum otherwise
(the ensemble is split, so trust the scoring function). `hybrid_base.json` is
the automated output; the committed `hybrid.json` adds four manual
PoseBusters fixes (117, 129, 176, 230) and is the reported selection. Ligand
098 has no passing alternative near its converged binding mode.

```bash
.tools/validate-venv/bin/python scripts/select_poses.py \
  --runs 'runs/zika_v1_std_s*' --out selection/consensus.json --method consensus
```

| Selection | Clusters/ligand (median) | Largest cluster (median) | Energy penalty vs global min |
|---|---:|---:|---:|
| consensus | 4 | 12 / 20 | 0.00 kcal/mol (mean 0.06) |
| global_min | 4 | 12 / 20 | 0 |
| hybrid | 4 | 12 / 20 | 0 for strong clusters; lower energy for 34 weak-cluster ligands |

## Results

* 400/400 complexes produced and analysed (PLIP) in every run.
* Best-score range across the selected poses: −8.59 to −3.27, median
  −6.65 kcal/mol (2vinardo).
* PoseBusters (`dock` mode, protein + ligand): **399/400** pass all 22
  checks in the hybrid, consensus and global-min selections.
  `blind_challenge_098` is the only failure — a single C···O protein contact
  at 2.37 Å (0.73 of the scaled VdW sum; threshold 0.75). It was left in its
  converged pose because every PoseBusters-passing alternative in the
  20-seed ensemble was ≥8.6 Å away and ~0.9 kcal/mol worse. A focused
  30-seed search converged to the same pose (0.02–0.03 Å from the
  consensus), so the contact is intrinsic to this binding mode, not an
  under-sampling artefact.
* The challenge's own validator (`challenge-tools/validation/structure_validation.py`,
  with all 400 IDs and SMILES): **400/400 pass, 0 errors** for all three
  submissions.

```bash
.tools/validate-venv/bin/python scripts/validate_submission.py submission/hybrid.zip
```

A control redock of the fragment `7HQ` from `5H4I` into `29HN` reproduced
the crystal pose at 0.34–0.66 Å RMSD across five seeds, so the box and
protocol recover a known fragment binding mode.

### Public PDB cross-check

`analysis/pdb_holo/REPORT.md` compares the predictions with 267 public Zika
NS2B–NS3 holo entries (155 active-site ligands from 142 entries after
filters). The predicted poses reproduce the crystallographic contact
profile (Pearson 0.973, Spearman 0.944 against 20–36-heavy-atom crystal
ligands) and all 400 centroids fall within 5 Å of a crystallographic ligand
centroid. Close-analogue comparisons are strongest for
`blind_challenge_042` (0.26 Å to the VWJ crystal pose) and
`blind_challenge_345` (1.9–2.8 Å); `blind_challenge_098`, `_354` and `_362`
are the least certain.

`analysis/pose_diagnostics/REPORT.md` tests whether those differences are
protocol failures: the exact public ligands US7, U4C, JOV, WKY and W3S all
dock back to their crystal poses (20/20 seeds within 2 Å; 0.56–0.79 Å for
the best poses), and minimization stays in the same basin. The box contains
100% of every crystal ligand, so the analogue differences are chemical, not
box/search/scoring failures.

`analysis/conformational_diversity/REPORT.md` compares backbone and
side-chain conformations across the 201 well-aligned closed holo structures.
Backbone variation is small (per-residue Cα RMSD median 0.20 Å), and the
catalytic triad/S1 residues are essentially single-conformer. The main
side-chain flexibility in the pocket is at Asp129, Tyr150, Asn158, Val154,
Ser160, Lys54 and Trp50; these are the residues most likely to benefit from
flexible side-chain docking or multiple receptor conformations. The poses
with the most extensive contacts to Trp50/Tyr150/Val154/Asn158 are
`blind_challenge_129` (three of the four at 5 Å), `_299`/`_308`
(Trp50+Tyr150), `_067`/`_293` (Tyr150+Val154), and `_354` (the largest
Trp50 contact).

A flexible Tyr150/Asp129 run (`runs/flex_Y150_D129`, 4 threads) improved
the Vinardo score in 386/400 poses (median −0.92 kcal/mol), but it often
moves the ligand substantially (median 2.06 Å; 160/400 >3 Å) and the gain is
driven mainly by Asp129 remodeling. The high-Tanimoto analogue comparison
shows the risk: the best rigid match (`blind_challenge_042`, 0.26 Å to the
VWJ crystal pose) is moved 9.86 Å away by flex docking, while both
`blind_challenge_345` analogues get worse. Runs n’ Poses-style SuCOS
confirms it independently: 80.7 (rigid) vs 0.0 (flex) for `042`, and
39.4/41.8 (rigid) vs 33.6/30.2 (flex) for the two `345` analogues. The flex/rigid hybrid
(`selection/flex_hybrid.json`, `submission/flex_hybrid.zip`) passes
PoseBusters 400/400 and the official validator 400/400, but it is an
**exploratory alternative**; the rigid `hybrid.zip` remains primary. See
`analysis/conformational_diversity/REPORT.md` for the full comparison.

## Submissions (not uploaded)

| File | Description |
|---|---|
| `submission/hybrid.zip` | **primary/recommended** — rigid consensus for strong clusters, global min for weak clusters |
| `submission/flex_hybrid.zip` | exploratory flex/rigid hybrid — Tyr150/Asp129 flex where it passes PoseBusters and improves the score; analogue-anchored for 042/345 |
| `submission/consensus.zip` | 400 PDBs, largest-cluster pose for every ligand |
| `submission/global_min.zip` | 400 PDBs, lowest-energy pose across all 20 runs |
| `submission/v1.zip` | single-seed (42) baseline, kept for comparison |

The archives are local build artifacts and are not committed; the committed
`selection/*.json` files reproduce them with `scripts/build_submission.py`.

Each PDB is the 29HN receptor (chains A/B) plus one ligand residue `LIG`
on chain C, with ligand hydrogens removed and CONECT records added. Rebuild
with:

```bash
python3 scripts/build_submission.py \
  --selection selection/hybrid.json --out submission/hybrid
```

## Layout

```
setup.sh           clone skill, install PLIP + validation environment
data/              inputs (CSV, SMILES, 29HN receptor, autobox reference)
analysis/pdb_holo/ public PDB cross-check (report, ligand contacts, analogues)
analysis/pose_diagnostics/ crystal-pose score/minimize/redock diagnostics
analysis/conformational_diversity/ backbone/side-chain/rotamer diversity
selection/         hybrid.json, consensus.json, global_min.json (ligand -> run)
scripts/           run_ensemble.sh, run_flexible_docking.sh, build_submission.py,
                   select_poses.py, validate_submission.py, scan_pdb_holo.py,
                   analyze_conformational_diversity.py, flexible_residue_contacts.py,
                   compare_flexible_docking.py
submission/        PoseBusters result CSVs (zips/PDBs are gitignored)
challenge-tools/   validator + evaluation code from the challenge tutorial
runs/              per-seed run dirs (gitignored)
vinardock-skill/   cloned skill (gitignored)
.tools/            local uv + validation venv (gitignored)
```

## Caveats

* Rigid receptor: side-chain flexibility was not sampled. `--flexres.autoflex`
  selected no residues in a trial and was dropped.
* The box covers the closed-conformation active site; compounds that bind
  elsewhere in the crystal would be missed.
* Score/pose selection uses the vinardo energy and cross-seed recurrence, not
  experimental data (the challenge is blinded).
