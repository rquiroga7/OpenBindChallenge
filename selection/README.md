# Pose selections

Generated from the 20 seed runs (`runs/zika_v1_std_s42` – `s61`) by
`scripts/select_poses.py`.

| File | Rule |
|---|---|
| `consensus.json` | largest 2 Å RMSD cluster, then its lowest-energy pose |
| `global_min.json` | lowest-energy pose across all 20 runs |
| `hybrid_base.json` | automated hybrid: consensus when the largest cluster has ≥ 8/20 seeds, otherwise global minimum |
| `hybrid.json` | `hybrid_base.json` plus four manual PoseBusters fixes (used for the reported submission) |

Each entry records the chosen `run`, its `energy`, `cluster_size`,
`n_clusters`, and the global-minimum run/energy for reference.

`hybrid.json` additionally contains four manual PoseBusters fixes
(`"posebusters_fix": true`): `blind_challenge_117`, `_129`, `_176`, and
`_230` were moved to the nearest passing pose after the initial selection
failed a PoseBusters check. `blind_challenge_098` has no passing pose near
its converged binding mode and remains the single known PoseBusters failure.

Rebuild a selection from scratch with the validation environment:

```bash
.tools/validate-venv/bin/python scripts/select_poses.py \
  --runs 'runs/zika_v1_std_s*' --out selection/hybrid.json --method hybrid
```
