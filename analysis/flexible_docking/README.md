# Flexible Tyr150/Asp129 docking comparison

Run the flexible docking:

```bash
THREADS=4 ./scripts/run_flexible_docking.sh runs/flex_Y150_D129
```

The script calls vinardock directly because the pipeline's flex-mode score
cross-check compares `log.csv` `E_corrected` with REMARK 980 (which is
`binding_energy` in flex mode). It then writes a valid `dock/status.json`
from the PDBT energies and runs the pipeline `analyse` stage.

Compare with the rigid hybrid selection:

```bash
.tools/validate-venv/bin/python scripts/compare_flexible_docking.py
```

Outputs in this folder:

- `flex_vs_rigid.csv` — all 400 ligands: rigid/flex energies, pose RMSD,
  Tyr150/Asp129 side-chain movement and contact counts.
- `focus_ligands.csv` — the 176 poses with extensive rigid contacts to both
  Tyr150 and Asp129 (≥3 ligand atoms within 5 Å of each).
- `posebusters_flex.csv`, `posebusters_flex_hybrid.csv` — PoseBusters
  results for the flexible and flex/rigid hybrid selections.
- `analog_flex_vs_rigid.csv` — rigid vs flex scaffold RMSD and contact
  Jaccard for the nine high-Tanimoto public-ligand/challenge pairs.
- `analog_sucos.csv` — Runs n’ Poses-style SuCOS (protein-frame and
  shape-aligned) for the same pairs.

The full interpretation is in
`analysis/conformational_diversity/REPORT.md`.
