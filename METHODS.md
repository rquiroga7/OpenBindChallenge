# Methods — OpenBind Blind Challenge 1

Code and data: <https://github.com/rquiroga7/OpenBindChallenge>

Target: Zika virus NS2B–NS3 protease, closed conformation (PDB `29HN`).
Ligands: 400 blinded SMILES from the challenge test set.

## Receptor and box

- Receptor: `29HN` ATOM records, waters removed, altloc A retained.
- Docking box: center `(13.0785, 17.0475, 14.138)`, size
  `(22.607, 21.249, 28.640)` Å, derived from the `7HS` dipeptide of
  `5H6V` superposed onto `29HN` (autobox 8 Å).

## Submissions prepared

### `vinardock_baseline_static`

- Vinardock static build from the `vinardock-skill` bundle.
- Standard recipe (tricubic PSO-MC), 20 conformations per ligand,
  20 independent seeds (42–61), 24 threads.
- Poses selected across the seed ensemble: consensus clustering for strong
  clusters, global minimum for weak clusters; four ligands adjusted to a
  nearby PoseBusters-passing pose.
- 400/400 official validator; 399/400 PoseBusters.

### `vinardock_baseline_dockmode`

- `vinardock-26-10-4` (from `/home/rquiroga/2vinardo_code/Vinardock-26-10`),
  `--exhaustiveness dock`, 24-type parameter tables
  (`param.24type.dat`, `param.24type.TxT.dat`).
- Standard PSO-MC, 20 conformations, one seed (42), 24 threads.
- 400/400 official validator; 398/400 PoseBusters
  (`blind_challenge_098` protein contact, `_129` internal clash).

### `vina_baseline`

- AutoDock Vina 1.2.7 (Linux build), exhaustiveness **32**,
  20 modes, seed 42, 4 CPUs per ligand.
- Receptor and ligand PDBQT files prepared with Meeko 0.7.1
  (Gasteiger charges).
- Best Vina-affinity pose per ligand.
- Run completed for all 400 ligands; built and validated after the run.

### `gnina_baseline`

- GNINA 1.3.3 (CPU-only prebuilt release, `--no_gpu`).
- To keep the CPU baseline practical, the equivalent of GNINA's default
  `rescore` mode is run in two steps:
  1. Vina search with `--cnn_scoring none`, exhaustiveness 8, 5 modes;
  2. GNINA default CNN ensemble rescoring of those 5 poses;
  3. highest `CNNscore` pose selected.
- 400/400 official validator; 390/400 PoseBusters (10 internal clashes).

## Validation

Each archive contains exactly 400 PDB files named
`blind_challenge_001.pdb` … `blind_challenge_400.pdb`, each with the
receptor (chains A/B) and one `LIG` residue on chain C.

Local checks:

- `scripts/validate_submission.py` — the challenge's own
  `structure_validation.py`, with all 400 expected IDs and SMILES.
- PoseBusters 0.6.5 `dock` configuration.

## Software and data

- Vinardock / vinardock-skill, PLIP 3.0.1, Open Babel 3.1.1.
- AutoDock Vina 1.2.7, Meeko 0.7.1.
- GNINA 1.3.3.
- Public PDB structures used only for protocol validation and analogue
  comparison; no proprietary training data.
