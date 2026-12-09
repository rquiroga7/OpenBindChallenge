# Covalent-ligand filter for the public PDB set

## Method

- Source: the 294-entry RCSB full-text set (`data/pdb_holo_ids_all294.txt`).
- For each entry, parsed PDB `LINK` records and matched both partners to the
  per-instance ligand inventory (`analysis/pdb_holo/all_ligands.csv`).
- Counted a link as covalent when a ligand atom is bonded to a non-water,
  non-ion partner at **≤2.0 Å** (excludes metal coordination and hydrogen
  bonds).
- Removed every entry with at least one such ligand–protein link.

## Result

| | Count |
|---|---:|
| Entries in the public superset | 294 |
| Entries with a covalent ligand link | **29** |
| Entries kept (non-covalent) | **265** |
| Covalent links found | 77 |

Files:

- `data/pdb_holo_ids.txt` — filtered **265** non-covalent entries.
- `data/pdb_holo_ids_all294.txt` — the original 294-entry superset.
- `data/pdb_holo_ids_covalent.txt` — the 29 removed entries.
- `analysis/pdb_holo/covalent_links.csv` — every link with atoms, residues and
  distance.

## What the 29 removed entries are

**Drug-like covalent ligands (5 entries):**

| Entry | Ligand | Link | Note |
|---|---|---|---|
| 5LC0 | 6T8 | B4–Ser1135 OG, 1.61/1.63 Å | boronic acid, two copies |
| 7ZNO | JQI | B–Ser135 OG, 1.47 Å | boronic acid |
| 5H6V | 7HS | CAO–Ser135 OG, 1.47 Å | dipeptide aldehyde |
| 5YOF | 7HS | CAO–Ser135 OG, 1.45 Å | dipeptide aldehyde |
| 5YOD | BEZ | C–Ser135 OG, 1.22–1.76 Å | benzamidine; very short links, likely a modelling artifact |

**Peptide / isopeptide / modified-residue linkages (20 entries):**
`5KVF`, `5KVG` (PCA), `5ZMS` (DLY/DAR), `5ZOB` (00S), `6JPW` (C0F),
`7DOC` (HHC), `7O55`, `7OBV`, `7OC2`, `7PFQ`, `7PFY`, `7PFZ`, `7PG1`, `7PGC`,
`7VXY`, `7ZWK`, `8AQA`, `8AQB`, `8AQK`, `8Y9V` (V7T/V8N/ORN/DPN/DNE/BAL/4J5
etc. linked through Lys/Arg/Gly).

**N-glycosylation (4 entries):**
`7A3O`, `7A3R`, `7A3T`, `7CTH` (NAG C1–Asn ND2, ~1.45 Å).

Some entries have both peptide and glycan links, so the subgroup counts
overlap.

## If you only want drug-like covalent ligands removed

The conservative list is the 5 entries
`5H6V, 5LC0, 5YOD, 5YOF, 7ZNO` (plus the borderline `5YOD`). Removing only
those leaves **289** entries. The strict 265-entry list above also removes
peptide/glycan complexes, which are not small-molecule docking targets but do
contain covalently linked ligands.

## Caveat

The filter is entry-level: an entry with both a covalent peptide/glycan and a
non-covalent small molecule is removed entirely. The ligand-instance-level
inventory (`all_ligands.csv`) can be filtered separately if those entries
should be retained for their non-covalent ligands.
