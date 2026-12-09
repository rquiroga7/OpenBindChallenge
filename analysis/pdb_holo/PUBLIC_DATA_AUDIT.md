# Public Zika NS2B–NS3 ligand-data audit

## Headline

We do **not** have 76 public ligands. The public PDB set contains **294
entries** and **247 unique ligand chemistry** (245 non-boron, 2 boron) by the
6–45-heavy-atom definition used below; a 5–60-heavy-atom cut gives **271
unique**. The official description of “≈294 entries, ≈264 unique ligands” is
consistent with this bracket.

The old 76-ligand set was produced by three filters that removed most of the
public chemistry, one of them incorrectly.

## Covalent-ligand filter

The 294-entry superset is preserved in `data/pdb_holo_ids_all294.txt`. A PDB
`LINK` filter against the ligand inventory removes **29 entries with a
covalently linked ligand**, leaving **265 non-covalent entries** in
`data/pdb_holo_ids.txt`. The removed set is in
`data/pdb_holo_ids_covalent.txt`; see `COVALENT_FILTER.md` for the breakdown
(5 drug-like covalent entries — 5H6V, 5LC0, 5YOD, 5YOF, 7ZNO — plus peptide,
isopeptide and N-glycosylation linkages).

## Where the numbers came from

The ID list is the result of an RCSB **Search API** full-text query, not a
manual text match against individual PDB files. Exact request:

```json
POST https://search.rcsb.org/rcsbsearch/v2/query
{
  "query": {
    "type": "terminal",
    "service": "full_text",
    "parameters": {"value": "Zika virus NS2B-NS3 protease"}
  },
  "return_type": "entry",
  "request_options": {"paginate": {"start": 0, "rows": 1000}}
}
```

The API returned `total_count = 294`; `data/pdb_holo_ids_all294.txt` is that
`result_set` (the filtered non-covalent list is separate). The earlier list added the filter

```json
{"type": "terminal", "service": "text",
 "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count",
                "operator": "greater", "value": 0}}
```

which reduced the search to **267** entries. The 27 excluded entries are
apo/peptide-only (they add no small-molecule ligands). The coordinates were
then downloaded individually from `https://files.rcsb.org/download/<ID>.pdb`.

This is a broad indexed full-text search (titles, abstracts and metadata), so
it is a candidate set rather than a strict target-sequence definition. A
stricter UniProt/polymer-entity or sequence-identity query can be run to
reconcile the count; the challenge's quoted "≈294 entries" matches this
full-text result.

`29HN, 5GJB, 5GPI, 5GXJ, 5T1V, 5TFN, 5TFO, 5ZMQ, 5ZMS, 5ZOB, 6JPW, 7A3U,
7DOC, 7O55, 7OBV, 7OC2, 7PFQ, 7PFY, 7PFZ, 7PG1, 7PGC, 7T17, 7VXY, 8AQA,
8PN6, 8V0H, 8Y9V`.

All 294 are now downloaded (`data/pdb_holo_ids_all294.txt`, `/tmp/opencode/pdb_holo`).

## Why the old set had only 76

1. **Pocket cut.** Only ligands whose nearest atom was within 12 Å of the
   29HN box centre were kept: 155 instances from 142 entries.
2. **Size cut.** 6–45 heavy atoms.
3. **False “boron” filter — the major loss.** Every `A1B`, `A1J` and `JQI`
   residue was excluded because those codes were assumed to be
   boron-containing and the new vinardock build asserts on B atom types.
   In reality:
   - `A1B` is a **generic ligand code reused for 76 different molecules**;
     only **3 of 319 instances** contain an actual boron atom.
   - `7HOJ A1B` contains **Br (bromine)**, not B; most A1B entries are
     C/N/O/F/S fragments.
   - The true boron ligands are just `5LC0 6T8` (two copies) and `7ZNO JQI`.
   Excluding all of A1B/A1J/JQI deleted the largest public fragment series.
4. **CCD-code collision.** Even the 76 “supported” rows are only **67
   distinct molecules**; `A1A` alone is 30 instances / 27 unique SMILES.

Ligand uniqueness therefore has to be established from the deposited
coordinates (canonical SMILES), not from the CCD residue name.

## Full inventory

Built by `scripts/build_public_ligand_inventory.py`:

- 294 entries scanned; **244 entries contain a ligand** in the 6–45-heavy,
  non-water/non-ion class (184 of them align to 29HN; the rest are other
  constructs).
- **319 ligand instances**.
- **247 unique canonical SMILES** (Open Babel `-ocan` on the deposited
  coordinates):
  - **245 non-boron** — dockable with the current binary,
  - **2 boron** — `5LC0 6T8` and `7ZNO JQI` (boronic acids),
- **155 unique non-boron ligands within 12 Å of the pocket** — the realistic
  active-site public benchmark, versus the old 76.

Reused codes (instances / unique SMILES):

| Code | Instances | Unique SMILES |
|---|---:|---:|
| A1B | 76 | 76 |
| A1A | 30 | 27 |
| A1C | 19 | 18 |
| A1J | 6 | 6 |
| V7T | 13 | 1 |
| V8N | 7 | 1 |
| DLY | 6 | 1 |
| DAR | 6 | 2 |
| A1H | 6 | 2 |

## Consequences

- Our previous 76-ligand redocking benchmark, SuCOS selection and Tanimoto
  analogue coverage were computed on a small, chemically distorted subset.
- The missing A1B/A1C/A1A fragment series are exactly the kind of close
  analogues that could improve challenge-compound selection.
- The “boron” exclusion is not needed for 245 of the 247 unique ligands; only
  the two boronic acids need a different binary or exclusion.

## Next steps

1. Re-dock the **245 non-boron unique ligands** on their source receptors
   (altloc-separated) and recompute the redocking success rate.
2. Recompute the public analogue relationships (MCS/Tanimoto) on the true
   per-instance SMILES, not the CCD codes.
3. Add the two boronic acids via the older static binary, or exclude them
   explicitly and document it.
4. Rebuild the receptor/selection ensemble against the full public set.

## Files

- `analysis/pdb_holo/all_ligands.csv` — 319 ligand instances: entry, residue,
  chain, heavy atoms, boron flag, canonical SMILES, 29HN-frame centroid,
  pocket distance, contacts.
- `analysis/pdb_holo/all_ligands_unique.csv` — 247 unique chemistry, one
  representative per SMILES.
- `scripts/build_public_ligand_inventory.py` — reproducible inventory builder.
- `data/pdb_holo_ids.txt` — the **265 non-covalent** RCSB entry IDs.
- `data/pdb_holo_ids_all294.txt` — the original 294-entry superset.
- `data/pdb_holo_ids_covalent.txt` — the 29 entries removed by the covalent
  filter; see `COVALENT_FILTER.md`.
