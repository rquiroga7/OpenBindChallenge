# PDB holo-structure comparison

Sanity check of the 400 vinardock predictions against public Zika
NS2B–NS3 protease structures that contain a bound ligand.

## Method

- RCSB Search API full text `Zika virus NS2B-NS3 protease` → **294 entries**
  (current `data/pdb_holo_ids.txt`). The earlier scan added
  `nonpolymer_entity_count > 0`, which gave the 267 liganded entries used for
  the contact comparison.
- Each structure was superposed onto our receptor (`data/29HN.pdb`) using
  shared Cα atoms. The median alignment RMSD was **0.25 Å** (median
  resolution 1.73 Å), confirming that the public structures share the same
  closed-conformation crystal form.
- Ligand HETATM groups were transformed into the `29HN` frame, excluding
  waters, ions and common cryoprotectants/buffers. Groups with 6–45 heavy
  atoms whose nearest atom was within 12 Å of the docking-box centre were
  kept: **155 ligands from 142 entries**.
- Protein contacts were defined as receptor atoms within 4 Å of any ligand
  heavy atom.

## Global agreement

For crystal ligands of comparable size (20–36 heavy atoms, n = 67) versus
our 400 predictions:

| Contact residue | Crystal frequency | Prediction frequency |
|---|---:|---:|
| B:GLY151 | 100% | 96% |
| B:TYR130 | 100% | 93% |
| B:TYR161 | 100% | 97% |
| B:SER135 | 99% | 92% |
| B:ALA132 | 93% | 88% |
| B:ASN152 | 93% | 82% |
| B:HIS51 | 93% | 86% |
| A:ASP83 | 88% | 80% |
| B:ASP75 | 82% | 70% |
| A:GLY82 | 81% | 56% |
| B:TYR150 | 78% | 74% |

Contact-frequency correlation across all 48 observed residues:
**Pearson 0.973, Spearman 0.944**.

Predicted ligand centroids versus the set of crystallographic ligand
centroids in the same frame:

| Centroid distance to nearest crystal ligand | Fraction of 400 |
|---|---:|
| < 2 Å | 97.0% |
| < 3 Å | 98.8% |
| < 5 Å | 100.0% |

Median nearest-centroid distance: **0.3 Å**. The dense coverage of the
fragment series makes this test permissive, but together with the contact
profile it shows the predictions occupy the crystallographic binding
hotspot rather than a surface or alternate site.

## Close-analogue comparisons

Public ligands were matched to the 400 challenge SMILES by Morgan
fingerprint. For the closest analogues, the crystal ligand and our
prediction were mapped through their common graph and compared directly
(no superposition; both are already in the `29HN` frame). `Jaccard` is the
overlap of the 4 Å contact-residue sets.

| Public ligand | PDB | Challenge compound | Tanimoto | Scaffold RMSD | Contact Jaccard |
|---|---|---|---:|---:|---:|
| VWJ | 7H1I | `blind_challenge_042` | 0.65 | **0.26 Å** | 0.80 |
| 7HQ | 5H4I | `blind_challenge_345` | 0.61 | **1.94 Å** | 0.75 |
| T6R | 7H1X | `blind_challenge_345` | 0.72 | **2.84 Å** | 0.89 |
| US7 | 7H1P | `blind_challenge_330` | 0.69 | 4.45 Å | 0.29 |
| U4C | 7H1N | `blind_challenge_098` | 0.61 | 4.73 Å | 0.64 |
| JOV | 7H1J | `blind_challenge_099` | 0.52 | 6.52 Å | 0.69 |
| WKY | 7H23 | `blind_challenge_362` | 0.66 | 10.82 Å | 0.00 |
| UWD | 7H2O | `blind_challenge_354` | 0.57 | 11.37 Å | 0.14 |
| W3S | 7H1T | `blind_challenge_354` | 0.53 | 12.48 Å | 0.07 |

Interpretation:

- `blind_challenge_042` is essentially crystal-validated by the VWJ
  analogue (0.26 Å, 8/10 shared contacts).
- `blind_challenge_345` is in the same site with the same contact
  residues; the 1.9–2.8 Å spread between two analogues reflects
  substituent-dependent orientation.
- `blind_challenge_099` and `blind_challenge_330` are in the right site
  but orientationally different from the public analogues.
- `blind_challenge_354` and `blind_challenge_362` are the weakest cases:
  our poses and the public analogues occupy different sub-sites/modes.
  These would be the first candidates for template-guided correction.
- `blind_challenge_098`: the des-bromo analogue U4C crystallises in the
  same sub-pocket and shares all seven of its contact residues with our
  prediction, but the scaffold RMSD is 4.7 Å and 098 is the single
  PoseBusters failure (C···O at 2.37 Å). The bromine substituent and/or a
  small orientational shift may be responsible. A trial U4C-template pose
  (crystal scaffold plus Br placed along the replaced C–H vector) has a
  minimum protein distance of 2.82 Å and passes the dock-mode
  protein-distance, geometry and volume-overlap checks, suggesting a
  template-guided correction could rescue this compound. It is not part of
  the current submission.

## Control redock

The fragment `7HQ` from `5H4I` was redocked into `29HN` with the production
protocol. Across five seeds the crystal pose was reproduced at
**0.34–0.66 Å RMSD**, confirming that the box and search recover a known
fragment binding mode.

## Caveat

The public ligands are not the blinded challenge compounds. Close analogues
can adopt different binding modes, so these comparisons are evidence about
the binding hotspot and protocol behaviour, not per-compound ground truth.

## Files

- `holo_ligands.csv` — 155 active-site crystal ligands with centroids,
  contacts and alignment metrics.
- `predicted_ligands.csv` — 400 predicted poses with centroids and contacts.
- `analog_comparison.csv` — the nine close-analogue comparisons above.
- `analog_ligands/` — those nine crystal ligands transformed into the
  `29HN` frame.
- `data/pdb_holo_ids.txt` — the 294 RCSB entry IDs (full-text search; the
  267-entry liganded subset is documented in `PUBLIC_DATA_AUDIT.md`).
