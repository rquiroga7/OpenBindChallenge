# Conformational diversity of Zika NS2B–NS3 structures in the PDB

Backbone and side-chain comparison of the public Zika NS2B–NS3 protease structures, using `29HN` as the reference frame.

## Method

- Source: the 267 RCSB entries from the holo-structure search
  (`data/pdb_holo_ids.txt`).
- One chain pair per entry was selected by matching residue names and
  numbers to `29HN` chains A/B. Entries with fewer than 150 shared Cα or a
  global Cα RMSD above 3 Å were excluded, leaving **201 closed-conformation
  structures**.
- Each structure was superposed on `29HN` using both chains. For every
  reference residue we computed:
  - Cα deviation after the global superposition;
  - side-chain heavy-atom RMSD after the global superposition;
  - side-chain heavy-atom RMSD after a local N–Cα–C superposition
    (removes backbone variation and isolates the side-chain conformation);
  - χ1/χ2 angles, circular mean/std, nearest-staggered rotamer state,
    dominant-rotamer fraction and Shannon entropy;
  - binding-site flag from the crystallographic ligand contacts
    (`analysis/pdb_holo/holo_ligands.csv`).
- Pairwise Cα RMSDs between all structures were clustered hierarchically.

## Dataset

| Property | Range / value |
|---|---|
| Structures | 201 (one chain pair each) |
| Reference residues | 194 (chains A + B) |
| Resolution | 1.20–2.76 Å (median 1.70 Å) |
| Global Cα RMSD to 29HN | 0.16–1.10 Å (median 0.26 Å) |
| NS2B-tip ↔ catalytic-triad distance | 12.71–13.43 Å (std 0.10 Å) |

All 201 structures are in the closed conformation. The NS2B-tip distance
varies by only 0.7 Å across the set; no open/super-open state is present.
A few entries with different numbering/constructs (`5LC0`, `7HP3`, `8RS6`,
`9WA5`) were excluded from the per-residue comparison.

## Backbone diversity

- Per-residue Cα RMSD: **mean 0.25 Å, median 0.20 Å, max 1.42 Å** (a few
  individual outliers reach 5–9 Å at disordered termini).
- The core is very rigid: 0.10–0.20 Å for most of the NS3 domain.
- The most variable backbone regions are the N-terminus of NS3
  (B:17–33), the NS2B N-terminal segment (A:50, A:64), and the loop around
  B:157–160:

| Residue | Mean Cα RMSD | Max |
|---|---:|---:|
| B:GLU17 | 1.42 Å | 9.62 Å |
| B:LEU30 | 1.17 Å | 7.64 Å |
| B:LEU31 | 1.05 Å | 5.66 Å |
| B:ARG29 | 1.00 Å | 5.94 Å |
| A:ASP50 | 0.80 Å | 2.41 Å |
| B:ASN158 | 0.79 Å | 2.39 Å |
| B:THR18 | 0.77 Å | 4.48 Å |
| A:ASP64 | 0.76 Å | 1.94 Å |
| B:GLY159 | 0.70 Å | 1.78 Å |
| B:GLY32 | 0.67 Å | 3.34 Å |

Backbone clustering (average linkage on pairwise Cα RMSD):

| Threshold | Clusters |
|---|---|
| 0.5 Å | 163 / 20 / 15 / 2 / 1 |
| 1.0 Å | 181 / 20 |

The 20-structure cluster at 1.0 Å is the `7IAQ`–`7IB5`, `9RGA/9RGF/9RGG`
and `7VXX` series (alignment 0.90–1.10 Å, closure 12.71–12.94 Å). It is a
consistent crystal-form/construct shift of about 1 Å, not a distinct
open/closed state. The 15-structure 0.5 Å subcluster (`8A15`, `7ZTM`,
`7ZV4`, `7ZQF`, `7ZVV`, etc.) differs by 0.35–0.88 Å.

## Side-chain diversity

Across 168 residues with side-chain data:

- Side-chain RMSD (local superposition): **mean 0.50 Å, median 0.22 Å,
  max 3.80 Å**.
- 108/168 residues are below 0.3 Å; 26/168 exceed 1 Å.
- Rotamer entropy: median **0.11 bits**, max 2.26 bits. 76/155 residues
  have entropy <0.1 bits; 13/155 exceed 1 bit.
- 100/155 residues have a dominant rotamer fraction above 0.95.

The most variable side chains are mostly surface lysines, arginines and
glutamates:

| Residue | Side-chain local RMSD | Rotamer entropy |
|---|---:|---:|
| B:LYS169 | 3.80 Å | 0.85 |
| A:ASP50 | 2.80 Å | 1.94 |
| B:ASN158 | 2.64 Å | 2.26 |
| B:LYS157 | 2.62 Å | 1.97 |
| A:GLU66 | 2.34 Å | 0.75 |
| B:LYS142 | 2.17 Å | 0.73 |
| B:ARG29 | 2.16 Å | 1.11 |
| B:GLU62 | 2.13 Å | 0.99 |
| A:LYS63 | 1.93 Å | 1.05 |
| B:THR19 | 1.89 Å | 0.89 |

## Binding site

The 51 binding-site residues are, on average, slightly more rigid than the
rest of the protein:

| Set | Side-chain local RMSD (median / mean) | Rotamer entropy (median / mean) |
|---|---:|---:|
| Binding site (n=44) | 0.20 / 0.38 Å | 0.11 / 0.30 bits |
| Non-binding (n=124) | 0.23 / 0.54 Å | 0.11 / 0.32 bits |

The catalytic triad and the S1 residues are essentially invariant:

| Residue | Side-chain local RMSD | Rotamers | Entropy |
|---|---:|---:|---:|
| B:HIS51 | 0.18 Å | 1 | 0.00 |
| B:ASP75 | 0.14 Å | 1 | 0.05 |
| B:SER135 | 0.17 Å | 1 | 0.05 |
| B:TYR161 | 0.45 Å | 1 | 0.00 |
| B:TYR130 | 0.40 Å | 2 (98% dominant) | 0.14 |
| B:ASN152 | 0.14 Å | 1 | 0.00 |
| B:ALA132 | 0.05 Å | – | – |
| A:ASP83 | 0.37 Å | 3 (97% dominant) | 0.24 |
| B:PRO131 | 0.14 Å | 3 (93% dominant) | 0.43 |

The flexible side chains in/near the pocket are:

| Residue | Side-chain local RMSD | Rotamer entropy | Ligand-contact frequency |
|---|---:|---:|---:|
| B:ASN158 | 2.64 Å | 2.26 | 0.01 |
| B:VAL154 | 1.54 Å | 0.95 | 0.06 |
| B:TYR150 | 1.39 Å | 0.75 | 0.68 |
| B:TRP50 | 0.92 Å | 0.75 | 0.01 |
| B:ASP129 | 0.73 Å | 1.36 | 0.51 |
| B:SER160 | 0.72 Å | 1.09 | 0.04 |
| B:LYS54 | 0.71 Å | 0.80 | 0.02 |

## Implications for the docking setup

- The **rigid-receptor approximation is well supported** for the catalytic
  core and the S1 subsite: the triad and the main contact residues are
  essentially single-conformer across 201 structures.
- The pocket is not perfectly rigid. `B:ASP129`, `B:TYR150`, `B:ASN158`,
  `B:VAL154`, `B:SER160`, `B:LYS54` and `B:TRP50` sample multiple rotamers
  and/or move by 0.7–2.6 Å. Ligands that contact these residues may benefit
  from flexible side-chain docking or multiple receptor conformations.
- Backbone diversity is small among the closed holo structures (≤1.1 Å
  global, two subclusters). The dramatic NS2B open/super-open transition is
  not represented in this ligand-bound set; it would dominate a comparison
  that included apo/open structures.

## Docked poses contacting the flexible residues

The 400 hybrid-selection poses were tested for side-chain contacts to
`B:TRP50`, `B:TYR150`, `B:VAL154` and `B:ASN158`. A residue is counted as
contacted when at least one ligand heavy atom is within the cutoff;
"extensive" means at least three ligand heavy atoms within the cutoff.
Both altloc A and B side-chain conformers were included for TRP50 and
ASN158. Results are in `flexible_residue_contacts.csv` (4 Å) and
`flexible_residue_contacts_5A.csv` (5 Å).

### Summary

| Target | Any contact, 4 Å | Extensive, 4 Å | Any contact, 5 Å | Extensive, 5 Å |
|---|---:|---:|---:|---:|
| B:TRP50 | 22/400 (5.5%) | 5/400 (1.2%) | 36/400 (9.0%) | 18/400 (4.5%) |
| B:TYR150 | 296/400 (74.0%) | 27/400 (6.8%) | 360/400 (90.0%) | 284/400 (71.0%) |
| B:VAL154 | 13/400 (3.2%) | 0/400 (0.0%) | 28/400 (7.0%) | 16/400 (4.0%) |
| B:ASN158 | 0/400 (0.0%) | 0/400 (0.0%) | 3/400 (0.8%) | 0/400 (0.0%) |

Number of flexible residues extensively contacted per pose:

| Cutoff | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 4 Å | 368 | 32 | 0 | 0 | 0 |
| 5 Å | 92 | 299 | 8 | 1 | 0 |

No pose contacts all four flexible residues extensively. At 5 Å one pose
contacts three; eight poses contact two.

### Strongest candidates at 5 Å

| Ligand | Energy | Extensive targets | TRP50 atoms | TYR150 atoms | VAL154 atoms | ASN158 atoms | Total pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| `blind_challenge_129` | −7.76 | **3** | 5 | 4 | 4 | 0 | 35 |
| `blind_challenge_299` | −7.13 | 2 | 6 | 3 | 0 | 0 | 29 |
| `blind_challenge_308` | −6.74 | 2 | 5 | 3 | 0 | 0 | 25 |
| `blind_challenge_067` | −6.17 | 2 | 0 | 3 | 4 | 0 | 23 |
| `blind_challenge_293` | −6.30 | 2 | 0 | 3 | 4 | 0 | 22 |
| `blind_challenge_158` | −6.91 | 2 | 4 | 3 | 0 | 0 | 18 |
| `blind_challenge_294` | −6.35 | 2 | 3 | 3 | 0 | 0 | 20 |
| `blind_challenge_251` | −6.49 | 2 | 3 | 3 | 0 | 0 | 15 |
| `blind_challenge_192` | −7.40 | 2 | 0 | 3 | 3 | 0 | 13 |
| `blind_challenge_354` | −5.35 | 1 | **7** | 0 | 0 | 0 | 27 |
| `blind_challenge_173` | −7.81 | 1 | 5 | 2 | 0 | 0 | 21 |
| `blind_challenge_138` | −7.04 | 1 | 0 | 2 | **5** | 0 | 12 |

At the stricter 4 Å cutoff the leaders are `blind_challenge_157`
(TYR150, 5 atoms), `blind_challenge_299` and `_308` (TRP50, 4 atoms;
TYR150, 1), `blind_challenge_163/164/265/311` (TYR150, 4), and
`blind_challenge_354` (TRP50, 4). No pose has two extensive 4 Å contacts.

### Interpretation

- **`blind_challenge_129` is the clearest case for flexible docking.** It
  is the only pose that extensively contacts three of the four flexible
  residues (TRP50, TYR150 and VAL154) at 5 Å, with 13 ligand atoms and 35
  contact pairs. It was also one of the four PoseBusters-adjusted poses,
  so its binding mode is already less certain than the consensus.
- **TRP50-specific cases:** `blind_challenge_354` makes the most extensive
  TRP50 contact (7 atoms, 27 pairs), followed by `_299` (6), `_129`/`_308`/
  `_173` (5). These are the poses most likely to benefit from a flexible
  TRP50 side chain.
- **VAL154-specific cases:** `blind_challenge_138` (5 atoms), `_067` and
  `_293` (4 atoms), and `_192` (3). All also contact TYR150, but only the
  VAL154 contact is extensive at 5 Å.
- **TYR150 is the dominant flexible contact.** 90% of poses are within
  5 Å and 71% are extensive; it is also a major crystallographic contact
  (68% of the 155 crystal ligands). Flexible TYR150 would affect many
  ligands, but it is already the main anchor of the predicted poses.
- **ASN158 does not contact any selected pose at 4 Å** and only three poses
  come within 5 Å. It is a peripheral flexible residue (1% crystal-ligand
  contact frequency), so flexible ASN158 is unlikely to change these
  poses.

### Suggested flexible-docking shortlist

Priority order for a flexible side-chain run covering TRP50/TYR150/VAL154:

1. `blind_challenge_129` (all three)
2. `blind_challenge_299`, `blind_challenge_308`, `blind_challenge_158`,
   `blind_challenge_294`, `blind_challenge_251` (TRP50 + TYR150)
3. `blind_challenge_067`, `blind_challenge_293`, `blind_challenge_192`
   (TYR150 + VAL154)
4. `blind_challenge_354` (TRP50 only, but the most extensive single
   contact), `blind_challenge_138` (VAL154 only)

`B:ASP129` is another flexible pocket residue (51% crystal-ligand contact
frequency) and is contacted by many poses; although it was not in the
requested list, adding it to the flexible set would cover the remaining
major side-chain degree of freedom in the pocket.

## Caveats

- All 201 structures are ligand-bound closed conformations. The excluded
  open/alternate-construct entries would add larger backbone differences.
- Rotamer states use nearest-staggered χ1/χ2 assignment, not a full
  Dunbrack rotamer library. Entropy values are descriptive, not
  probabilities from a rotamer library.
- Residues with missing atoms or low observation counts are flagged
  (`low_coverage` in the CSV); their RMSD/entropy values are less reliable.
- Side-chain RMSD compares atoms by PDB atom name; residues with different
  naming or missing atoms contribute only their common atoms.

## Files

- `per_residue_diversity.csv` — 194 residues with Cα RMSD, side-chain RMSD,
  χ angles, rotamer entropy, contact frequency and binding-site flag.
- `flexible_residue_contacts.csv` — per-pose contacts to TRP50/TYR150/
  VAL154/ASN158 at 4 Å.
- `flexible_residue_contacts_5A.csv` — same at 5 Å.
- `structure_summary.csv` — 201 structures with resolution, chain pair,
  alignment RMSD, NS2B closure distance, ligands and cluster labels.
- `pairwise_ca_rmsd.csv` — 201 × 201 pairwise Cα RMSD matrix.
- `per_residue_chain_A.png`, `per_residue_chain_B.png` — backbone and
  side-chain deviation along the sequence (binding-site residues shaded).
- `rotamer_entropy.png` — most rotamer-diverse residues.
- `pairwise_ca_rmsd.png` — pairwise Cα RMSD heatmap.
