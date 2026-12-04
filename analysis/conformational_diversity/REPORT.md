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

## Flexible docking with Tyr150 and Asp129

### Setup

- Separate run: `runs/flex_Y150_D129/` (gitignored).
- Flexible residues: `B:TYR150` and `B:ASP129`
  (`--flexres.res B:Y150Y,B:D129D`).
- `--threads 4`, standard recipe, 20 conformations, seed 42.
- **400/400 ligands completed in 51.6 s.**
- The flexible Cβ margin expanded the box from
  22.607 × 21.249 × 28.640 Å to **25.495 × 21.249 × 32.232 Å**.
- The pipeline's automatic dock validation fails closed in flex mode because
  `log.csv` exposes `E_corrected` while REMARK 980 is the binding energy
  (`binding_energy`). The run was therefore launched with `vinardock`
  directly; a valid `dock/status.json` was built from the PDBT energies and
  the pipeline `analyse` stage was run. `scripts/run_flexible_docking.sh`
  reproduces the whole procedure.

### Overall comparison

| Metric | Result |
|---|---:|
| Ligands completed | 400/400 |
| Flex energy better than rigid | 386/400 (96.5%) |
| Median / mean energy change | −0.92 / −0.87 kcal/mol |
| Energy range | −2.29 to +0.53 kcal/mol |
| Pose RMSD, flex vs rigid | median 2.06 Å, mean 3.73 Å, max 20.37 Å |
| Poses shifted >1 / >2 / >3 Å | 260 / 202 / 160 |
| Poses shifted >5 / >10 Å | 132 / 33 |
| Tyr150 side chain moved >1 Å | 241/400 (mean 1.17 Å) |
| Asp129 side chain moved >1 Å | 366/400 (mean 2.70 Å) |
| PoseBusters pass, flex | 396/400 |
| PoseBusters pass, rigid | 399/400 |

The four flex PoseBusters failures are internal steric clashes in
`blind_challenge_118`, `_132`, `_135` and `_194`. Flex fixes the rigid
failure `blind_challenge_098`, but the net physical-validity count is
slightly lower (396 vs 399).

### Focus subset: poses contacting both Tyr150 and Asp129

The strict focus set is the 176 rigid poses with at least three ligand
heavy atoms within 5 Å of both Tyr150 and Asp129 side chains.

| Metric | Result |
|---|---:|
| Focus ligands | 176 |
| Flex energy better | 170/176 |
| Flex energy worse | 6/176 |
| Median energy change | −0.87 kcal/mol |
| Pose RMSD, median / max | 1.59 / 14.35 Å |
| Pose RMSD >1 / >2 / >3 / >5 Å | 114 / 82 / 64 / 50 |
| Tyr150 contacts: increased / unchanged / decreased / lost | 55 / 86 / 22 / 13 |
| Asp129 contacts: increased / unchanged / decreased / lost | 26 / 14 / 48 / 88 |
| PoseBusters pass, flex / rigid | 175/176 / 175/176 |

The pattern is asymmetric: **Tyr150 is a stable anchor**, while **Asp129 is
remodeled**. In the focus subset the flex run reduces Asp129 contacts in
136/176 poses and loses them entirely in 88/176, while Tyr150 contacts are
preserved or increased in 141/176.

The most extreme subset — 12 poses with at least five ligand atoms on each
residue — reinforces this: all 12 improve energetically, but mean Asp129
contact atoms fall from 5.7 to 1.6 and are lost in 8/12, while Tyr150 falls
only from 5.2 to 4.2. The energy gain in these poses is therefore partly
the result of moving Asp129 out of contact.

### Top focus improvements

| Ligand | ΔE (kcal/mol) | Pose RMSD | Tyr150 atoms (rigid→flex) | Asp129 atoms (rigid→flex) | Tyr150 SC RMSD | Asp129 SC RMSD | PoseBusters |
|---|---:|---:|---:|---:|---:|---:|---|
| `blind_challenge_230` | −2.29 | 4.09 Å | 3 → 3 | 4 → 4 | 1.68 Å | 3.07 Å | pass |
| `blind_challenge_176` | −1.86 | 4.54 Å | 3 → 3 | 3 → 2 | 1.62 Å | 3.08 Å | pass |
| `blind_challenge_131` | −1.77 | 1.43 Å | 3 → 5 | 10 → 3 | 1.59 Å | 3.07 Å | pass |
| `blind_challenge_125` | −1.63 | 1.69 Å | 3 → 4 | 3 → 0 | 1.58 Å | 2.99 Å | pass |
| `blind_challenge_133` | −1.60 | 1.13 Å | 3 → 3 | 7 → 3 | 1.69 Å | 3.06 Å | pass |
| `blind_challenge_370` | −1.57 | 0.81 Å | 4 → 3 | 8 → 3 | 0.27 Å | 2.66 Å | pass |
| `blind_challenge_154` | −1.55 | 1.10 Å | 3 → 3 | 8 → 3 | 0.46 Å | 2.98 Å | pass |
| `blind_challenge_263` | −1.53 | 0.44 Å | 5 → 5 | 5 → 5 | 0.64 Å | 1.56 Å | pass |
| `blind_challenge_127` | −1.51 | 10.80 Å | 3 → 3 | 12 → 3 | 1.62 Å | 3.08 Å | pass |
| `blind_challenge_174` | −1.49 | 1.00 Å | 3 → 3 | 10 → 2 | 1.64 Å | 3.07 Å | pass |
| `blind_challenge_246` | −1.49 | 1.52 Å | 3 → 3 | 9 → 4 | 0.32 Å | 2.98 Å | pass |
| `blind_challenge_223` | −1.48 | 1.01 Å | 3 → 3 | 11 → 2 | 1.62 Å | 3.09 Å | pass |

`blind_challenge_118` is the cautionary case in this group: −1.77 kcal/mol,
Tyr150 0 → 3 and Asp129 0 → 10, but the flex pose fails PoseBusters with an
internal steric clash. The energy gain and new contacts are not usable
without fixing the ligand geometry.

The six focus cases where flex is worse should keep the rigid pose:
`blind_challenge_115` (+0.07, 13.55 Å pose shift, both contacts lost),
`_267` (+0.53, 8.53 Å), `_172` (+0.13, 7.02 Å; Asp129 contacts increase but
score worsens), `_391` (+0.52, 7.96 Å), `_284` (+0.29, 8.08 Å) and `_390`
(+0.17, 7.24 Å, both contacts lost).

### `blind_challenge_129`, the three-flexible-residue pose

In the rigid run, `blind_challenge_129` was the only pose contacting three
of the four flexible residues extensively (Trp50, Tyr150, Val154). With
Tyr150/Asp129 flexible it moves by **7.79 Å** and its score improves only
modestly (−7.76 → −8.10, ΔE = −0.34). Tyr150 contacts go 4 → 3 and Asp129
2 → 1; Tyr150 moves 1.67 Å while Asp129 moves only 0.23 Å. This is a case
where the flexible run changes the pose substantially without a large
energetic reward, so the pose remains uncertain.

### Comparison with high-Tanimoto experimental analogues

For the nine public-ligand/challenge pairs with Tanimoto ≥0.52, the common
scaffold was mapped to the experimental pose in the 29HN frame and the
frame-consistent RMSD and 4 Å contact Jaccard were computed.

| Public ligand | PDB | Challenge | Tanimoto | Rigid RMSD | Flex RMSD | Rigid Jaccard | Flex Jaccard |
|---|---|---|---:|---:|---:|---:|---:|
| T6R | 7H1X | `blind_challenge_345` | 0.72 | 2.84 Å | 3.63 Å | 0.89 | 0.89 |
| US7 | 7H1P | `blind_challenge_330` | 0.69 | 4.45 Å | 4.48 Å | 0.29 | 0.38 |
| WKY | 7H23 | `blind_challenge_362` | 0.66 | 10.82 Å | 10.80 Å | 0.00 | 0.00 |
| VWJ | 7H1I | `blind_challenge_042` | 0.65 | **0.26 Å** | **9.86 Å** | **0.80** | **0.06** |
| 7HQ | 5H4I | `blind_challenge_345` | 0.61 | 1.94 Å | 3.22 Å | 0.75 | 0.56 |
| U4C | 7H1N | `blind_challenge_098` | 0.61 | 4.73 Å | 4.55 Å | 0.64 | 0.50 |
| UWD | 7H2O | `blind_challenge_354` | 0.57 | 11.37 Å | 11.45 Å | 0.14 | 0.14 |
| W3S | 7H1T | `blind_challenge_354` | 0.53 | 12.48 Å | 12.55 Å | 0.07 | 0.07 |
| JOV | 7H1J | `blind_challenge_099` | 0.52 | 6.52 Å | 6.33 Å | 0.69 | 0.62 |

The comparison does **not** support flexible docking as a general
improvement:

- `blind_challenge_042` is the strongest rigid analogue match (0.26 Å,
  Jaccard 0.80). Flex docking moves it **9.86 Å** away and the Jaccard
  collapses to 0.06.
- Both analogues of `blind_challenge_345` are worse under flex
  (1.94 → 3.22 Å and 2.84 → 3.63 Å), and the contact overlap falls.
- `blind_challenge_098` improves marginally in RMSD (4.73 → 4.55 Å) but
  loses contact overlap (0.64 → 0.50); `blind_challenge_330` is essentially
  unchanged in RMSD and improves Jaccard; `blind_challenge_099` improves
  slightly in both.
- `blind_challenge_362` and `blind_challenge_354` are unchanged.

The only clear conclusion is that the Vinardo score gain from flexible
docking is **not** a proxy for better agreement with experimental binding
modes. It can rescue a poor pose in a few cases, but it can also destroy a
nearly crystal-perfect pose.

#### SuCOS comparison

The same nine pairs were scored with SuCOS, using the Runs n’ Poses
implementation (`similarity_scoring.py`): 0.5 × pharmacophore feature-map
overlap + 0.5 × (1 − shape protrusion distance). Scores are 0–100.
`sucos_protein` places both ligands in the 29HN frame without ligand
alignment, so it measures pose overlap in the binding site; `aligned`
applies Crippen O3A + shape alignment first and is shown only as a
chemical/shape-compatibility control.

| Public | Challenge | Tanimoto | Rigid RMSD | Flex RMSD | Rigid SuCOS | Flex SuCOS | Rigid aligned | Flex aligned |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| T6R | `blind_challenge_345` | 0.72 | 2.84 Å | 3.63 Å | **39.4** | 33.6 | 82.8 | 90.7 |
| US7 | `blind_challenge_330` | 0.69 | 4.45 Å | 4.48 Å | 7.9 | 8.2 | 83.8 | 83.2 |
| WKY | `blind_challenge_362` | 0.66 | 10.82 Å | 10.80 Å | 0.0 | 0.0 | 78.7 | 78.3 |
| VWJ | `blind_challenge_042` | 0.65 | 0.26 Å | 9.86 Å | **80.7** | **0.0** | 81.4 | 81.2 |
| 7HQ | `blind_challenge_345` | 0.61 | 1.94 Å | 3.22 Å | **41.8** | 30.2 | 88.8 | 87.3 |
| U4C | `blind_challenge_098` | 0.61 | 4.73 Å | 4.55 Å | 29.3 | 26.5 | 49.6 | 49.6 |
| UWD | `blind_challenge_354` | 0.57 | 11.37 Å | 11.45 Å | 0.0 | 0.0 | 82.7 | 83.2 |
| W3S | `blind_challenge_354` | 0.53 | 12.48 Å | 12.55 Å | 0.0 | 0.0 | 85.8 | 86.2 |
| JOV | `blind_challenge_099` | 0.52 | 6.52 Å | 6.33 Å | 44.0 | **52.9** | 56.0 | 58.3 |

SuCOS agrees with the RMSD conclusion:

- `blind_challenge_042` has the best rigid SuCOS (80.7); flex collapses it
  to **0.0**, even though the shape-aligned control remains ~81. The flex
  pose has the right molecular shape but is in the wrong place.
- Both `blind_challenge_345` analogues favour rigid (39.4/41.8 vs 33.6/30.2).
- `blind_challenge_098` slightly favours rigid in SuCOS (29.3 vs 26.5),
  despite the small flex RMSD improvement.
- `blind_challenge_099` is the one case where flex is clearly better in
  SuCOS (52.9 vs 44.0).
- `blind_challenge_330` is a near-tie and both scores are very low (<10);
  `blind_challenge_362` and `blind_challenge_354` are 0.0 for both.

### Flex/rigid hybrid selection

Because flex improves the score consistently but fails PoseBusters for four
ligands and worsens six focus cases, a conservative selection was built:

- use the flex pose when it passes PoseBusters and improves the Vinardo
  score (or when the rigid pose fails PoseBusters but flex passes);
- keep the rigid pose for `blind_challenge_042` and `blind_challenge_345`,
  where the high-Tanimoto experimental analogues show that flex is much
  worse;
- otherwise use the rigid hybrid pose.

`selection/flex_hybrid.json` selects **380 flex poses and 20 rigid poses**.
`submission/flex_hybrid.zip` passes the official validator **400/400** and
PoseBusters **400/400**. The chosen flex poses still change the ligand
position substantially: median 1.70 Å, with 143/380 shifted >3 Å and
115/380 >5 Å. The flex hybrid is therefore an **exploratory alternative**;
the rigid `hybrid.zip` remains the primary submission because there is no
evidence that the large flex pose changes improve experimental agreement.

### Interpretation

- Flexible Tyr150/Asp129 docking consistently lowers the Vinardo score
  (≈0.9 kcal/mol median) but **often changes the ligand pose substantially**:
  median 2.06 Å, 160/400 shifted >3 Å, 33/400 >10 Å.
- The dominant mechanism is **Asp129 remodeling**: it moves by ~2.7 Å on
  average and loses ligand contacts in most of the focus subset. The crystal
  ensemble does show Asp129 rotamer diversity (five rotamers, 70% dominant,
  entropy 1.36 bits), so some of this is plausible induced fit. But the
  systematic loss of Asp129 contacts in the most Asp129-engaged poses means
  part of the score gain may be receptor relaxation rather than a better
  ligand pose.
- **Tyr150 remains a stable anchor**; its contacts are preserved or
  increased in most focus ligands even when its side chain moves ~1.2 Å.
- The high-Tanimoto analogue comparison is the decisive caution: the best
  rigid match (`blind_challenge_042`, 0.26 Å) is moved 9.86 Å away by flex
  docking, and both `blind_challenge_345` analogues get worse. The score
  gain is not a proxy for pose accuracy.
- The flex/rigid hybrid has full physical validity (400/400 PoseBusters)
  and is a useful exploratory archive, but it changes 143/380 chosen poses
  by >3 Å. The rigid `hybrid.zip` remains the primary submission; the flex
  archive should only be used after external validation or a more
  conservative, analogue-anchored rule.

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
- `analysis/flexible_docking/flex_vs_rigid.csv` — all 400 flex/rigid
  energies, pose RMSDs, side-chain movements and Tyr150/Asp129 contacts.
- `analysis/flexible_docking/focus_ligands.csv` — the 176 poses with
  extensive rigid contacts to both Tyr150 and Asp129.
- `analysis/flexible_docking/posebusters_flex.csv` and
  `posebusters_flex_hybrid.csv` — PoseBusters results.
- `analysis/flexible_docking/analog_flex_vs_rigid.csv` — high-Tanimoto
  analogue comparison (rigid/flex RMSD and contact Jaccard).
- `analysis/flexible_docking/analog_sucos.csv` — Runs n’ Poses-style SuCOS
  (protein-frame and shape-aligned) for the same pairs.
- `selection/flex_hybrid.json` — 380 flex / 20 rigid selection;
  `submission/flex_hybrid.zip` is the validated archive (gitignored).
- `structure_summary.csv` — 201 structures with resolution, chain pair,
  alignment RMSD, NS2B closure distance, ligands and cluster labels.
- `pairwise_ca_rmsd.csv` — 201 × 201 pairwise Cα RMSD matrix.
- `per_residue_chain_A.png`, `per_residue_chain_B.png` — backbone and
  side-chain deviation along the sequence (binding-site residues shaded).
- `rotamer_entropy.png` — most rotamer-diverse residues.
- `pairwise_ca_rmsd.png` — pairwise Cα RMSD heatmap.
