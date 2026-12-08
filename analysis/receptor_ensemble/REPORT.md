# Receptor-ensemble cross-docking vs single-receptor docking

## Ensemble construction

We clustered the 201 well-aligned Zika holo structures on the side-chain atoms
of the flexible pocket residues:

- B:TRP50, B:LYS54, B:ASP129, B:TYR150, B:VAL154, B:ASN158, B:SER160.

Each structure was superposed on `29HN` and mapped to the 29HN chain/residue
numbering.  Hierarchical clustering (average linkage) on the pocket-side-chain
distance matrix gave the main states:

| Cluster | Size | Medoid |
|---|---:|---|
| 1 | 39 | 7IAS |
| 2 | 2 | 6KK5 |
| 3 | 1 | 7H2R |
| 4 | 1 | 9QSP |
| 5 | 23 | 7ZYS |
| 6 | 133 | 7HOO |
| 7 | 1 | 7H26 |
| 8 | 1 | 5H6V |

The medoids plus clean `29HN` were prepared as receptor PDB/PDBT files and
used for cross-docking with `vinardock-26-10-4 --exhaustiveness dock`.

## Inputs

- **Public ligands**: 155 active-site ligands from 142 PDB entries.  The new
  binary asserts on boron atom types, so the 79 boron-containing ligands
  (A1B/A1J/JQI) were excluded, leaving **76** dockable public ligands.
- **Challenge analogues**: the 7 unique compounds used by the 9 high-Tanimoto
  pairs (`042`, `098`, `099`, `330`, `345`, `354`, `362`).
- **Poses**: each ligand docked on `29HN_clean` and the 8 medoids, one
  `--exhaustiveness dock` run each, seed 42.

## Public-ligand cross-docking (76 ligands)

Direct atom-name RMSD to the experimental crystal pose (the same prepared
molecule, so no superposition and no symmetry ambiguity):

| Selection | Median RMSD | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| Single `29HN_clean` | 5.49 Å | 13/76 | 10/76 |
| Ensemble, lowest docking energy | 6.79 Å | 6/76 | 5/76 |
| Ensemble, largest pose cluster | 7.06 Å | 9/76 | 8/76 |
| Ensemble oracle (best receptor per ligand) | 3.59 Å | 22/76 | 19/76 |

**The ensemble contains better receptors, but both selection rules are worse
than the single receptor.**  The oracle is the upper bound if the correct
receptor could be chosen without the crystal pose.

## The 9 high-Tanimoto analogue pairs

Frame-consistent scaffold RMSD to the experimental analogue:

| Public | Challenge | Tan | Single | Best energy | Consensus | Oracle | SuCOS-selected |
|---|---|---|---:|---:|---:|---:|---:|
| T6R | `blind_challenge_345` | 0.72 | 2.85 Å | 4.07 Å | 2.77 Å | 2.77 Å (5H6V) | 4.07 Å (7HOO) |
| US7 | `blind_challenge_330` | 0.69 | 4.47 Å | 4.59 Å | 2.46 Å | 2.27 Å (7HOO) | 2.27 Å |
| WKY | `blind_challenge_362` | 0.66 | 10.81 Å | 11.36 Å | 11.36 Å | 4.69 Å (7H26) | 4.69 Å |
| VWJ | `blind_challenge_042` | 0.65 | 4.30 Å | 4.07 Å | 9.04 Å | 0.55 Å (7ZYS) | **0.55 Å** |
| 7HQ | `blind_challenge_345` | 0.61 | 1.95 Å | 3.16 Å | 1.88 Å | 1.88 Å (5H6V) | **1.88 Å** |
| U4C | `blind_challenge_098` | 0.61 | 4.73 Å | 10.70 Å | 10.70 Å | 4.57 Å (5H6V) | 4.70 Å |
| UWD | `blind_challenge_354` | 0.57 | 11.35 Å | 11.63 Å | 3.58 Å | 3.44 Å (7IAS) | 3.58 Å |
| W3S | `blind_challenge_354` | 0.53 | 12.46 Å | 12.74 Å | 3.22 Å | 3.12 Å (9QSP) | 3.22 Å |
| JOV | `blind_challenge_099` | 0.52 | 6.57 Å | 5.66 Å | 5.70 Å | 5.50 Å (7IAS) | 5.50 Å |

Success rates (<2 Å):

| Method | <2 Å |
|---|---:|
| Single `29HN_clean` | 1/9 |
| Ensemble lowest energy | 0/9 |
| Ensemble consensus | 1/9 |
| Ensemble oracle | 2/9 |
| SuCOS to closest public analogue | 2/9 |

## What this means

1. **Protein flexibility is not the main bottleneck.**  The ensemble does
   contain the right pocket for many ligands, but the global backbone and
   most side chains are highly conserved.  The gains come from a few pocket
   side-chain states, not from a large conformational transition.

2. **Lowest-energy selection is wrong.**  In the public cross-docking it is
   worse than the single receptor (6/76 vs 13/76 <2 Å).  For `042` it picks
   a 4.07 Å pose while the correct 7ZYS pose (0.55 Å) has a slightly worse
   score.  The proposed "dock on several receptors and take the most negative
   energy" rule should be abandoned.

3. **Consensus/contact selection is also insufficient.**  The largest pose
   cluster is 9/76 on the public set.  Contact-fingerprint selection picks
   the oracle for several analogues but misses `042`.

4. **SuCOS to the closest public analogue is the best selection signal
   tested.**  It picks the correct 7ZYS pose for `042` (0.55 Å, SuCOS 68.1)
   and the 5H6V pose for `7HQ/345` (1.88 Å).  It is near-oracle for `330`,
   `362`, `098`, `354` and `099`.  It fails for `T6R/345`, where the
   higher-SuCOS 7HOO pose (4.07 Å) beats the lower-SuCOS 5H6V pose (2.77 Å).

5. **Public analogue coverage is the limiting factor.**  Against the current
   47 public chemical components, only **10/400** challenge compounds have
   maximum Tanimoto ≥0.5, 24/400 ≥0.4, and the median maximum is 0.23.
   SuCOS/template selection can only help a small fraction of the challenge
   set unless the public ligand set is expanded.

6. **Source-receptor docking is not enough.**  Docking each challenge
   compound on the receptor of its closest public analogue gave 0/9 <2 Å;
   the ligand differs too much from the public template for the receptor
   alone to recover the pose.

## Suggested next steps

1. **Expand the public PDB ligand set.**  Extract all non-water, non-ion
   ligands from all 267 Zika NS2B–NS3 entries (not just the 155 active-site
   6–45-heavy-atom subset).  The top entry used ~264 unique ligands; our 47
   components are too narrow for broad series/template selection.
2. **Build a selection model from the 76 public cross-docking results.**
   Features available without the crystal pose: docking score, cluster
   support, contact fingerprint, SuCOS to the closest public analogue,
   pocket-side-chain similarity, PoseBusters, ligand size/rotors.  Validate
   leave-one-out.  The oracle gap (22/76 vs 13/76) is the target.
3. **Apply the ensemble to all 400** and select with the learned rule; fall
   back to the static 20-seed pose for compounds with no close public
   analogue.  Build and validate a candidate submission.
4. **Treat altloc states as separate receptors.**  The old production
   receptor (both altloc copies) gave `042` 0.27 Å, while clean 29HN altloc A
   gave 4.30 Å.  Altloc B of TRP50 (or another pocket state) may be the
   correct state; build 29HN altloc A and B as separate receptors rather than
   duplicating atoms in one file.
5. **Boron handling.**  The new binary cannot parse B atom types.  For public
   cross-docking, either use the old static vinardock or exclude those
   ligands; the challenge compounds themselves do not contain boron.

## Files

- `analysis/receptor_ensemble/clusters.csv` — pocket-side-chain clustering.
- `analysis/receptor_ensemble/ensemble.json` / `receptors/` — medoid
  receptor PDB/PDBT files.
- `analysis/receptor_ensemble/public_ligand_map_supported.csv` — 76
  dockable public ligands.
- `analysis/receptor_ensemble/public_crossdock_metrics.csv` — single,
  best-energy, consensus and oracle per public ligand.
- `analysis/receptor_ensemble/challenge_analog_metrics.csv` — the 9 pairs
  with single, best-energy, consensus, oracle and source-receptor values.
- `analysis/receptor_ensemble/sucos_selection_analogs.csv` — SuCOS-based
  selection for the 9 pairs.
- `analysis/receptor_ensemble/contact_selection_analogs.csv` — contact-based
  selection for the 9 pairs.
