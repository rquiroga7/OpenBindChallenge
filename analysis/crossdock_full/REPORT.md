# Public re-docking vs cross-docking — full active-site set (155 ligands)

## Headline

On the same **155 unique non-boron active-site public ligands**:

- **Re-docking** into each ligand's own source holo receptor: **84/155 (54%) <2 Å**.
- **Cross-docking** into the 29HN/medoid ensemble: **41/155 (26%) <2 Å** for
  single 29HN_A, rising to **84/155 (54%)** for the per-ligand receptor oracle.

The ensemble can match the correct-receptor result only when the right receptor
is chosen per ligand; no blind selection rule gets there.

## Definitions

- **Re-docking**: the ligand is docked into the experimental holo receptor it
  came from (native crystal frame). This measures the docking protocol and
  scoring function when the binding-site conformation is correct.
- **Cross-docking**: the ligand is docked into the 22-state receptor ensemble
  (29HN altlocs A/B + eight medoid holo states with their altlocs), in the 29HN
  frame. This is the realistic blind-challenge setting: the exact holo receptor
  is not available.

## Dataset and metric

- 294 public PDB entries; 247 unique ligands from deposited coordinates.
- **155 unique non-boron ligands within 12 Å of the 29HN pocket** — the
  active-site public benchmark (the old table used 76).
- Pose metric: Open Babel **`obrms` default** — symmetry-corrected, **no
  alignment**. Aligned RMSD (`obrms -m`) is deliberately not reported.
- Cross-docking used the production-style box, seed 42, `--exhaustiveness dock`;
  155/155 ligand PDBTs validated, 22 receptors × 155 ligands completed.

## Re-docking (source holo receptor)

Matched 155-ligand subset of the full 244-ligand re-docking run:

| Selection | Median | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| Top-1 (best energy) | 1.81 | **84/155 (54%)** | 67/155 (43%) |
| Best sampled pose (ceiling) | 1.42 | **121/155 (78%)** | 88/155 (57%) |

Full 244-ligand context: top-1 128/244 (52%), best-sampled 188/244 (77%).

## Cross-docking (22-state ensemble)

| Selection | Median | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| Single 29HN_A | 4.07 | **41/155 (26%)** | 35/155 (23%) |
| Single 29HN_B | 4.32 | **40/155 (26%)** | 35/155 (23%) |
| Best docking energy | 6.85 | **35/155 (23%)** | 29/155 (19%) |
| Largest pose cluster | 3.91 | **48/155 (31%)** | 41/155 (26%) |
| Oracle (best receptor per ligand) | 1.59 | **84/155 (54%)** | 73/155 (47%) |

### Old 76-ligand table for comparison

| Selection | Median | <2 Å | <1.5 Å |
|---|---:|---:|---:|
| Single 29HN_A | 5.49 | 13/76 (17%) | 10/76 (13%) |
| Single 29HN_B | 6.65 | 10/76 (13%) | 8/76 (11%) |
| Best docking energy | 8.83 | 13/76 (17%) | 8/76 (11%) |
| Largest pose cluster | 4.62 | 16/76 (21%) | 12/76 (16%) |
| Oracle | 2.22 | 37/76 (49%) | 29/76 (38%) |

The larger set raises the single-receptor rate (17% → 26%) and the cluster
rate (21% → 31%), while the oracle stays similar (49% → 54%).

## What the ensemble buys — and what it does not

- **The correct receptor matters.** Re-docking 84/155 vs single 29HN_A 41/155:
  using the wrong holo structure loses **43 successes**.
- **The ensemble can recover them, but only with the oracle.** The 22-receptor
  oracle is 84/155 — exactly the re-docking top-1 rate. The best blind selector
  (largest cluster) reaches 48/155; best energy is the worst (35/155).
- **The 29HN reference is rarely the best receptor.** It is the oracle for only
  **14/155** ligands. The most frequent oracle receptors are `7HOO_A` (17),
  `5H6V_A` (17), `6KK5_A` (16), `9QSP_A` (11), `7HOO_D` (10), `7IAS_A` (10).
  This is why the ensemble matters: the apo/reference state is not
  representative of the ligand-bound pocket.
- **Energy does not identify the right receptor.** Best-energy selection picks
  `7HOO_A/B` for 66/155 ligands but succeeds for only 35/155.
- **The ensemble is not a full substitute for the correct holo state.** The
  cross-docking oracle (84/155) is well below the re-docking sampling ceiling
  (121/155): for 37 ligands the correct source receptor samples the crystal
  mode but none of the 22 ensemble receptors does. That is a receptor-state
  coverage limit, not a selection limit.

## Interpretation

1. Re-docking probes the protocol; cross-docking probes the realistic blind
   setting. The gap between 84/155 and 41/155 is the penalty for not having the
   exact holo receptor.
2. The ensemble oracle shows that the public holo states contain the right
   pocket conformation for 84/155 ligands, but selecting it blindly is unsolved.
   Best energy actively misleads; largest-cluster consensus is better but still
   far from the oracle.
3. To close the gap, the next step is a **learned receptor/pose selector**
   trained on the 155-ligand cross-docking matrix (or analogue/template-guided
   selection for compounds with a close public analogue), not more docking
   seeds.

## Files

- `analysis/crossdock_full/ligands.csv` — the 155 active-site ligands and their
  29HN-frame references.
- `analysis/crossdock_full/crossdock_full_metrics.csv` — per-ligand RMSDs for
  single 29HN_A/B, best energy, largest cluster and oracle.
- `analysis/crossdock_full/crystal_redock/` — clean 29HN-frame crystal
  references used for the RMSD.
- `analysis/crossdock_full/runs/` — 22-receptor docking output (not tracked).
- `scripts/prepare_crossdock_full_ligands.py`,
  `scripts/build_crossdock_references.py`,
  `scripts/run_crossdock_full.py`,
  `scripts/evaluate_crossdock_full.py`.
