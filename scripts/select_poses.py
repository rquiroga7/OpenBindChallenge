#!/usr/bin/env python3
"""Select one pose per ligand from an ensemble of vinardock runs.

Vinardock's PSO is stochastic: independent seeds land in different local
minima (median pairwise pose RMSD ~2.5 A on the 400-ligand set), so a
single run is not converged.  This script reads pose 1 from each run's
``analysis/<ligand>_ligand.pdb`` and picks a consensus pose:

1. cluster the per-run poses by direct heavy-atom RMSD (all runs share the
   receptor frame and the same prepared atom order, so no superposition is
   needed);
2. take the largest cluster (ties broken by the cluster's best energy);
3. within that cluster take the lowest-energy pose.

``--method global_min`` simply takes the lowest-energy pose across all runs.
``--method hybrid`` trusts the consensus when the largest cluster has at least
``--min-cluster`` seeds, and otherwise trusts the global minimum.

Usage:
    .tools/validate-venv/bin/python scripts/select_poses.py \
        --runs runs/zika_v1_std_s* --out selection_consensus.json
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np


def read_ligand_heavy(path: Path) -> np.ndarray:
    coords = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if not coords:
        raise ValueError(f"{path}: no heavy atoms")
    return np.asarray(coords, dtype=float)


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    if a.shape != b.shape:
        raise ValueError(f"pose atom mismatch: {a.shape} vs {b.shape}")
    return float(math.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def cluster(poses, cutoff: float):
    """Greedy RMSD clustering, lowest-energy pose first. Returns list of clusters."""
    clusters = []
    for pose in sorted(poses, key=lambda p: p["energy"]):
        placed = False
        for members in clusters:
            if rmsd(pose["coords"], members[0]["coords"]) < cutoff:
                members.append(pose)
                placed = True
                break
        if not placed:
            clusters.append([pose])
    return clusters


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs", nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cutoff", type=float, default=2.0,
                        help="RMSD clustering cutoff in Angstrom (default 2.0)")
    parser.add_argument("--method", choices=["consensus", "global_min", "hybrid"],
                        default="consensus")
    parser.add_argument("--min-cluster", type=int, default=8,
                        help="hybrid: use consensus when the largest cluster has "
                             "at least this many seeds (default 8)")
    args = parser.parse_args()

    runs = []
    for pattern in args.runs:
        runs.extend(sorted(glob.glob(pattern)))
    runs = [Path(r) for r in runs if (Path(r) / "dock" / "status.json").is_file()]
    if not runs:
        raise SystemExit("no completed runs")
    print(f"using {len(runs)} runs: {', '.join(r.name for r in runs)}")

    per_run = {}
    ligands = None
    for run in runs:
        status = json.loads((run / "dock" / "status.json").read_text())
        entries = status["metrics"]["per_ligand"]
        names = set(entries)
        ligands = names if ligands is None else (ligands & names)
        per_run[run] = entries
    ligands = sorted(ligands or [])
    print(f"common ligands: {len(ligands)}")

    selection = {}
    stats = {"n_clusters": [], "cluster_sizes": [], "energy_penalty": []}
    for name in ligands:
        poses = []
        for run in runs:
            info = per_run[run].get(name)
            if not info or info.get("status") == "failed":
                continue
            ligand_pdb = run / "analysis" / f"{name}_ligand.pdb"
            if not ligand_pdb.is_file():
                continue
            poses.append({
                "run": str(run),
                "energy": float(info["best"]),
                "coords": read_ligand_heavy(ligand_pdb),
            })
        if not poses:
            continue
        global_min = min(poses, key=lambda p: p["energy"])
        clusters = cluster(poses, args.cutoff)
        # largest cluster; tie-break by its best energy
        largest = max(clusters, key=lambda c: (len(c), -min(p["energy"] for p in c)))
        consensus = min(largest, key=lambda p: p["energy"])
        if args.method == "global_min":
            chosen = global_min
        elif args.method == "hybrid":
            chosen = consensus if len(largest) >= args.min_cluster else global_min
        else:
            chosen = consensus
        selection[name] = {
            "run": chosen["run"],
            "energy": chosen["energy"],
            "cluster_size": len(largest),
            "n_clusters": len(clusters),
            "global_min_run": global_min["run"],
            "global_min_energy": global_min["energy"],
            "energy_penalty": chosen["energy"] - global_min["energy"],
        }
        stats["n_clusters"].append(len(clusters))
        stats["cluster_sizes"].append(len(largest))
        stats["energy_penalty"].append(selection[name]["energy_penalty"])

    out = {
        "method": args.method,
        "cutoff": args.cutoff,
        "min_cluster": args.min_cluster if args.method == "hybrid" else None,
        "n_runs": len(runs),
        "runs": [str(r) for r in runs],
        "ligands": selection,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(f"wrote {args.out} for {len(selection)} ligands")
    print(f"clusters per ligand: median {np.median(stats['n_clusters']):.1f}")
    print(f"largest cluster size: median {np.median(stats['cluster_sizes']):.1f} "
          f"of {len(runs)}")
    print(f"energy penalty vs global min: median {np.median(stats['energy_penalty']):.2f} "
          f"kcal/mol, mean {np.mean(stats['energy_penalty']):.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
