#!/usr/bin/env python3
"""Evaluate native-frame public redocking: top-1, altloc oracle, sampling ceiling,
and a blind consensus selection."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as rp  # noqa: E402

OUT = ROOT / "analysis/redock_native"


def pose_rmsd(a: dict, b: dict):
    common = sorted(set(a) & set(b))
    if len(common) < 0.7 * max(len(a), len(b)):
        return None
    diff = np.array([a[name] - b[name] for name in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def rmsd(a: dict, b: dict):
    return pose_rmsd(a, b)


def cluster_select(poses, cutoff=1.5):
    """Greedy in-frame RMSD clustering; return the lowest-energy member of the
    largest cluster (ties broken by the cluster's best energy)."""
    order = sorted(poses, key=lambda item: item["energy"])
    clusters = []
    for pose in order:
        placed = False
        for cluster in clusters:
            value = rmsd(pose["atoms"], cluster[0]["atoms"])
            if value is not None and value <= cutoff:
                cluster.append(pose)
                placed = True
                break
        if not placed:
            clusters.append([pose])
    best = max(clusters, key=lambda c: (len(c), -min(p["energy"] for p in c)))
    return min(best, key=lambda p: p["energy"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pad", type=float, default=1.2)
    parser.add_argument("--cutoff", type=float, default=1.5)
    args = parser.parse_args()

    frame = pd.read_csv(OUT / "redock_native_metrics.csv")
    frame = frame[frame.get("error").isna()] if "error" in frame else frame
    rows = []
    for pub, group in frame.groupby("pub"):
        crystal = None
        poses = []
        state_top = []
        for _, entry in group.iterrows():
            tag = f"{entry.pub}_{entry.pdb}_{entry.letter}_pad{args.pad:g}"
            run = OUT / "runs" / tag
            pose_pdbt = run / "DOCK" / f"{pub}.pdbt"
            crystal_pdbt = run / "crystal.pdbt"
            if not pose_pdbt.is_file() or not crystal_pdbt.is_file():
                continue
            if crystal is None:
                models = rp.parse_models(crystal_pdbt)
                if models:
                    crystal = models[0][2]
            for energy, _, atoms in rp.parse_models(pose_pdbt):
                value = rmsd(atoms, crystal) if crystal else None
                if value is not None:
                    poses.append({"energy": energy, "rmsd": value, "atoms": atoms,
                                  "state": f"{entry.pdb}_{entry.letter}"})
            if len(poses):
                state_top.append(min(poses, key=lambda p: p["energy"]))
        if not poses or crystal is None:
            continue
        top1 = min(poses, key=lambda p: p["energy"])
        best_sampled = min(poses, key=lambda p: p["rmsd"])
        best_state = min(state_top, key=lambda p: p["rmsd"]) if state_top else top1
        consensus = cluster_select(poses, args.cutoff)
        rows.append({
            "pub": pub,
            "pdb": group.pdb.iloc[0],
            "states": group.letter.nunique(),
            "heavy_atoms": int(group.heavy_atoms.iloc[0]),
            "n_poses": len(poses),
            "top1_rmsd": top1["rmsd"],
            "top1_aligned_rmsd": rp.kabsch_rmsd(top1["atoms"], crystal),
            "best_state_rmsd": best_state["rmsd"],
            "best_sampled_rmsd": best_sampled["rmsd"],
            "consensus_rmsd": consensus["rmsd"],
            "consensus_cutoff": args.cutoff,
        })
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "redock_native_summary.csv", index=False)

    if not len(result):
        print("no results")
        return 0
    print(f"ligands: {len(result)}")
    for column, label in [
        ("top1_rmsd", "top-1 (global best energy)"),
        ("best_state_rmsd", "best altloc state (oracle)"),
        ("best_sampled_rmsd", "best sampled pose (ceiling)"),
        ("consensus_rmsd", "blind consensus"),
        ("top1_aligned_rmsd", "top-1 ligand-aligned (obrms-style)"),
    ]:
        values = pd.to_numeric(result[column], errors="coerce").dropna()
        print(f"{label:38s} n={len(values):3d} median {values.median():.2f} "
              f"<2A {int((values < 2).sum()):3d}/{len(values)} "
              f"<1.5A {int((values < 1.5).sum()):3d}/{len(values)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
