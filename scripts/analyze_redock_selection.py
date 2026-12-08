#!/usr/bin/env python3
"""Test blind pose-selection rules on the native-frame public redocking set.

Each sampled pose gets physical features (energy, distance to the known pocket
centre, receptor contacts) and the rule's success rate is measured against the
crystal pose.  The pocket centre is the crystal-ligand centroid, which is also
the autobox centre; in a real blind run it is the holo-pocket/analogue centre.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as rp  # noqa: E402

OUT = ROOT / "analysis/redock_native"


def receptor_points(pdb: str, letter: str):
    path = OUT / "receptors" / f"{pdb}_{letter}.pdb"
    points = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[76:78].strip().upper() != "H":
            points.append([float(line[30:38]), float(line[38:46]),
                           float(line[46:54])])
    return np.array(points)


def centroid(atoms):
    return np.array(list(atoms.values())).mean(0)


def features(atoms, receptor, centre, energy):
    xyz = np.array(list(atoms.values()))
    distances = np.linalg.norm(xyz[:, None, :] - receptor[None, :, :], axis=2)
    contacts = int((distances.min(0) <= 4.0).sum())
    return {
        "energy": energy,
        "centroid_distance": float(np.linalg.norm(centroid(atoms) - centre)),
        "contacts": contacts,
        "contacts_per_heavy": contacts / max(len(atoms), 1),
        "min_receptor_distance": float(distances.min()),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pad", type=float, default=1.2)
    args = parser.parse_args()

    mapping = pd.read_csv(ROOT / "analysis/receptor_ensemble/public_ligand_map_supported.csv")
    mapping = mapping[mapping.supported == True]
    metrics = pd.read_csv(OUT / "redock_native_metrics.csv")
    metrics = metrics[metrics.get("error").isna()] if "error" in metrics else metrics

    rows = []
    for pub, group in metrics.groupby("pub"):
        source = mapping[mapping.public_id == pub].iloc[0]
        receptor_cache = {}
        poses = []
        centre = None
        crystal = None
        for _, entry in group.iterrows():
            tag = f"{pub}_{entry.pdb}_{entry.letter}_pad{args.pad:g}"
            run = OUT / "runs" / tag
            pose_pdbt = run / "DOCK" / f"{pub}.pdbt"
            crystal_pdbt = run / "crystal.pdbt"
            if not pose_pdbt.is_file() or not crystal_pdbt.is_file():
                continue
            if crystal is None:
                models = rp.parse_models(crystal_pdbt)
                if not models:
                    continue
                crystal = models[0][2]
                centre = centroid(crystal)
            key = (entry.pdb, entry.letter)
            if key not in receptor_cache:
                receptor_cache[key] = receptor_points(*key)
            receptor = receptor_cache[key]
            for energy, _, atoms in rp.parse_models(pose_pdbt):
                rmsd, _ = rp.in_frame_rmsd(atoms, crystal)
                if rmsd is None:
                    continue
                item = {"pub": pub, "state": f"{entry.pdb}_{entry.letter}",
                        "rmsd": rmsd, "heavy_atoms": len(atoms)}
                item.update(features(atoms, receptor, centre, energy))
                poses.append(item)
        if not poses:
            continue
        rows.extend(poses)
    data = pd.DataFrame(rows)
    if not len(data):
        print("no poses")
        return 0
    data.to_csv(OUT / "redock_native_pose_features.csv", index=False)

    def success(selected):
        values = selected.rmsd
        return int((values < 2).sum()), len(values)

    results = {}

    def rule(name, frame):
        if not len(frame):
            return
        results[name] = success(frame)

    rule("top energy", data.loc[data.groupby("pub").energy.idxmin()])
    rule("closest to pocket centre",
         data.loc[data.groupby("pub").centroid_distance.idxmin()])
    rule("most receptor contacts", data.loc[data.groupby("pub").contacts.idxmax()])
    rule("most contacts per heavy atom",
         data.loc[data.groupby("pub").contacts_per_heavy.idxmax()])
    for limit in (1.0, 2.0, 3.0, 4.0):
        subset = data[data.centroid_distance <= limit]
        rule(f"lowest energy within {limit:.0f} A of centre",
             subset.loc[subset.groupby("pub").energy.idxmin()])
    # rank-sum of energy and centroid distance
    data["energy_rank"] = data.groupby("pub").energy.rank(method="first")
    data["centre_rank"] = data.groupby("pub").centroid_distance.rank(method="first")
    data["contact_rank"] = data.groupby("pub").contacts.rank(ascending=False, method="first")
    data["rank_sum"] = data.energy_rank + data.centre_rank
    rule("energy+centre rank sum", data.loc[data.groupby("pub").rank_sum.idxmin()])
    data["rank_sum3"] = data.energy_rank + data.centre_rank + data.contact_rank
    rule("energy+centre+contact rank sum",
         data.loc[data.groupby("pub").rank_sum3.idxmin()])
    rule("best sampled (ceiling)",
         data.loc[data.groupby("pub").rmsd.idxmin()])

    print(f"poses: {len(data)}  ligands: {data.pub.nunique()}")
    for name, (hits, total) in results.items():
        print(f"{name:44s} <2A {hits:3d}/{total} ({100*hits/total:.0f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
