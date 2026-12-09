#!/usr/bin/env python3
"""Evaluate 29HN-ensemble cross-docking of the 155 active-site public ligands.

Reports the same selection rules as the original 76-ligand table:
single 29HN_A, single 29HN_B, best energy, largest pose cluster, oracle.
The pose metric is Open Babel ``obrms`` default (symmetry-corrected, no
alignment).  The same 155 ligands are also summarized from the source-receptor
re-docking run for a matched comparison.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as base  # noqa: E402

OUT = ROOT / "analysis/crossdock_full"
RUNS = OUT / "runs"
OBRMS = Path("/tmp/opencode/obrms")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
ENV = dict(os.environ, LD_LIBRARY_PATH="/usr/local/lib:/usr/lib/x86_64-linux-gnu")
ENSEMBLE = ROOT / "analysis/receptor_ensemble/altloc_receptors/altloc_ensemble.json"


def receptors():
    data = json.loads(ENSEMBLE.read_text())
    return [Path(item["pdbt_path"]).stem for item in data]


def heavy(path: Path):
    result = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip().upper() != "H":
            result[line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def direct_name_rmsd(a, b):
    common = sorted(set(a) & set(b))
    if len(common) < 0.7 * max(len(a), len(b)):
        return None
    diff = np.array([a[name] - b[name] for name in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def obrms_value(crystal: Path, pose: Path):
    def run(reference: Path, test: Path):
        result = subprocess.run([str(OBRMS), str(reference), str(test)],
                                capture_output=True, text=True, env=ENV)
        for line in result.stdout.splitlines():
            if line.startswith("RMSD"):
                try:
                    value = float(line.rsplit(None, 1)[-1])
                except ValueError:
                    return None
                return value if value != float("inf") else None
        return None

    value = run(crystal, pose)
    if value is None:
        clean = pose.with_suffix(".clean.pdb")
        subprocess.run([str(OBABEL), "-ipdb", str(pose), "-O", str(clean), "-d"],
                       capture_output=True)
        if clean.is_file():
            value = run(crystal, clean)
    return value


def scores(receptor: str):
    path = RUNS / receptor / "DOCK/log.csv"
    if not path.is_file():
        return {}
    with path.open() as stream:
        return {row["Ligand"]: float(row["vinardo score (kcal/mol)"])
                for row in csv.DictReader(stream)}


def cluster_select(poses, cutoff=2.0):
    order = sorted(poses, key=lambda item: item["energy"])
    clusters = []
    for pose in order:
        placed = False
        for cluster in clusters:
            value = direct_name_rmsd(pose["atoms"], cluster[0]["atoms"])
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
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    ligands = pd.read_csv(OUT / "ligands.csv")
    recs = receptors()
    score_map = {receptor: scores(receptor) for receptor in recs}

    # RMSD of every available pose to the 29HN-frame crystal
    tasks = []
    for _, row in ligands.iterrows():
        crystal = OUT / "crystal_redock" / f"{row.pub}.pdb"
        if not crystal.is_file():
            crystal = ROOT / row.crystal_pdb
        for receptor in recs:
            pose = RUNS / receptor / "poses" / f"{row.pub}.pdb"
            if pose.is_file() and crystal.is_file():
                tasks.append((row.pub, receptor, crystal, pose))
    print(f"computing obrms for {len(tasks)} poses")
    values = {}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(obrms_value, crystal, pose): (pub, receptor)
                   for pub, receptor, crystal, pose in tasks}
        for future, key in futures.items():
            values[key] = future.result()

    rows = []
    for _, row in ligands.iterrows():
        pub = row.pub
        poses = []
        for receptor in recs:
            pose = RUNS / receptor / "poses" / f"{pub}.pdb"
            if not pose.is_file():
                continue
            atoms = heavy(pose)
            energy = score_map[receptor].get(pub)
            if energy is None:
                continue
            poses.append({"receptor": receptor, "atoms": atoms, "energy": energy})
        if not poses:
            continue
        rmsd = {p["receptor"]: values.get((pub, p["receptor"])) for p in poses}
        available = {p["receptor"]: p for p in poses if rmsd.get(p["receptor"]) is not None}
        if not available:
            continue
        single_a = rmsd.get("29HN_A")
        single_b = rmsd.get("29HN_B")
        best_energy_receptor = min(available, key=lambda r: available[r]["energy"])
        cluster = cluster_select(list(available.values()))
        oracle_receptor = min(available, key=lambda r: rmsd[r])
        rows.append({
            "pub": pub, "pdb": row.pdb, "resname": row.resname,
            "heavy_atoms": int(row.heavy_atoms),
            "single_29HN_A": single_a,
            "single_29HN_B": single_b,
            "best_energy_rmsd": rmsd[best_energy_receptor],
            "best_energy_receptor": best_energy_receptor,
            "cluster_rmsd": rmsd[cluster["receptor"]],
            "cluster_receptor": cluster["receptor"],
            "oracle_rmsd": rmsd[oracle_receptor],
            "oracle_receptor": oracle_receptor,
            "n_receptors": len(available),
        })
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "crossdock_full_metrics.csv", index=False)

    print(f"\nligands evaluated: {len(result)}")
    for column, label in [
        ("single_29HN_A", "Single 29HN_A"),
        ("single_29HN_B", "Single 29HN_B"),
        ("best_energy_rmsd", "Best docking energy"),
        ("cluster_rmsd", "Largest pose cluster"),
        ("oracle_rmsd", "Oracle (best receptor)"),
    ]:
        values = pd.to_numeric(result[column], errors="coerce").dropna()
        print(f"{label:24s} median {values.median():5.2f}  "
              f"<2A {int((values < 2).sum()):3d}/{len(values)}  "
              f"<1.5A {int((values < 1.5).sum()):3d}/{len(values)}")

    # matched re-docking subset
    redock = pd.read_csv(ROOT / "analysis/redock_full/redock_full_metrics.csv")
    redock = redock[redock.pub.isin(result.pub)]
    print(f"\nmatched re-docking (source receptor, {len(redock)} ligands):")
    for column, label in [("obrms_inframe", "Top-1 in-frame"),
                          ("name_best_sampled", "Best sampled")]:
        values = pd.to_numeric(redock[column], errors="coerce").dropna()
        print(f"{label:24s} median {values.median():5.2f}  "
              f"<2A {int((values < 2).sum()):3d}/{len(values)}  "
              f"<1.5A {int((values < 1.5).sum()):3d}/{len(values)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
