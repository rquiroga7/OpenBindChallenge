#!/usr/bin/env python3
"""Prepare public-ligand and challenge PDBT inputs for cross-docking."""
from __future__ import annotations

import csv
import glob
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
OUT = ROOT / "analysis/receptor_ensemble"
PUBLIC_OUT = OUT / "public/ligands"
CHALLENGE_OUT = OUT / "challenge/ligands"
REC_OUT = OUT / "receptors"


def centroid(path: Path):
    points = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            points.append([float(line[30:38]), float(line[38:46]),
                           float(line[46:54])])
    return np.array(points).mean(0) if points else None


def prepare_pdbt(source: Path, dest: Path):
    result = subprocess.run(
        [str(OBABEL), str(source), "-O", str(dest), "-p7.4"],
        capture_output=True, text=True)
    if result.returncode != 0 or not dest.is_file():
        return False, result.stderr.strip()[:200]
    text = dest.read_text(errors="replace")
    if "TORSDOF" not in text or "ATOM" not in text:
        return False, "missing TORSDOF/ATOM"
    return True, ""


def main() -> int:
    for path in (PUBLIC_OUT, CHALLENGE_OUT, REC_OUT):
        path.mkdir(parents=True, exist_ok=True)

    holo = pd.read_csv(ROOT / "analysis/pdb_holo/holo_ligands.csv")
    files = list((ROOT / "analysis/pdb_holo/ligands").glob("*.pdb"))
    mapping = []
    used = set()
    for index, row in holo.iterrows():
        candidates = []
        for path in files:
            if path.name.startswith(f"{row['pdb']}_{row['ligand']}_"):
                candidates.append(path)
        if not candidates:
            continue
        target = np.array([row["centroid_x"], row["centroid_y"], row["centroid_z"]])
        path = min(candidates, key=lambda p: np.linalg.norm(centroid(p) - target)
                   if centroid(p) is not None else 1e9)
        public_id = f"pub_{index:03d}"
        dest = PUBLIC_OUT / f"{public_id}.pdbt"
        ok, error = prepare_pdbt(path, dest)
        mapping.append({
            "public_id": public_id,
            "source_pdb": row["pdb"],
            "ligand": row["ligand"],
            "ligand_name": row["ligand_name"],
            "crystal_pose": str(path.relative_to(ROOT)),
            "heavy_atoms": row["heavy_atoms"],
            "prepared": int(ok),
            "error": error,
        })
        used.add(path)

    with (OUT / "public_ligand_map.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(mapping[0]))
        writer.writeheader()
        writer.writerows(mapping)
    prepared = sum(row["prepared"] for row in mapping)
    print(f"public ligands: {len(mapping)} rows, {prepared} prepared")

    challenge_names = [
        "blind_challenge_042", "blind_challenge_098", "blind_challenge_099",
        "blind_challenge_330", "blind_challenge_345", "blind_challenge_354",
        "blind_challenge_362",
    ]
    for name in challenge_names:
        source = ROOT / "runs/zika_v1_std_s42/prep/ligands" / f"{name}.pdbt"
        if source.is_file():
            shutil.copyfile(source, CHALLENGE_OUT / f"{name}.pdbt")

    # clean 29HN receptor
    clean = ROOT / "data/29HN_clean.pdb"
    pdbt = REC_OUT / "29HN_clean.pdbt"
    if not pdbt.is_file():
        subprocess.run([str(OBABEL), str(clean), "-O", str(pdbt), "-xr", "-xc"],
                       check=True, capture_output=True)
    # ensemble medoids from the k=8 clustering
    ensemble_src = Path("/tmp/opencode/ens_k8/receptors")
    medoids = []
    for path in sorted(ensemble_src.glob("*.pdbt")):
        shutil.copyfile(path, REC_OUT / path.name)
        medoids.append(path.stem)
    print("receptors:", ", ".join(["29HN_clean"] + medoids))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
