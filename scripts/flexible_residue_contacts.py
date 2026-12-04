#!/usr/bin/env python3
"""Rank docked poses by contacts to the flexible pocket residues.

Targets: B:TRP50, B:TYR150, B:VAL154 and B:ASN158.  For each selected pose
we count, for each residue side chain, how many ligand heavy atoms are
within 4 Å, how many residue atoms are contacted and how many atom pairs
are within 4 Å.  A residue is "extensively" contacted when at least three
ligand heavy atoms are within 4 Å.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/flexible_residue_contacts.py
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

TARGETS = [("B", 50, "TRP"), ("B", 150, "TYR"), ("B", 154, "VAL"),
           ("B", 158, "ASN")]
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def parse_receptor(path: Path):
    target_atoms = {key: [] for key in TARGETS}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A", "B"):
            continue
        key = (line[21], int(line[22:26]), line[17:20].strip())
        if key not in target_atoms:
            continue
        atom = line[12:16].strip()
        if atom in BACKBONE:
            continue
        target_atoms[key].append(np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        ))
    return {key: np.array(value) for key, value in target_atoms.items() if value}


def parse_ligand(path: Path):
    points = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        element = line[76:78].strip().upper()
        if element == "H":
            continue
        points.append(np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        ))
    return np.array(points)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selection", type=Path,
                        default=Path("selection/hybrid.json"))
    parser.add_argument("--receptor", type=Path, default=Path("data/29HN.pdb"))
    parser.add_argument("--challenge_csv", type=Path,
                        default=Path("data/openbind-blind-challenge-1-TEST-BLINDED.csv"))
    parser.add_argument("--out", type=Path,
                        default=Path("analysis/conformational_diversity/flexible_residue_contacts.csv"))
    parser.add_argument("--top", type=int, default=25)
    parser.add_argument("--cutoff", type=float, default=4.0)
    parser.add_argument("--extensive-atoms", type=int, default=3)
    args = parser.parse_args()

    receptor_atoms = parse_receptor(args.receptor)
    smiles = {
        row["Molecule_Name"]: row["SMILES"]
        for row in csv.DictReader(args.challenge_csv.open())
    }
    selection = json.loads(args.selection.read_text())["ligands"]

    rows = []
    for ligand, entry in sorted(selection.items()):
        pose_path = Path(entry["run"]) / "analysis" / f"{ligand}_ligand.pdb"
        if not pose_path.is_file():
            continue
        points = parse_ligand(pose_path)
        if len(points) == 0:
            continue
        row = {
            "ligand": ligand,
            "smiles": smiles.get(ligand, ""),
            "run": entry["run"],
            "energy": entry.get("energy"),
            "n_ligand_atoms": len(points),
        }
        total_pairs = 0
        total_lig_atoms = 0
        extensive = 0
        contacted = 0
        for chain, resseq, resname in TARGETS:
            label = f"{resname}{resseq}"
            residue = receptor_atoms[(chain, resseq, resname)]
            distances = np.linalg.norm(
                points[:, None, :] - residue[None, :, :], axis=2)
            close = distances <= args.cutoff
            lig_atoms = int(close.any(axis=1).sum())
            res_atoms = int(close.any(axis=0).sum())
            pairs = int(close.sum())
            min_dist = float(distances.min())
            row[f"{label}_lig_atoms"] = lig_atoms
            row[f"{label}_res_atoms"] = res_atoms
            row[f"{label}_pairs"] = pairs
            row[f"{label}_min_dist"] = round(min_dist, 2)
            total_pairs += pairs
            total_lig_atoms += lig_atoms
            if lig_atoms > 0:
                contacted += 1
            if lig_atoms >= args.extensive_atoms:
                extensive += 1
        row["targets_contacted"] = contacted
        row["targets_extensive"] = extensive
        row["total_contact_pairs"] = total_pairs
        row["total_ligand_atoms"] = total_lig_atoms
        rows.append(row)

    if not rows:
        raise SystemExit("no poses found")

    rows.sort(key=lambda r: (-r["targets_extensive"], -r["total_ligand_atoms"],
                             -r["total_contact_pairs"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    n = len(rows)
    print(f"poses analysed: {n}")
    for chain, resseq, resname in TARGETS:
        label = f"{resname}{resseq}"
        any_contact = sum(1 for r in rows if r[f"{label}_lig_atoms"] > 0)
        extensive = sum(1 for r in rows if r[f"{label}_lig_atoms"] >= args.extensive_atoms)
        print(f"  {label}: any contact {any_contact}/{n} "
              f"({100*any_contact/n:.1f}%), extensive {extensive}/{n} "
              f"({100*extensive/n:.1f}%)")

    distribution = {}
    for r in rows:
        distribution[r["targets_extensive"]] = distribution.get(
            r["targets_extensive"], 0) + 1
    print("extensively contacted targets per pose:",
          dict(sorted(distribution.items())))

    print(f"\ntop {args.top} poses:")
    header = ["ligand", "targets_extensive", "targets_contacted",
              "total_contact_pairs", "total_ligand_atoms"]
    header += [f"{resname}{resseq}_lig_atoms" for _, resseq, resname in TARGETS]
    print("  " + " ".join(f"{h:>12s}" for h in header))
    for row in rows[: args.top]:
        print("  " + " ".join(f"{str(row[h]):>12s}" for h in header))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
