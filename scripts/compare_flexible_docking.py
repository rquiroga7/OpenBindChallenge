#!/usr/bin/env python3
"""Compare the flexible Tyr150/Asp129 docking run with the rigid selection.

Reads the rigid hybrid selection and the flexible run under
``runs/flex_Y150_D129``, then writes per-ligand energies, pose RMSDs,
side-chain movements and Tyr150/Asp129 contact counts.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/compare_flexible_docking.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

TARGETS = [("B", 150, "TYR"), ("B", 129, "ASP")]
BACKBONE = {"N", "CA", "C", "O", "OXT"}
CHI_ATOMS = {
    "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
}


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def read_targets(path: Path):
    atoms = {key: {} for key in TARGETS}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A"):
            continue
        key = (line[21], int(line[22:26]), line[17:20].strip())
        if key not in atoms:
            continue
        atom = line[12:16].strip()
        if atom in BACKBONE:
            continue
        atoms[key][atom] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return atoms


def read_ligand(path: Path, smiles: str):
    try:
        mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=False)
        if mol is None:
            return None
        editable = Chem.RWMol(mol)
        for atom in reversed([a.GetIdx() for a in editable.GetAtoms()
                              if a.GetAtomicNum() == 1]):
            editable.RemoveAtom(atom)
        mol = editable.GetMol()
        template = Chem.MolFromSmiles(smiles)
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def contact_counts(ligand_points, receptor_atoms, cutoff):
    result = {}
    for chain, resseq, resname in TARGETS:
        label = f"{resname}{resseq}"
        residue = np.array(list(receptor_atoms[(chain, resseq, resname)].values()))
        if len(residue) == 0 or len(ligand_points) == 0:
            result[label] = {"lig_atoms": 0, "res_atoms": 0, "pairs": 0,
                             "min_dist": float("nan")}
            continue
        distances = np.linalg.norm(
            ligand_points[:, None, :] - residue[None, :, :], axis=2)
        close = distances <= cutoff
        result[label] = {
            "lig_atoms": int(close.any(axis=1).sum()),
            "res_atoms": int(close.any(axis=0).sum()),
            "pairs": int(close.sum()),
            "min_dist": float(distances.min()),
        }
    return result


def parse_ligand_points(path: Path):
    points = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        points.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(points)


def sidechain_metrics(rigid_atoms, flex_atoms, key):
    common = sorted(set(rigid_atoms[key]) & set(flex_atoms[key]))
    if not common:
        return None, None
    diff = np.array([flex_atoms[key][name] - rigid_atoms[key][name]
                     for name in common])
    rmsd = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
    resname = key[2]
    chi = None
    for atoms in CHI_ATOMS.get(resname, [])[:1]:
        if all(name in rigid_atoms[key] and name in flex_atoms[key] for name in atoms):
            a = dihedral(*(rigid_atoms[key][name] for name in atoms))
            b = dihedral(*(flex_atoms[key][name] for name in atoms))
            chi = abs((b - a + 180) % 360 - 180)
    return rmsd, chi


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selection", type=Path, default=Path("selection/hybrid.json"))
    parser.add_argument("--flex_run", type=Path, default=Path("runs/flex_Y150_D129"))
    parser.add_argument("--rigid_receptor", type=Path, default=Path("data/29HN.pdb"))
    parser.add_argument("--challenge_csv", type=Path,
                        default=Path("data/openbind-blind-challenge-1-TEST-BLINDED.csv"))
    parser.add_argument("--out_dir", type=Path,
                        default=Path("analysis/flexible_docking"))
    parser.add_argument("--cutoff", type=float, default=5.0)
    parser.add_argument("--extensive_atoms", type=int, default=3)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    smiles = {row["Molecule_Name"]: row["SMILES"]
              for row in csv.DictReader(args.challenge_csv.open())}
    selection = json.loads(args.selection.read_text())["ligands"]
    flex_status = json.loads((args.flex_run / "dock/status.json").read_text())
    flex_log = {row["Ligand"]: row
                for row in csv.DictReader((args.flex_run / "DOCK/log.csv").open())}
    rigid_atoms = read_targets(args.rigid_receptor)

    rows = []
    for name, entry in sorted(selection.items()):
        rigid_pose = Path(entry["run"]) / "analysis" / f"{name}_ligand.pdb"
        flex_pose = args.flex_run / "analysis" / f"{name}_ligand.pdb"
        flex_receptor = args.flex_run / "analysis" / f"{name}_receptor.pdb"
        if not (rigid_pose.is_file() and flex_pose.is_file() and flex_receptor.is_file()):
            continue
        flex_atoms = read_targets(flex_receptor)
        rigid_points = parse_ligand_points(rigid_pose)
        flex_points = parse_ligand_points(flex_pose)
        rigid_contacts = contact_counts(rigid_points, rigid_atoms, args.cutoff)
        flex_contacts = contact_counts(flex_points, flex_atoms, args.cutoff)

        pose_rmsd = None
        rigid_mol = read_ligand(rigid_pose, smiles[name])
        flex_mol = read_ligand(flex_pose, smiles[name])
        if rigid_mol is not None and flex_mol is not None:
            pose_rmsd = float(rdMolAlign.GetBestRMS(flex_mol, rigid_mol))

        side_rmsd = {}
        side_chi = {}
        for key in TARGETS:
            label = f"{key[2]}{key[1]}"
            rmsd, chi = sidechain_metrics(rigid_atoms, flex_atoms, key)
            side_rmsd[label] = rmsd
            side_chi[label] = chi

        flex_info = flex_status["metrics"]["per_ligand"][name]
        rigid_best = float(entry["energy"])
        flex_best = float(flex_info["best"])
        flex_corrected = float(flex_log[name]["E_corrected"])
        row = {
            "ligand": name,
            "rigid_best": round(rigid_best, 3),
            "flex_binding": round(flex_best, 3),
            "flex_corrected": round(flex_corrected, 3),
            "delta_flex_minus_rigid": round(flex_best - rigid_best, 3),
            "pose_rmsd_flex_vs_rigid": round(pose_rmsd, 3) if pose_rmsd is not None else "",
            "tyr150_sidechain_rmsd": round(side_rmsd["TYR150"], 3)
                if side_rmsd["TYR150"] is not None else "",
            "asp129_sidechain_rmsd": round(side_rmsd["ASP129"], 3)
                if side_rmsd["ASP129"] is not None else "",
            "tyr150_chi1_change": round(side_chi["TYR150"], 1)
                if side_chi["TYR150"] is not None else "",
            "asp129_chi1_change": round(side_chi["ASP129"], 1)
                if side_chi["ASP129"] is not None else "",
        }
        for prefix, contacts in (("rigid", rigid_contacts), ("flex", flex_contacts)):
            for label in ("TYR150", "ASP129"):
                row[f"{prefix}_{label}_lig_atoms"] = contacts[label]["lig_atoms"]
                row[f"{prefix}_{label}_pairs"] = contacts[label]["pairs"]
                row[f"{prefix}_{label}_min_dist"] = round(
                    contacts[label]["min_dist"], 2) if np.isfinite(
                    contacts[label]["min_dist"]) else ""
        row["rigid_extensive_both"] = int(
            rigid_contacts["TYR150"]["lig_atoms"] >= args.extensive_atoms
            and rigid_contacts["ASP129"]["lig_atoms"] >= args.extensive_atoms)
        row["flex_extensive_both"] = int(
            flex_contacts["TYR150"]["lig_atoms"] >= args.extensive_atoms
            and flex_contacts["ASP129"]["lig_atoms"] >= args.extensive_atoms)
        rows.append(row)

    rows.sort(key=lambda r: (-r["rigid_extensive_both"],
                             -(r["rigid_TYR150_lig_atoms"] + r["rigid_ASP129_lig_atoms"]),
                             r["delta_flex_minus_rigid"]))
    out = args.out_dir / "flex_vs_rigid.csv"
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    focus = [r for r in rows if r["rigid_extensive_both"]]
    with (args.out_dir / "focus_ligands.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(focus)

    print(f"ligands compared: {len(rows)}")
    print(f"rigid poses with extensive contacts to both Tyr150 and Asp129: {len(focus)}")
    if rows:
        deltas = np.array([r["delta_flex_minus_rigid"] for r in rows])
        rmsds = np.array([r["pose_rmsd_flex_vs_rigid"] for r in rows
                          if r["pose_rmsd_flex_vs_rigid"] != ""])
        print(f"flex-minus-rigid energy: median {np.median(deltas):.3f}, "
              f"mean {np.mean(deltas):.3f}, better (negative) {int((deltas<0).sum())}/{len(deltas)}")
        print(f"pose RMSD flex vs rigid: median {np.median(rmsds):.2f} Å, "
              f"mean {np.mean(rmsds):.2f} Å, max {np.max(rmsds):.2f} Å")
        print(f"Tyr150 side-chain moved >1 Å in {sum(1 for r in rows if r['tyr150_sidechain_rmsd'] != '' and float(r['tyr150_sidechain_rmsd'])>1)}/{len(rows)}")
        print(f"Asp129 side-chain moved >1 Å in {sum(1 for r in rows if r['asp129_sidechain_rmsd'] != '' and float(r['asp129_sidechain_rmsd'])>1)}/{len(rows)}")
    print(f"\nwrote {out} and {args.out_dir / 'focus_ligands.csv'}")
    print("\nfocus subset (rigid contacts to both, cutoff %.1f Å):" % args.cutoff)
    cols = ["ligand", "rigid_best", "flex_binding", "delta_flex_minus_rigid",
            "pose_rmsd_flex_vs_rigid", "rigid_TYR150_lig_atoms",
            "rigid_ASP129_lig_atoms", "flex_TYR150_lig_atoms",
            "flex_ASP129_lig_atoms", "tyr150_sidechain_rmsd",
            "asp129_sidechain_rmsd"]
    print("  " + " ".join(f"{c:>26s}" for c in cols))
    for row in focus:
        print("  " + " ".join(f"{str(row[c]):>26s}" for c in cols))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
