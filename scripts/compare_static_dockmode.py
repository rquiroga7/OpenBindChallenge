#!/usr/bin/env python3
"""Compare the static 20-seed vinardock run with the 26-10 dockmode run."""
from __future__ import annotations

import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import compare_analog_flex as analog  # noqa: E402
import compare_analog_sucos as sucos  # noqa: E402

TARGETS = [("B", 150, "TYR"), ("B", 129, "ASP")]
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def load(path: Path, smiles: str):
    return analog.load_ligand(path, smiles)[0]


def frame_rmsd(a, b):
    """Minimum direct RMSD over graph isomorphisms (no superposition)."""
    matches = a.GetSubstructMatches(b, uniquify=False, maxMatches=10000)
    if not matches:
        matches = b.GetSubstructMatches(a, uniquify=False, maxMatches=10000)
        a, b = b, a
    if not matches:
        return None
    ac = a.GetConformer()
    bc = b.GetConformer()
    B = np.array([list(bc.GetAtomPosition(i)) for i in range(b.GetNumAtoms())])
    best = None
    for match in matches:
        A = np.array([list(ac.GetAtomPosition(i)) for i in match])
        value = float(np.sqrt(np.mean(np.sum((A - B) ** 2, axis=1))))
        if best is None or value < best:
            best = value
    return best


def receptor_atoms(path: Path):
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        atoms.append(((line[21], int(line[22:26]), line[17:20].strip()),
                      np.array([float(line[30:38]), float(line[38:46]),
                                float(line[46:54])])))
    return atoms


def contacts(ligand_path: Path, receptor):
    points = analog.parse_ligand_points(ligand_path)
    if len(points) == 0:
        return set(), {label: 0 for label in ("TYR150", "ASP129")}
    residue_points = {}
    for key, xyz in receptor:
        residue_points.setdefault(key, []).append(xyz)
    contact_set = set()
    target_counts = {label: 0 for label in ("TYR150", "ASP129")}
    for key, coords in residue_points.items():
        coords = np.array(coords)
        distances = np.linalg.norm(
            points[:, None, :] - coords[None, :, :], axis=2)
        close = distances <= 4.0
        if close.any():
            contact_set.add(f"{key[0]}:{key[2]}{key[1]}")
            label = f"{key[2]}{key[1]}"
            if label in target_counts:
                target_counts[label] = int(close.any(axis=1).sum())
    return contact_set, target_counts


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 1.0


def main() -> int:
    selection = json.loads((ROOT / "selection/hybrid.json").read_text())["ligands"]
    smiles = {row["Molecule_Name"]: row["SMILES"]
              for row in csv.DictReader((ROOT / "data/openbind-blind-challenge-1-TEST-BLINDED.csv").open())}
    dockmode_scores = {row["Ligand"]: float(row["vinardo score (kcal/mol)"])
                       for row in csv.DictReader((ROOT / "runs/vinardock_26_10_dock/DOCK/log.csv").open())}
    import pandas as pd
    static_pb_df = pd.read_csv(ROOT / "submission/posebusters_hybrid.csv", index_col=0)
    dock_pb_df = pd.read_csv(ROOT / "analysis/baselines/vinardock_26_10_dock/posebusters.csv")
    static_bools = [c for c in static_pb_df.columns if static_pb_df[c].dtype == bool]
    dock_bools = [c for c in dock_pb_df.columns if dock_pb_df[c].dtype == bool]
    static_pb = dict(zip(
        [Path(x).stem.replace("_ligand", "") for x in static_pb_df.index],
        static_pb_df[static_bools].all(axis=1)))
    dock_pb = dict(zip(
        [Path(x).stem for x in dock_pb_df["file"]],
        dock_pb_df[dock_bools].all(axis=1)))
    receptor = receptor_atoms(ROOT / "runs/zika_v1_std_s42/analysis/blind_challenge_001_receptor.pdb")

    rows = []
    for name, entry in sorted(selection.items()):
        static_path = Path(entry["run"]) / "analysis" / f"{name}_ligand.pdb"
        dock_path = ROOT / "runs/vinardock_26_10_dock/poses" / f"{name}.pdb"
        if not (static_path.is_file() and dock_path.is_file()):
            continue
        static_mol = load(static_path, smiles[name])
        dock_mol = load(dock_path, smiles[name])
        rmsd = frame_rmsd(static_mol, dock_mol) if static_mol is not None and dock_mol is not None else None
        static_contacts, static_targets = contacts(static_path, receptor)
        dock_contacts, dock_targets = contacts(dock_path, receptor)
        rows.append({
            "ligand": name,
            "static_energy": float(entry["energy"]),
            "dockmode_energy": dockmode_scores.get(name, ""),
            "delta_dockmode_minus_static": round(dockmode_scores.get(name, np.nan) - entry["energy"], 3)
                if name in dockmode_scores else "",
            "pose_rmsd_static_vs_dockmode": round(rmsd, 2) if rmsd is not None else "",
            "contact_jaccard": round(jaccard(static_contacts, dock_contacts), 2),
            "static_contacts": len(static_contacts),
            "dockmode_contacts": len(dock_contacts),
            "static_TYR150_atoms": static_targets["TYR150"],
            "dockmode_TYR150_atoms": dock_targets["TYR150"],
            "static_ASP129_atoms": static_targets["ASP129"],
            "dockmode_ASP129_atoms": dock_targets["ASP129"],
            "static_pb": int(static_pb.get(name, False)),
            "dockmode_pb": int(dock_pb.get(name, False)),
        })
    out = ROOT / "analysis/baselines/static_vs_dockmode.csv"
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    rmsds = np.array([r["pose_rmsd_static_vs_dockmode"] for r in rows])
    deltas = np.array([r["delta_dockmode_minus_static"] for r in rows])
    jac = np.array([r["contact_jaccard"] for r in rows])
    print(f"ligands: {len(rows)}")
    print(f"pose RMSD static vs dockmode: median {np.median(rmsds):.2f}, "
          f"mean {np.mean(rmsds):.2f}, max {np.max(rmsds):.2f}")
    for t in (0.5, 1, 2, 3, 5):
        print(f"  >{t} Å: {(rmsds > t).sum()}/{len(rmsds)}")
    print(f"energy delta dockmode-static: median {np.median(deltas):.2f}, "
          f"mean {np.mean(deltas):.2f}, better { (deltas < 0).sum()}/{len(deltas)}")
    print(f"contact Jaccard: median {np.median(jac):.2f}, "
          f"min {np.min(jac):.2f}")
    print("PoseBusters: static %d/%d, dockmode %d/%d" % (
        sum(r["static_pb"] for r in rows), len(rows),
        sum(r["dockmode_pb"] for r in rows), len(rows)))
    print("\nTop 15 pose differences:")
    for r in sorted(rows, key=lambda x: -x["pose_rmsd_static_vs_dockmode"])[:15]:
        print("  %-22s RMSD %5.2f  dE %6.2f  Jaccard %.2f  PB %d/%d" % (
            r["ligand"], r["pose_rmsd_static_vs_dockmode"],
            r["delta_dockmode_minus_static"], r["contact_jaccard"],
            r["static_pb"], r["dockmode_pb"]))

    # Experimental analogue comparison
    pairs = list(csv.DictReader((ROOT / "analysis/pdb_holo/analog_comparison.csv").open()))
    analog_rows = []
    for pair in pairs:
        public = pair["public"]
        challenge = pair["challenge"]
        pdb = pair["pdb"]
        crystals = glob.glob(str(ROOT / f"analysis/pdb_holo/analog_ligands/{pdb}_{public}_*.pdb"))
        if not crystals:
            continue
        crystal_path = Path(crystals[0])
        static_path = Path(selection[challenge]["run"]) / "analysis" / f"{challenge}_ligand.pdb"
        dock_path = ROOT / "runs/vinardock_26_10_dock/poses" / f"{challenge}.pdb"
        static_rmsd, _ = analog.rmsd_to_crystal(
            static_path, smiles[challenge], crystal_path, pair["public_smiles"])
        dock_rmsd, _ = analog.rmsd_to_crystal(
            dock_path, smiles[challenge], crystal_path, pair["public_smiles"])
        crystal_mol = sucos.load_ligand(crystal_path, pair["public_smiles"])
        static_mol = sucos.load_ligand(static_path, smiles[challenge])
        dock_mol = sucos.load_ligand(dock_path, smiles[challenge])
        static_sucos = sucos.sucos_components(crystal_mol, static_mol)[0] if crystal_mol and static_mol else None
        dock_sucos = sucos.sucos_components(crystal_mol, dock_mol)[0] if crystal_mol and dock_mol else None
        analog_rows.append({
            "public": public, "pdb": pdb, "challenge": challenge,
            "tanimoto": float(pair["tanimoto"]),
            "static_rmsd": round(static_rmsd, 2) if static_rmsd is not None else "",
            "dockmode_rmsd": round(dock_rmsd, 2) if dock_rmsd is not None else "",
            "static_sucos": round(100 * static_sucos, 1) if static_sucos is not None else "",
            "dockmode_sucos": round(100 * dock_sucos, 1) if dock_sucos is not None else "",
        })
    analog_out = ROOT / "analysis/baselines/static_vs_dockmode_analogs.csv"
    with analog_out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(analog_rows[0]))
        writer.writeheader()
        writer.writerows(analog_rows)
    print("\nTanimoto analogues:")
    print("  public challenge             Tan  static_RMSD dock_RMSD  static_SuCOS dock_SuCOS")
    for r in analog_rows:
        print("  %-6s %-22s %.2f  %10s %8s  %11s %9s" % (
            r["public"], r["challenge"], r["tanimoto"],
            r["static_rmsd"], r["dockmode_rmsd"],
            r["static_sucos"], r["dockmode_sucos"]))
    print(f"\nwrote {out} and {analog_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
