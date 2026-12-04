#!/usr/bin/env python3
"""Compare rigid, flexible and flex/rigid hybrid poses to experimental analogues.

For each high-Tanimoto public-ligand/challenge pair in
``analysis/pdb_holo/analog_comparison.csv``, the common scaffold is mapped
and the RMSD to the experimental pose is computed in the 29HN frame, along
with the Jaccard overlap of the 4 Å contact-residue sets.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/compare_analog_flex.py
"""
from __future__ import annotations

import csv
import glob
import json
import math
import re
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdFMCS
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

BACKBONE = {"N", "CA", "C", "O", "OXT"}
CONTACT_RE = re.compile(r"([A-Za-z0-9]):([A-Z]{3})(-?\d+)")
CUTOFF = 4.0


def load_ligand(path: Path, smiles: str):
    mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=False)
    if mol is None:
        return None, None
    editable = Chem.RWMol(mol)
    for atom in reversed([a.GetIdx() for a in editable.GetAtoms()
                          if a.GetAtomicNum() == 1]):
        editable.RemoveAtom(atom)
    mol = editable.GetMol()
    template = Chem.MolFromSmiles(smiles)
    mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    Chem.SanitizeMol(mol)
    return mol, template


def pair_rmsd(pairs, pred, crystal):
    pc = pred.GetConformer()
    cc = crystal.GetConformer()
    # pairs are (crystal_index, prediction_index)
    C = np.array([list(cc.GetAtomPosition(i)) for i, _ in pairs])
    P = np.array([list(pc.GetAtomPosition(j)) for _, j in pairs])
    return float(np.sqrt(np.mean(np.sum((P - C) ** 2, axis=1)))), len(pairs)


def rmsd_to_crystal(pred_path, pred_smiles, crystal_path, crystal_smiles):
    pred, pred_template = load_ligand(pred_path, pred_smiles)
    crystal, crystal_template = load_ligand(crystal_path, crystal_smiles)
    if pred is None or crystal is None:
        return None, 0
    best = None
    if crystal.GetNumAtoms() <= pred.GetNumAtoms():
        for match in pred.GetSubstructMatches(crystal_template, uniquify=False,
                                              maxMatches=10000):
            candidate = pair_rmsd(
                [(i, match[i]) for i in range(crystal.GetNumAtoms())], pred, crystal)
            if best is None or candidate[0] < best[0]:
                best = candidate
    if pred.GetNumAtoms() <= crystal.GetNumAtoms():
        for match in crystal.GetSubstructMatches(pred_template, uniquify=False,
                                                 maxMatches=10000):
            candidate = pair_rmsd(
                [(match[i], i) for i in range(pred.GetNumAtoms())], pred, crystal)
            if best is None or candidate[0] < best[0]:
                best = candidate
    if best is not None:
        return best
    # fall back to MCS with the first query match in each molecule
    mcs = rdFMCS.FindMCS([pred_template, crystal_template], timeout=10)
    query = Chem.MolFromSmarts(mcs.smartsString)
    if query is None:
        return None, 0
    a = pred.GetSubstructMatch(query)
    b = crystal.GetSubstructMatch(query)
    if not a or not b:
        return None, 0
    return pair_rmsd(list(zip(b, a)), pred, crystal)


def parse_ligand_points(path: Path):
    points = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        points.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(points)


def receptor_atoms(path: Path):
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        atoms.append(((line[21], int(line[22:26]), line[17:20].strip()),
                      np.array([float(line[30:38]), float(line[38:46]),
                                float(line[46:54])])))
    return atoms


def contact_set(ligand_path: Path, receptor_path: Path):
    points = parse_ligand_points(ligand_path)
    atoms = receptor_atoms(receptor_path)
    if len(points) == 0 or not atoms:
        return set()
    residue_points = {}
    for key, xyz in atoms:
        residue_points.setdefault(key, []).append(xyz)
    result = set()
    for key, coords in residue_points.items():
        coords = np.array(coords)
        distances = np.linalg.norm(points[:, None, :] - coords[None, :, :], axis=2)
        if distances.min() <= CUTOFF:
            result.add(f"{key[0]}:{key[2]}{key[1]}")
    return result


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def main() -> int:
    pairs = list(csv.DictReader(open("analysis/pdb_holo/analog_comparison.csv")))
    holo = list(csv.DictReader(open("analysis/pdb_holo/holo_ligands.csv")))
    challenge_smiles = {row["Molecule_Name"]: row["SMILES"]
                        for row in csv.DictReader(open(
                            "data/openbind-blind-challenge-1-TEST-BLINDED.csv"))}
    rigid_sel = json.loads(open("selection/hybrid.json").read())["ligands"]
    flex_sel = json.loads(open("selection/flex_hybrid.json").read())["ligands"]
    flex_status = json.loads(open("runs/flex_Y150_D129/dock/status.json").read())
    rigid_receptor = Path("runs/zika_v1_std_s42/analysis/blind_challenge_001_receptor.pdb")

    rows = []
    for pair in pairs:
        public = pair["public"]
        challenge = pair["challenge"]
        pdb = pair["pdb"]
        tanimoto = float(pair["tanimoto"])
        crystal_candidates = glob.glob(f"analysis/pdb_holo/analog_ligands/{pdb}_{public}_*.pdb")
        if not crystal_candidates:
            continue
        crystal_path = Path(crystal_candidates[0])
        # pick the holo row for this PDB/ligand with the smallest pocket distance
        matching = [r for r in holo if r["pdb"] == pdb and r["ligand"] == public]
        if not matching:
            continue
        holo_row = min(matching, key=lambda r: float(r["centroid_dist_pocket"]))
        crystal_contacts = {f"{m[0]}:{m[1]}{m[2]}"
                            for m in CONTACT_RE.findall(holo_row.get("contacts", "") or "")}

        rigid_run = Path(rigid_sel[challenge]["run"])
        flex_run = Path("runs/flex_Y150_D129")
        hybrid_run = Path(flex_sel[challenge]["run"])
        sources = {
            "rigid": rigid_run,
            "flex": flex_run,
            "hybrid": hybrid_run,
        }
        row = {
            "public": public,
            "pdb": pdb,
            "challenge": challenge,
            "tanimoto": tanimoto,
            "crystal_contacts": len(crystal_contacts),
            "rigid_extensive_both": "",
        }
        for label, run in sources.items():
            lig = run / "analysis" / f"{challenge}_ligand.pdb"
            rec = run / "analysis" / f"{challenge}_receptor.pdb"
            if not lig.is_file():
                continue
            rmsd, mapped = rmsd_to_crystal(
                lig, challenge_smiles[challenge], crystal_path, pair["public_smiles"])
            contacts = contact_set(lig, rec)
            row[f"{label}_rmsd"] = round(rmsd, 2) if rmsd is not None else ""
            row[f"{label}_mapped"] = mapped
            row[f"{label}_jaccard"] = round(jaccard(crystal_contacts, contacts), 2)
            row[f"{label}_contacts"] = len(contacts)
            if label == "rigid":
                row["hybrid_source"] = "rigid" if run == rigid_run else "flex"
        # add rigid contact counts to Tyr150/Asp129 for context
        compare = Path("analysis/flexible_docking/flex_vs_rigid.csv")
        if compare.is_file():
            for r in csv.DictReader(compare.open()):
                if r["ligand"] == challenge:
                    row["rigid_TYR150_atoms"] = r["rigid_TYR150_lig_atoms"]
                    row["rigid_ASP129_atoms"] = r["rigid_ASP129_lig_atoms"]
                    row["rigid_extensive_both"] = r["rigid_extensive_both"]
                    break
        row["hybrid_source"] = "flex" if flex_sel[challenge]["run"].endswith("flex_Y150_D129") else "rigid"
        rows.append(row)

    rows.sort(key=lambda r: -r["tanimoto"])
    out = Path("analysis/flexible_docking/analog_flex_vs_rigid.csv")
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    cols = ["public", "pdb", "challenge", "tanimoto", "rigid_rmsd", "flex_rmsd",
            "hybrid_rmsd", "rigid_jaccard", "flex_jaccard", "hybrid_jaccard",
            "hybrid_source", "rigid_TYR150_atoms", "rigid_ASP129_atoms"]
    print("  ".join(f"{c:>18s}" for c in cols))
    for row in rows:
        print("  ".join(f"{str(row.get(c, '')):>18s}" for c in cols))
    print(f"\nwrote {out}")

    # summary of changes
    for label in ("rigid", "flex", "hybrid"):
        vals = [row[f"{label}_rmsd"] for row in rows if row.get(f"{label}_rmsd") not in (None, "")]
        if vals:
            print(f"{label} RMSD median {np.median(vals):.2f} Å")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
