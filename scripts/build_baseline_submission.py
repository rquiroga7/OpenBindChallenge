#!/usr/bin/env python3
"""Build a challenge-ready submission from one docked pose PDB per ligand.

The pose PDBs must contain the ligand heavy atoms in the receptor frame
(e.g. a single model converted from Vina PDBQT, GNINA SDF, or vinardock
PDBT).  The script assigns bond orders from the challenge SMILES, renames
the ligand to LIG on chain C, renumbers all atoms, adds CONECT records and
merges each pose with the receptor.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/build_baseline_submission.py \
        --poses_dir analysis/baselines/vina/poses \
        --receptor data/29HN_clean.pdb \
        --out submission/vina_baseline
"""
from __future__ import annotations

import argparse
import csv
import sys
import zipfile
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


def load_pose(path: Path, smiles: str):
    mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=False)
    if mol is None:
        return None
    editable = Chem.RWMol(mol)
    for atom in reversed([a.GetIdx() for a in editable.GetAtoms()
                          if a.GetAtomicNum() == 1]):
        editable.RemoveAtom(atom)
    mol = editable.GetMol()
    template = Chem.MolFromSmiles(smiles)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol


def pdb_atom_name(atom):
    info = atom.GetPDBResidueInfo()
    if info is not None:
        name = info.GetName().strip()
        if name:
            return name
    return atom.GetSymbol().upper()


def write_complex(receptor_lines, mol, dest: Path):
    atom_lines = []
    serial = 0
    for line in receptor_lines:
        if not line.startswith("ATOM  "):
            continue
        serial += 1
        atom_lines.append(
            line[:6] + f"{serial:5d}" + line[11:].rstrip("\n"))
    serial += 1
    atom_lines.append("TER")
    conf = mol.GetConformer()
    ligand_serial = {}
    for atom in mol.GetAtoms():
        serial += 1
        ligand_serial[atom.GetIdx()] = serial
        pos = conf.GetAtomPosition(atom.GetIdx())
        name = pdb_atom_name(atom)
        element = atom.GetSymbol().upper()
        atom_lines.append(
            f"HETATM{serial:5d} {name:<4s} LIG C   1    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}"
            f"  1.00  0.00          {element:>2s}")
    for bond in mol.GetBonds():
        a = ligand_serial[bond.GetBeginAtomIdx()]
        b = ligand_serial[bond.GetEndAtomIdx()]
        if a > b:
            a, b = b, a
        atom_lines.append(f"CONECT{a:5d}{b:5d}")
    atom_lines.append("END")
    dest.write_text("\n".join(atom_lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--poses_dir", type=Path, required=True)
    parser.add_argument("--receptor", type=Path, default=Path("data/29HN_clean.pdb"))
    parser.add_argument("--challenge_csv", type=Path,
                        default=Path("data/openbind-blind-challenge-1-TEST-BLINDED.csv"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--zip", type=Path, default=None)
    args = parser.parse_args()

    smiles = {row["Molecule_Name"]: row["SMILES"]
              for row in csv.DictReader(args.challenge_csv.open())}
    receptor_lines = args.receptor.read_text().splitlines()
    args.out.mkdir(parents=True, exist_ok=True)
    names = []
    missing = []
    for name in sorted(smiles):
        pose_path = args.poses_dir / f"{name}.pdb"
        if not pose_path.is_file():
            missing.append(name)
            continue
        mol = load_pose(pose_path, smiles[name])
        if mol is None:
            missing.append(name)
            continue
        write_complex(receptor_lines, mol, args.out / f"{name}.pdb")
        names.append(name)

    if missing:
        print(f"warning: {len(missing)} missing/failed poses, first: {missing[:5]}",
              file=sys.stderr)
    zip_path = args.zip or args.out.with_suffix(".zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for name in names:
            zf.write(args.out / f"{name}.pdb", arcname=f"{name}.pdb")
    print(f"wrote {len(names)} complexes to {args.out}")
    print(f"wrote {zip_path} ({zip_path.stat().st_size / 1e6:.1f} MB)")
    return 0 if len(names) == 400 else 1


if __name__ == "__main__":
    raise SystemExit(main())
