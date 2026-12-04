#!/usr/bin/env python3
"""Compute Runs n' Poses-style SuCOS for rigid vs flexible analogue poses.

SuCOS = 0.5 * pharmacophore feature-map overlap + 0.5 * (1 - shape
protrusion distance), following the implementation in
github.com/plinder-org/runs-n-poses/similarity_scoring.py.

Two variants are reported:

* ``sucos_protein`` — both ligands in the 29HN frame, no ligand alignment.
  This is the pose-relevant metric (the Runs n' Poses ``sucos_protein``
  analogue).
* ``sucos_shape`` — after Crippen O3A + shape alignment.  This measures
  chemical/volume similarity independent of placement and is reported for
  context only.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/compare_analog_sucos.py
"""
from __future__ import annotations

import csv
import glob
import json
import os
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, rdShapeAlign, rdShapeHelpers
from rdkit.Chem.FeatMaps import FeatMaps
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

FDEF = AllChem.BuildFeatureFactory(
    os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
FEAT_MAP_PARAMS = {k: FeatMaps.FeatMapParams()
                   for k in FDEF.GetFeatureFamilies()}
PHARMACOPHORE_FEATURES = (
    "Donor", "Acceptor", "NegIonizable", "PosIonizable", "ZnBinder",
    "Aromatic", "Hydrophobe", "LumpedHydrophobe",
)


def feature_map_score(mol_1, mol_2, score_mode=FeatMaps.FeatMapScoreMode.All):
    feature_lists = []
    for molecule in (mol_1, mol_2):
        raw = FDEF.GetFeaturesForMol(molecule)
        feature_lists.append(
            [f for f in raw if f.GetFamily() in PHARMACOPHORE_FEATURES])
    maps = [
        FeatMaps.FeatMap(feats=x, weights=[1] * len(x), params=FEAT_MAP_PARAMS)
        for x in feature_lists
    ]
    maps[0].scoreMode = score_mode
    score = maps[0].ScoreFeats(feature_lists[1])
    denominator = min(maps[0].GetNumFeatures(), len(feature_lists[1]))
    return score / denominator if denominator else 0.0


def sucos_components(mol_1, mol_2):
    feature = float(np.clip(feature_map_score(mol_1, mol_2), 0, 1))
    protrusion = float(np.clip(
        rdShapeHelpers.ShapeProtrudeDist(
            mol_1, mol_2, allowReordering=False), 0, 1))
    shape = 1.0 - protrusion
    return 0.5 * feature + 0.5 * shape, feature, shape


def load_ligand(path: Path, smiles: str):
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


def main() -> int:
    pairs = list(csv.DictReader(open(
        "analysis/pdb_holo/analog_comparison.csv")))
    rmsd_rows = {(row["public"], row["challenge"]): row
                 for row in csv.DictReader(open(
                     "analysis/flexible_docking/analog_flex_vs_rigid.csv"))}
    challenge_smiles = {row["Molecule_Name"]: row["SMILES"]
                        for row in csv.DictReader(open(
                            "data/openbind-blind-challenge-1-TEST-BLINDED.csv"))}
    rigid_selection = json.loads(open("selection/hybrid.json").read())["ligands"]
    flex_selection = json.loads(open("selection/flex_hybrid.json").read())["ligands"]

    rows = []
    for pair in pairs:
        public = pair["public"]
        challenge = pair["challenge"]
        pdb = pair["pdb"]
        crystals = glob.glob(
            f"analysis/pdb_holo/analog_ligands/{pdb}_{public}_*.pdb")
        if not crystals:
            continue
        crystal = load_ligand(Path(crystals[0]), pair["public_smiles"])
        if crystal is None:
            continue
        rmsd_row = rmsd_rows.get((public, challenge), {})
        row = {
            "public": public,
            "pdb": pdb,
            "challenge": challenge,
            "tanimoto": float(pair["tanimoto"]),
            "rigid_rmsd": rmsd_row.get("rigid_rmsd", ""),
            "flex_rmsd": rmsd_row.get("flex_rmsd", ""),
            "hybrid_rmsd": rmsd_row.get("hybrid_rmsd", ""),
            "hybrid_source": rmsd_row.get("hybrid_source", ""),
        }
        for label, run in (
            ("rigid", Path(rigid_selection[challenge]["run"])),
            ("flex", Path("runs/flex_Y150_D129")),
            ("hybrid", Path(flex_selection[challenge]["run"])),
        ):
            path = run / "analysis" / f"{challenge}_ligand.pdb"
            if not path.is_file():
                continue
            pose = load_ligand(path, challenge_smiles[challenge])
            if pose is None:
                continue
            score, feature, shape = sucos_components(crystal, pose)
            row[f"{label}_sucos"] = round(score, 3)
            row[f"{label}_feature"] = round(feature, 3)
            row[f"{label}_shape"] = round(shape, 3)
            # shape-aligned control (does not measure placement)
            aligned = Chem.Mol(pose)
            try:
                rdShapeAlign.AlignMol(Chem.Mol(crystal), aligned)
                aligned_score, aligned_feature, aligned_shape = sucos_components(
                    crystal, aligned)
                row[f"{label}_sucos_aligned"] = round(aligned_score, 3)
                row[f"{label}_feature_aligned"] = round(aligned_feature, 3)
                row[f"{label}_shape_aligned"] = round(aligned_shape, 3)
            except Exception:
                row[f"{label}_sucos_aligned"] = ""
                row[f"{label}_feature_aligned"] = ""
                row[f"{label}_shape_aligned"] = ""
        rows.append(row)

    rows.sort(key=lambda r: -r["tanimoto"])
    out = Path("analysis/flexible_docking/analog_sucos.csv")
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    cols = ["public", "pdb", "challenge", "tanimoto", "rigid_rmsd",
            "flex_rmsd", "rigid_sucos", "flex_sucos", "hybrid_sucos",
            "rigid_feature", "flex_feature", "rigid_shape", "flex_shape",
            "hybrid_source"]
    print("  ".join(f"{c:>16s}" for c in cols))
    for row in rows:
        print("  ".join(f"{str(row.get(c, '')):>16s}" for c in cols))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
