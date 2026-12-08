#!/usr/bin/env python3
"""Evaluate single-receptor vs receptor-ensemble cross-docking.

Public ligands use direct atom-name RMSD because the crystal pose and the
docked pose are the same prepared molecule.  Challenge analogues use the
symmetry-aware scaffold mapping because they are different molecules.
"""
from __future__ import annotations

import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import compare_analog_flex as analog  # noqa: E402
import compare_analog_sucos as sucos  # noqa: E402
import compare_static_dockmode as csd  # noqa: E402

RUNS = ROOT / "runs/crossdock"
ENSEMBLE = [p.stem for p in sorted((ROOT / "analysis/receptor_ensemble/receptors").glob("*.pdbt"))
            if p.stem not in ("29HN_clean", "7ZMI")]
SINGLE = "29HN_clean"
OUT = ROOT / "analysis/receptor_ensemble"


def heavy_dict(path: Path):
    result = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        name = line[12:16].strip()
        result[name] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def direct_name_rmsd(a, b):
    common = sorted(set(a) & set(b))
    if len(common) < 0.7 * max(len(a), len(b)):
        return None
    diff = np.array([a[name] - b[name] for name in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def load_scores(receptor: str, category: str):
    path = RUNS / receptor / category / "DOCK/log.csv"
    if not path.is_file():
        return {}
    return {row["Ligand"]: float(row["vinardo score (kcal/mol)"])
            for row in csv.DictReader(path.open())}


def pose_path(receptor: str, category: str, name: str):
    return RUNS / receptor / category / "poses" / f"{name}.pdb"


def ligand_smiles():
    result = {}
    for path in Path("/tmp/opencode/chemcomp").glob("*.json"):
        data = json.loads(path.read_text())
        desc = data.get("rcsb_chem_comp_descriptor", {})
        result[path.stem] = desc.get("SMILES_stereo") or desc.get("SMILES")
    return result


def public_sucos(pose, crystal, smiles):
    try:
        mol_pose = sucos.load_ligand(pose, smiles)
        mol_crystal = sucos.load_ligand(crystal, smiles)
        if mol_pose is None or mol_crystal is None:
            return None
        return sucos.sucos_components(mol_crystal, mol_pose)[0]
    except Exception:
        return None


def cluster_select_names(poses, scores, cutoff=1.5):
    """Poses are (receptor, heavy_dict)."""
    order = sorted(range(len(poses)), key=lambda i: scores[poses[i][0]])
    clusters = []
    for index in order:
        placed = False
        for cluster in clusters:
            rep = cluster[0]
            value = direct_name_rmsd(poses[index][1], poses[rep][1])
            if value is not None and value <= cutoff:
                cluster.append(index)
                placed = True
                break
        if not placed:
            clusters.append([index])
    best = max(clusters, key=lambda c: (len(c), -min(scores[poses[i][0]] for i in c)))
    chosen = min(best, key=lambda i: scores[poses[i][0]])
    return poses[chosen][0]


def cluster_select_mols(poses, scores, smiles, cutoff=1.5):
    mols = [analog.load_ligand(path, smiles)[0] for _, path in poses]
    order = sorted(range(len(poses)), key=lambda i: scores[poses[i][0]])
    clusters = []
    for index in order:
        placed = False
        for cluster in clusters:
            value = csd.frame_rmsd(mols[index], mols[cluster[0]])
            if value is not None and value <= cutoff:
                cluster.append(index)
                placed = True
                break
        if not placed:
            clusters.append([index])
    best = max(clusters, key=lambda c: (len(c), -min(scores[poses[i][0]] for i in c)))
    chosen = min(best, key=lambda i: scores[poses[i][0]])
    return poses[chosen][0]


def main() -> int:
    public_map = pd.read_csv(OUT / "public_ligand_map_supported.csv")
    public_map = public_map[public_map.supported == True]
    smiles_map = ligand_smiles()
    public_smiles = {row.public_id: smiles_map.get(row.ligand)
                     for _, row in public_map.iterrows()}
    public_crystal = dict(zip(public_map.public_id, public_map.crystal_pose))
    public_source = dict(zip(public_map.public_id, public_map.source_pdb))

    scores = {}
    for receptor in [SINGLE] + ENSEMBLE:
        for category in ("public", "challenge"):
            scores[(receptor, category)] = load_scores(receptor, category)

    public_rows = []
    for pub_id in public_map.public_id:
        crystal = ROOT / public_crystal[pub_id]
        if not crystal.is_file():
            continue
        crystal_atoms = heavy_dict(crystal)
        smi = public_smiles[pub_id]
        receptor_results = {}
        for receptor in [SINGLE] + ENSEMBLE:
            path = pose_path(receptor, "public", pub_id)
            if not path.is_file():
                continue
            atoms = heavy_dict(path)
            rmsd = direct_name_rmsd(atoms, crystal_atoms)
            sucos_score = public_sucos(path, crystal, smi) if smi else None
            receptor_results[receptor] = {
                "rmsd": rmsd, "sucos": sucos_score,
                "score": scores[(receptor, "public")].get(pub_id), "atoms": atoms,
            }
        if SINGLE not in receptor_results or receptor_results[SINGLE]["rmsd"] is None:
            continue
        single = receptor_results[SINGLE]
        usable = [(r, receptor_results[r]) for r in ENSEMBLE
                  if r in receptor_results and r != public_source[pub_id]]
        if not usable:
            usable = [(r, receptor_results[r]) for r in ENSEMBLE if r in receptor_results]
        best_r, best = min(usable, key=lambda item: item[1]["score"])
        consensus_r = cluster_select_names(
            [(r, receptor_results[r]["atoms"]) for r, _ in usable],
            {r: receptor_results[r]["score"] for r, _ in usable})
        consensus = receptor_results[consensus_r]
        oracle = min(receptor_results.values(), key=lambda x: x["rmsd"])
        public_rows.append({
            "public_id": pub_id,
            "source_pdb": public_source[pub_id],
            "ligand": public_map.loc[public_map.public_id == pub_id, "ligand"].iloc[0],
            "single_rmsd": single["rmsd"], "single_sucos": single["sucos"],
            "best_energy_rmsd": best["rmsd"], "best_energy_sucos": best["sucos"],
            "best_energy_receptor": best_r,
            "consensus_rmsd": consensus["rmsd"], "consensus_sucos": consensus["sucos"],
            "consensus_receptor": consensus_r,
            "oracle_rmsd": oracle["rmsd"], "oracle_sucos": oracle["sucos"],
            "oracle_receptor": [r for r, v in receptor_results.items() if v is oracle][0],
        })
    public_df = pd.DataFrame(public_rows)
    public_df.to_csv(OUT / "public_crossdock_metrics.csv", index=False)

    pairs = list(csv.DictReader((ROOT / "analysis/pdb_holo/analog_comparison.csv").open()))
    challenge_rows = []
    challenge_smiles = {row["Molecule_Name"]: row["SMILES"]
                        for row in csv.DictReader((ROOT / "data/openbind-blind-challenge-1-TEST-BLINDED.csv").open())}
    for pair in pairs:
        challenge = pair["challenge"]
        public = pair["public"]
        crystals = glob.glob(str(ROOT / f"analysis/pdb_holo/analog_ligands/{pair['pdb']}_{public}_*.pdb"))
        if not crystals:
            continue
        crystal = Path(crystals[0])
        smi = pair["public_smiles"]
        receptor_results = {}
        for receptor in [SINGLE] + ENSEMBLE:
            path = pose_path(receptor, "challenge", challenge)
            if not path.is_file():
                continue
            try:
                rmsd, _ = analog.rmsd_to_crystal(path, challenge_smiles[challenge], crystal, smi)
                mol_pose = sucos.load_ligand(path, challenge_smiles[challenge])
                mol_crystal = sucos.load_ligand(crystal, smi)
                sucos_score = (sucos.sucos_components(mol_crystal, mol_pose)[0]
                               if mol_pose is not None and mol_crystal is not None else None)
            except Exception:
                rmsd, sucos_score = None, None
            receptor_results[receptor] = {
                "rmsd": rmsd, "sucos": sucos_score,
                "score": scores[(receptor, "challenge")].get(challenge),
            }
        if SINGLE not in receptor_results or receptor_results[SINGLE]["rmsd"] is None:
            continue
        usable = [(r, receptor_results[r]) for r in ENSEMBLE if r in receptor_results]
        best_r, best = min(usable, key=lambda item: item[1]["score"])
        consensus_r = cluster_select_mols(
            [(r, pose_path(r, "challenge", challenge)) for r, _ in usable],
            {r: receptor_results[r]["score"] for r, _ in usable},
            challenge_smiles[challenge])
        consensus = receptor_results[consensus_r]
        oracle = min(receptor_results.values(), key=lambda x: x["rmsd"])
        challenge_rows.append({
            "public": public, "pdb": pair["pdb"], "challenge": challenge,
            "tanimoto": pair["tanimoto"],
            "single_rmsd": receptor_results[SINGLE]["rmsd"],
            "single_sucos": receptor_results[SINGLE]["sucos"],
            "best_energy_rmsd": best["rmsd"], "best_energy_sucos": best["sucos"],
            "best_energy_receptor": best_r,
            "consensus_rmsd": consensus["rmsd"], "consensus_sucos": consensus["sucos"],
            "consensus_receptor": consensus_r,
            "oracle_rmsd": oracle["rmsd"], "oracle_sucos": oracle["sucos"],
            "oracle_receptor": [r for r, v in receptor_results.items() if v is oracle][0],
        })
    challenge_df = pd.DataFrame(challenge_rows)
    challenge_df.to_csv(OUT / "challenge_analog_metrics.csv", index=False)

    def summarize(df, label):
        print(f"\n== {label} ==")
        for column in ("single", "best_energy", "consensus", "oracle"):
            rmsd = pd.to_numeric(df[f"{column}_rmsd"], errors="coerce").dropna()
            suc = pd.to_numeric(df[f"{column}_sucos"], errors="coerce").dropna()
            print(f"{column:12s} n={len(rmsd)} RMSD median {rmsd.median():.2f} "
                  f"<2A {int((rmsd<2).sum())}/{len(rmsd)} "
                  f"<1.5A {int((rmsd<1.5).sum())}/{len(rmsd)} "
                  f"SuCOS median {suc.median() if len(suc) else float('nan'):.2f} "
                  f"nSuCOS={len(suc)} >0.5 {int((suc>0.5).sum())}/{len(suc)}")

    summarize(public_df, "public cross-docking")
    summarize(challenge_df, "9 analogue pairs")
    print("\nChallenge pairs:")
    print(challenge_df.to_string(index=False))
    print(f"\nwrote {OUT / 'public_crossdock_metrics.csv'} and {OUT / 'challenge_analog_metrics.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
