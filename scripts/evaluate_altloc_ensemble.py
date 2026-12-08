#!/usr/bin/env python3
"""Evaluate the corrected altloc-separated receptor ensemble."""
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

RUNS = ROOT / "runs/crossdock_altloc"
RECS = ROOT / "analysis/receptor_ensemble/altloc_receptors"
ALT = json.loads((RECS / "altloc_ensemble.json").read_text())
ENSEMBLE = [Path(item["pdbt_path"]).stem for item in ALT]
SINGLE_A = "29HN_A"
SINGLE_B = "29HN_B"
OUT = ROOT / "analysis/receptor_ensemble"


def heavy_dict(path: Path):
    result = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        result[line[12:16].strip()] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def direct_name_rmsd(a, b):
    common = sorted(set(a) & set(b))
    if len(common) < 0.7 * max(len(a), len(b)):
        return None
    diff = np.array([a[name] - b[name] for name in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def load_scores(receptor, category):
    path = RUNS / receptor / category / "DOCK/log.csv"
    if not path.is_file():
        return {}
    return {row["Ligand"]: float(row["vinardo score (kcal/mol)"])
            for row in csv.DictReader(path.open())}


def pose_path(receptor, category, name):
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
        m1 = sucos.load_ligand(pose, smiles)
        m2 = sucos.load_ligand(crystal, smiles)
        if m1 is None or m2 is None:
            return None
        return sucos.sucos_components(m2, m1)[0]
    except Exception:
        return None


def cluster_select_names(poses, scores, cutoff=1.5):
    order = sorted(range(len(poses)), key=lambda i: scores[poses[i][0]])
    clusters = []
    for index in order:
        placed = False
        for cluster in clusters:
            value = direct_name_rmsd(poses[index][1], poses[cluster[0]][1])
            if value is not None and value <= cutoff:
                cluster.append(index)
                placed = True
                break
        if not placed:
            clusters.append([index])
    best = max(clusters, key=lambda c: (len(c), -min(scores[poses[i][0]] for i in c)))
    chosen = min(best, key=lambda i: scores[poses[i][0]])
    return poses[chosen][0]


def base_pdb(receptor: str):
    return receptor.rsplit("_", 1)[0]


def main() -> int:
    public_map = pd.read_csv(OUT / "public_ligand_map_supported.csv")
    public_map = public_map[public_map.supported == True]
    smiles_map = ligand_smiles()
    public_smiles = {row.public_id: smiles_map.get(row.ligand)
                     for _, row in public_map.iterrows()}
    public_crystal = dict(zip(public_map.public_id, public_map.crystal_pose))
    public_source = dict(zip(public_map.public_id, public_map.source_pdb))

    scores = {}
    for receptor in ENSEMBLE:
        for category in ("public", "challenge"):
            scores[(receptor, category)] = load_scores(receptor, category)

    public_rows = []
    for pub_id in public_map.public_id:
        crystal = ROOT / public_crystal[pub_id]
        if not crystal.is_file():
            continue
        crystal_atoms = heavy_dict(crystal)
        smi = public_smiles[pub_id]
        results = {}
        for receptor in ENSEMBLE:
            path = pose_path(receptor, "public", pub_id)
            if not path.is_file():
                continue
            atoms = heavy_dict(path)
            rmsd = direct_name_rmsd(atoms, crystal_atoms)
            results[receptor] = {
                "rmsd": rmsd,
                "sucos": public_sucos(path, crystal, smi) if smi else None,
                "score": scores[(receptor, "public")].get(pub_id),
                "atoms": atoms,
            }
        if SINGLE_A not in results or results[SINGLE_A]["rmsd"] is None:
            continue
        usable = [(r, results[r]) for r in ENSEMBLE
                  if r in results and base_pdb(r) != public_source[pub_id]]
        if not usable:
            usable = [(r, results[r]) for r in ENSEMBLE if r in results]
        best_r, best = min(usable, key=lambda item: item[1]["score"])
        consensus_r = cluster_select_names(
            [(r, results[r]["atoms"]) for r, _ in usable],
            {r: results[r]["score"] for r, _ in usable})
        consensus = results[consensus_r]
        oracle = min(results.values(), key=lambda x: x["rmsd"])
        public_rows.append({
            "public_id": pub_id, "source_pdb": public_source[pub_id],
            "ligand": public_map.loc[public_map.public_id == pub_id, "ligand"].iloc[0],
            "single_A_rmsd": results[SINGLE_A]["rmsd"],
            "single_B_rmsd": results.get(SINGLE_B, {}).get("rmsd"),
            "best_energy_rmsd": best["rmsd"], "best_energy_receptor": best_r,
            "consensus_rmsd": consensus["rmsd"], "consensus_receptor": consensus_r,
            "oracle_rmsd": oracle["rmsd"],
            "oracle_receptor": [r for r, v in results.items() if v is oracle][0],
        })
    public_df = pd.DataFrame(public_rows)
    public_df.to_csv(OUT / "public_crossdock_metrics_altloc.csv", index=False)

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
        results = {}
        for receptor in ENSEMBLE:
            path = pose_path(receptor, "challenge", challenge)
            if not path.is_file():
                continue
            try:
                rmsd, _ = analog.rmsd_to_crystal(path, challenge_smiles[challenge], crystal, smi)
                m1 = sucos.load_ligand(path, challenge_smiles[challenge])
                m2 = sucos.load_ligand(crystal, smi)
                sc = sucos.sucos_components(m2, m1)[0] if m1 is not None and m2 is not None else None
            except Exception:
                rmsd, sc = None, None
            results[receptor] = {
                "rmsd": rmsd, "sucos": sc,
                "score": scores[(receptor, "challenge")].get(challenge),
            }
        if SINGLE_A not in results or results[SINGLE_A]["rmsd"] is None:
            continue
        usable = [(r, results[r]) for r in ENSEMBLE if r in results]
        best_r, best = min(usable, key=lambda item: item[1]["score"])
        oracle = min(results.values(), key=lambda x: x["rmsd"])
        sucos_r = max(usable, key=lambda item: item[1]["sucos"] if item[1]["sucos"] is not None else -1)[0]
        sucos_selected = results[sucos_r]
        challenge_rows.append({
            "public": public, "pdb": pair["pdb"], "challenge": challenge,
            "tanimoto": pair["tanimoto"],
            "single_A_rmsd": results[SINGLE_A]["rmsd"],
            "single_B_rmsd": results.get(SINGLE_B, {}).get("rmsd"),
            "best_energy_rmsd": best["rmsd"], "best_energy_receptor": best_r,
            "oracle_rmsd": oracle["rmsd"],
            "oracle_receptor": [r for r, v in results.items() if v is oracle][0],
            "sucos_selected_rmsd": sucos_selected["rmsd"],
            "sucos_selected_sucos": sucos_selected["sucos"],
            "sucos_selected_receptor": sucos_r,
        })
    challenge_df = pd.DataFrame(challenge_rows)
    challenge_df.to_csv(OUT / "challenge_analog_metrics_altloc.csv", index=False)

    def summarize(df, label):
        print(f"\n== {label} ==")
        for column in ("single_A", "single_B", "best_energy", "consensus", "oracle", "sucos_selected"):
            key = f"{column}_rmsd"
            if key not in df:
                continue
            rmsd = pd.to_numeric(df[key], errors="coerce").dropna()
            print(f"{column:15s} n={len(rmsd)} median {rmsd.median():.2f} "
                  f"<2A {int((rmsd<2).sum())}/{len(rmsd)} "
                  f"<1.5A {int((rmsd<1.5).sum())}/{len(rmsd)}")

    summarize(public_df, "public cross-docking (altloc receptors)")
    summarize(challenge_df, "9 analogue pairs (altloc receptors)")
    print("\nChallenge pairs:")
    print(challenge_df.to_string(index=False))
    print(f"\nwrote {OUT / 'public_crossdock_metrics_altloc.csv'} and {OUT / 'challenge_analog_metrics_altloc.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
