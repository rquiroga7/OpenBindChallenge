#!/usr/bin/env python3
"""Summarize the four baseline submissions."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]


def vina_scores():
    scores = {}
    for path in (ROOT / "analysis/baselines/vina/docking").glob("*.pdbqt"):
        for line in path.open(errors="replace"):
            if line.startswith("REMARK VINA RESULT:"):
                scores[path.stem] = float(line.split()[3])
                break
    return scores


def gnina_scores():
    scores = {}
    for path in (ROOT / "analysis/baselines/gnina/rescore").glob("*.sdf"):
        supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False)
        best = None
        for mol in supplier:
            if mol is None:
                continue
            props = mol.GetPropsAsDict()
            score = props.get("CNNscore")
            if score is None:
                continue
            if best is None or score > best[0]:
                best = (score, props.get("CNNaffinity"), props.get("minimizedAffinity"))
        if best:
            scores[path.stem] = best
    return scores


def vinardock_static():
    selection = json.loads((ROOT / "selection/hybrid.json").read_text())["ligands"]
    return {name: entry["energy"] for name, entry in selection.items()}


def vinardock_dockmode():
    scores = {}
    path = ROOT / "runs/vinardock_26_10_dock/DOCK/log.csv"
    if not path.is_file():
        return scores
    for row in csv.DictReader(path.open()):
        scores[row["Ligand"]] = float(row["vinardo score (kcal/mol)"])
    return scores


def pb_pass(path):
    if not path.is_file():
        return None
    df = __import__("pandas").read_csv(path)
    bools = [c for c in df.columns if df[c].dtype == bool]
    return int(df[bools].all(axis=1).sum()), len(df)


def main() -> int:
    names = [row["Molecule_Name"] for row in csv.DictReader(
        (ROOT / "data/openbind-blind-challenge-1-TEST-BLINDED.csv").open())]
    vina = vina_scores()
    gnina = gnina_scores()
    static = vinardock_static()
    dockmode = vinardock_dockmode()
    pb = {
        "vina": pb_pass(ROOT / "analysis/baselines/vina/posebusters.csv"),
        "gnina": pb_pass(ROOT / "analysis/baselines/gnina/posebusters.csv"),
        "dockmode": pb_pass(ROOT / "analysis/baselines/vinardock_26_10_dock/posebusters.csv"),
        "static": pb_pass(ROOT / "submission/posebusters_hybrid.csv"),
    }
    rows = []
    for name in names:
        rows.append({
            "ligand": name,
            "vina_affinity": vina.get(name, ""),
            "gnina_cnnscore": gnina.get(name, ("", "", ""))[0],
            "gnina_cnnaffinity": gnina.get(name, ("", "", ""))[1],
            "gnina_vina_affinity": gnina.get(name, ("", "", ""))[2],
            "vinardock_static": static.get(name, ""),
            "vinardock_dockmode": dockmode.get(name, ""),
        })
    out = ROOT / "analysis/baselines/summary.csv"
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out} ({len(rows)} ligands)")
    for key in ("vina_affinity", "gnina_cnnscore", "vinardock_static", "vinardock_dockmode"):
        values = [float(r[key]) for r in rows if r[key] != ""]
        if values:
            print(f"{key}: n={len(values)} median={np.median(values):.3f} "
                  f"mean={np.mean(values):.3f} min={min(values):.3f} max={max(values):.3f}")
    print("PoseBusters:")
    for key, value in pb.items():
        if value:
            print(f"  {key}: {value[0]}/{value[1]}")
        else:
            print(f"  {key}: pending")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
