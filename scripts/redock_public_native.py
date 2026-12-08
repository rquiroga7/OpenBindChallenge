#!/usr/bin/env python3
"""Redock every supported public ligand into its own source holo receptor.

The receptor is taken from the original PDB in its original crystal frame, so
there is no 29HN superposition involved at all.  One receptor PDBT is built per
altloc letter, the crystal ligand is used as the autobox reference, and every
sampled pose in the output PDBT is scored against the crystal pose.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/redock_public_native.py --limit 4
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BIN = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/bin/vinardock-26-10-4")
PARAM = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/param")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
SRC = Path("/tmp/opencode/pdb_holo")
OUT = ROOT / "analysis/redock_native"
RECEPTORS = OUT / "receptors"
RUNS = OUT / "runs"
METRICS = OUT / "metrics"


def altloc_letters(pdb: str) -> list[str]:
    letters = set()
    for line in (SRC / f"{pdb}.pdb").read_text(errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[16].strip():
            letters.add(line[16])
    return sorted(letters) or ["A"]


def build_receptor(pdb: str, letter: str) -> tuple[Path, Path] | None:
    pdb_out = RECEPTORS / f"{pdb}_{letter}.pdb"
    pdbt_out = RECEPTORS / f"{pdb}_{letter}.pdbt"
    if pdbt_out.is_file() and pdb_out.is_file():
        return pdb_out, pdbt_out
    lines = []
    seen = set()
    for line in (SRC / f"{pdb}.pdb").read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        alt = line[16] if line[16].strip() else " "
        if alt not in (" ", letter):
            continue
        key = (line[21], line[22:27], line[12:16].strip())
        if key in seen:
            continue
        seen.add(key)
        lines.append(line[:16] + " " + line[17:])
    if not lines:
        return None
    pdb_out.write_text("\n".join(lines) + "\nEND\n")
    result = subprocess.run([str(OBABEL), str(pdb_out), "-O", str(pdbt_out),
                             "-xr", "-xc"], capture_output=True, text=True)
    if result.returncode != 0 or not pdbt_out.is_file():
        return None
    return pdb_out, pdbt_out


def ligand_group(pdb: str, resname: str, chain: str, resseq: int) -> list[str]:
    lines = []
    for line in (SRC / f"{pdb}.pdb").read_text(errors="replace").splitlines():
        if (line.startswith("HETATM") and line[17:20].strip() == resname
                and line[21] == chain and int(line[22:26]) == resseq):
            lines.append(line)
    return lines


def write_ligand(lines: list[str], dest: Path, pdbt: Path) -> bool:
    seen = set()
    kept = []
    for line in lines:
        alt = line[16] if line[16].strip() else " "
        key = (line[21], line[22:27], line[12:16].strip())
        if key in seen:
            continue
        seen.add(key)
        kept.append(line[:16] + " " + line[17:])
    if not kept:
        return False
    dest.write_text("\n".join(kept) + "\nEND\n")
    result = subprocess.run([str(OBABEL), str(dest), "-O", str(pdbt), "-p7.4"],
                            capture_output=True, text=True)
    return result.returncode == 0 and pdbt.is_file()


def parse_models(pdbt: Path):
    """Parse every pose in a PDBT, including single-model files without MODEL."""
    models = []
    current = None
    energy = None
    rmsd_remark = None
    for line in pdbt.read_text(errors="replace").splitlines():
        if line.startswith("MODEL"):
            current, energy, rmsd_remark = {}, None, None
        elif line.startswith("ENDMDL"):
            if current:
                models.append((energy, rmsd_remark, current))
            current = None
        elif line.startswith("REMARK 980"):
            try:
                energy = float(line.split(":", 1)[1].split()[0])
            except (IndexError, ValueError):
                pass
        elif line.startswith("REMARK 990"):
            try:
                rmsd_remark = float(line.split(":", 1)[1].split()[0])
            except (IndexError, ValueError):
                pass
        elif line.startswith(("ATOM  ", "HETATM")):
            if current is None:
                current = {}
            name = line[12:16].strip()
            if name.startswith("H"):
                continue
            current[name] = np.array([float(line[30:38]), float(line[38:46]),
                                      float(line[46:54])])
    if current:
        models.append((energy, rmsd_remark, current))
    return models


def in_frame_rmsd(pose: dict, reference: dict):
    common = sorted(set(pose) & set(reference))
    if len(common) < 0.7 * max(len(pose), len(reference)):
        return None, len(common)
    diff = np.array([pose[name] - reference[name] for name in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))), len(common)


def kabsch_rmsd(pose: dict, reference: dict):
    common = sorted(set(pose) & set(reference))
    if len(common) < 3:
        return None
    P = np.array([pose[name] for name in common])
    C = np.array([reference[name] for name in common])
    pc, cc = P.mean(0), C.mean(0)
    u, _, vt = np.linalg.svd((P - pc).T @ (C - cc))
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, sign]) @ u.T
    return float(np.sqrt(np.mean(np.sum(((P - pc) @ rotation.T + cc - C) ** 2, axis=1))))


def run_one(row, letter: str, pad: float) -> dict | None:
    pub = row.public_id
    pdb = row.source_pdb
    tag = f"{pub}_{pdb}_{letter}_pad{pad:g}"
    metrics_path = METRICS / f"{tag}.json"
    if metrics_path.is_file():
        return json.loads(metrics_path.read_text())
    rec = build_receptor(pdb, letter)
    if rec is None:
        return None
    _, receptor_pdbt = rec
    run_dir = RUNS / tag
    ligdir = run_dir / "lig"
    ligdir.mkdir(parents=True, exist_ok=True)
    crystal_pdb = run_dir / "crystal.pdb"
    crystal_pdbt = run_dir / "crystal.pdbt"
    if not crystal_pdbt.is_file():
        if not write_ligand(ligand_group(pdb, row.ligand, row.chain, row.resseq),
                            crystal_pdb, crystal_pdbt):
            return None
    ligand_pdbt = ligdir / f"{pub}.pdbt"
    if not ligand_pdbt.is_file():
        subprocess.run([str(OBABEL), str(crystal_pdb), "-O", str(ligand_pdbt), "-p7.4"],
                       check=True, capture_output=True)
    out = run_dir / "DOCK"
    cfg = run_dir / "config.txt"
    cfg.write_text("\n".join([
        f"--receptor {receptor_pdbt}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {PARAM / 'dun2010bbdep.bin'}",
        "--threads 8", "--conformations 20", "--calc_lig_rmsd",
        "--exhaustiveness dock",
        f"--autobox_ligand {crystal_pdbt}", f"--autobox {pad}", "--seed 42",
    ]) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            result = subprocess.run([str(BIN), "--config", str(cfg)],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            return {"pub": pub, "pdb": pdb, "letter": letter, "error": "dock failed"}
    try:
        log = list(csv.DictReader((out / "log.csv").open()))[0]
    except (IndexError, FileNotFoundError):
        return {"pub": pub, "pdb": pdb, "letter": letter, "error": "no log"}
    pose_pdbt = out / f"{log['Ligand']}.pdbt"
    if not pose_pdbt.is_file():
        return {"pub": pub, "pdb": pdb, "letter": letter, "error": "no pose"}
    reference = {}
    for name, xyz in parse_models(crystal_pdbt)[0][2].items():
        reference[name] = xyz
    models = parse_models(pose_pdbt)
    scored = []
    for energy, rmsd_remark, atoms in models:
        value, n = in_frame_rmsd(atoms, reference)
        if value is None:
            continue
        scored.append({"energy": energy, "rmsd": value, "n": n,
                       "vinardock_rmsd": rmsd_remark})
    if not scored:
        return {"pub": pub, "pdb": pdb, "letter": letter, "error": "no comparable model"}
    top = min(scored, key=lambda item: item["energy"])
    best = min(scored, key=lambda item: item["rmsd"])
    result = {
        "pub": pub, "pdb": pdb, "letter": letter,
        "ligand": row.ligand, "heavy_atoms": int(row.heavy_atoms),
        "score": float(log["vinardo score (kcal/mol)"]),
        "n_models": len(scored),
        "top_energy_rmsd": top["rmsd"],
        "top_energy_aligned_rmsd": kabsch_rmsd(models[0][2] if models else {}, reference),
        "best_sampled_rmsd": best["rmsd"],
        "best_sampled_rank": sorted(scored, key=lambda item: item["energy"]).index(best) + 1,
        "models": scored,
    }
    METRICS.mkdir(parents=True, exist_ok=True)
    metrics_path.write_text(json.dumps(result) + "\n")
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--pad", type=float, default=4.0)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--states", choices=("all", "ligand"), default="all")
    args = parser.parse_args()
    for path in (RECEPTORS, RUNS, METRICS):
        path.mkdir(parents=True, exist_ok=True)

    mapping = pd.read_csv(ROOT / "analysis/receptor_ensemble/public_ligand_map_supported.csv")
    mapping = mapping[mapping.supported == True].copy()
    groups = pd.read_csv("/tmp/opencode/public_groups.csv")
    mapping = mapping.merge(groups[["pub", "chain", "resseq", "lig_alt"]],
                            left_on="public_id", right_on="pub")
    if args.limit:
        mapping = mapping.head(args.limit)

    tasks = []
    cache: dict[str, list[str]] = {}
    for _, row in mapping.iterrows():
        pdb = row.source_pdb
        if pdb not in cache:
            cache[pdb] = altloc_letters(pdb)
        letters = cache[pdb] if args.states == "all" else [
            str(row.lig_alt).strip() or "A"]
        for letter in letters:
            tasks.append((row, letter))
    print(f"running {len(tasks)} ligand/receptor-state pairs "
          f"({mapping.public_id.nunique()} ligands, {mapping.source_pdb.nunique()} PDBs)")

    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_one, row, letter, args.pad)
                   for row, letter in tasks]
        for index, future in enumerate(futures, 1):
            try:
                value = future.result()
            except Exception as error:  # noqa: BLE001 - report, keep going
                value = {"error": repr(error)}
            if value:
                results.append(value)
            if index % 10 == 0 or index == len(futures):
                print(f"  {index}/{len(futures)} done")

    frame = pd.DataFrame(results)
    frame.to_csv(OUT / "redock_native_metrics.csv", index=False)
    good = frame[frame.get("error").isna()] if "error" in frame else frame
    if len(good):
        print(f"\nligand/state pairs: {len(good)}")
        print(f"top-energy in-frame <2 A: {int((good.top_energy_rmsd < 2).sum())}/{len(good)}")
        print(f"best-sampled in-frame <2 A: {int((good.best_sampled_rmsd < 2).sum())}/{len(good)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
