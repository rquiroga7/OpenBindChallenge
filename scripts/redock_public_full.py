#!/usr/bin/env python3
"""Redock the full unique public ligand set (245 non-boron) into source receptors.

Uses the per-instance inventory in ``analysis/pdb_holo/all_ligands_unique.csv``
(chemistry from the deposited coordinates, so reused CCD codes are separated).
Native crystal frame, altloc-separated source receptor, ligand-bound autobox,
single seed, and Open Babel ``obrms`` default (symmetry-corrected, no alignment).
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
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as base  # noqa: E402

OUT = ROOT / "analysis/redock_full"
RUNS = OUT / "runs"
METRICS = OUT / "metrics"
OBRMS = Path("/tmp/opencode/obrms")
ENV = dict(os.environ, LD_LIBRARY_PATH="/usr/local/lib:/usr/lib/x86_64-linux-gnu")


def obrms_values(crystal: Path, pose: Path):
    def run(flag):
        command = [str(OBRMS)] + ([flag] if flag else []) + [str(crystal), str(pose)]
        result = subprocess.run(command, capture_output=True, text=True, env=ENV)
        for line in result.stdout.splitlines():
            if line.startswith("RMSD"):
                try:
                    value = float(line.rsplit(None, 1)[-1])
                except ValueError:
                    return None
                return value if value != float("inf") else None
        return None

    return run(None), run("-m")


def run_one(row, letter: str, pad: float) -> dict | None:
    pub = row.pub
    pdb = row.pdb
    tag = f"{pub}_{pdb}_{letter}_pad{pad:g}"
    metrics_path = METRICS / f"{tag}.json"
    if metrics_path.is_file():
        return json.loads(metrics_path.read_text())

    receptor = base.build_receptor(pdb, letter)
    if receptor is None:
        return {"pub": pub, "pdb": pdb, "error": "receptor build failed"}
    _, receptor_pdbt = receptor

    run_dir = RUNS / tag
    ligdir = run_dir / "lig"
    ligdir.mkdir(parents=True, exist_ok=True)
    crystal_pdb = run_dir / "crystal.pdb"
    crystal_pdbt = run_dir / "crystal.pdbt"
    if not crystal_pdbt.is_file():
        if not base.write_ligand(base.ligand_group(pdb, row.resname, row.chain,
                                                   int(row.resseq)),
                                 crystal_pdb, crystal_pdbt):
            return {"pub": pub, "pdb": pdb, "error": "ligand prep failed"}
    ligand_pdbt = ligdir / f"{pub}.pdbt"
    if not ligand_pdbt.is_file():
        subprocess.run([str(base.OBABEL), str(crystal_pdb), "-O", str(ligand_pdbt),
                        "-p7.4"], check=True, capture_output=True)

    out = run_dir / "DOCK"
    config = run_dir / "config.txt"
    config.write_text("\n".join([
        f"--receptor {receptor_pdbt}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {base.PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {base.PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {base.PARAM / 'dun2010bbdep.bin'}",
        "--threads 6", "--conformations 20", "--calc_lig_rmsd",
        "--exhaustiveness dock",
        f"--autobox_ligand {crystal_pdbt}", f"--autobox {pad}", "--seed 42",
    ]) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            result = subprocess.run([str(base.BIN), "--config", str(config)],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            return {"pub": pub, "pdb": pdb, "error": "dock failed"}
    try:
        log = list(csv.DictReader((out / "log.csv").open()))[0]
    except (IndexError, FileNotFoundError):
        return {"pub": pub, "pdb": pdb, "error": "no log"}

    source = out / f"{log['Ligand']}.pdbt"
    if not source.is_file():
        source = out / log["Ligand"][:2] / log["Ligand"] / f"{log['Ligand']}.pdbt"
    if not source.is_file():
        return {"pub": pub, "pdb": pdb, "error": "no pose"}
    pose = run_dir / "pose.pdb"
    subprocess.run([str(base.OBABEL), "-ipdbt", str(source), "-O", str(pose),
                    "-f", "1", "-l", "1"], check=True, capture_output=True)

    crystal_models = base.parse_models(crystal_pdbt)
    pose_models = base.parse_models(source)
    if not crystal_models or not pose_models:
        return {"pub": pub, "pdb": pdb, "error": "unparsable models"}
    reference = crystal_models[0][2]
    scored = []
    for energy, _, atoms in pose_models:
        value, n = base.in_frame_rmsd(atoms, reference)
        if value is not None:
            scored.append((energy, value, n))
    if not scored:
        return {"pub": pub, "pdb": pdb, "error": "no comparable pose"}

    top_rmsd = min(scored, key=lambda item: item[0])[1]
    best_sampled = min(scored, key=lambda item: item[1])[1]
    inframe, aligned = obrms_values(crystal_pdb, pose)
    fallback = inframe is None
    result = {
        "pub": pub, "pdb": pdb, "resname": row.resname, "chain": row.chain,
        "resseq": int(row.resseq), "heavy_atoms": int(row.heavy_atoms),
        "smiles": row.smiles,
        "score": float(log["vinardo score (kcal/mol)"]),
        "n_models": len(scored),
        "name_inframe": top_rmsd,
        "name_best_sampled": best_sampled,
        "obrms_inframe": top_rmsd if fallback else inframe,
        "obrms_aligned": aligned,
        "obrms_fallback": fallback,
    }
    METRICS.mkdir(parents=True, exist_ok=True)
    metrics_path.write_text(json.dumps(result) + "\n")
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--pad", type=float, default=1.2)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--state", default="A")
    args = parser.parse_args()
    for path in (RUNS, METRICS):
        path.mkdir(parents=True, exist_ok=True)

    inventory = pd.read_csv(ROOT / "analysis/pdb_holo/all_ligands_unique.csv")
    inventory = inventory[inventory.has_boron == 0].reset_index(drop=True)
    inventory["pub"] = [f"lig_{index:03d}" for index in range(len(inventory))]
    if args.limit:
        inventory = inventory.head(args.limit)
    print(f"redocking {len(inventory)} non-boron unique ligands")
    print(f"  entries: {inventory.pdb.nunique()}")

    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_one, row, args.state, args.pad)
                   for _, row in inventory.iterrows()]
        for index, future in enumerate(futures, 1):
            try:
                value = future.result()
            except Exception as error:  # noqa: BLE001
                value = {"error": repr(error)}
            if value:
                results.append(value)
            if index % 10 == 0 or index == len(futures):
                print(f"  {index}/{len(futures)} done")

    frame = pd.DataFrame(results)
    frame.to_csv(OUT / "redock_full_metrics.csv", index=False)
    good = frame[frame.get("error").isna()] if "error" in frame else frame
    if len(good):
        values = pd.to_numeric(good.obrms_inframe, errors="coerce").dropna()
        aligned = pd.to_numeric(good.obrms_aligned, errors="coerce").dropna()
        print(f"\nligands: {len(good)}")
        print(f"obrms default <2 A: {int((values < 2).sum())}/{len(values)} "
              f"({100*(values < 2).mean():.0f}%)  median {values.median():.2f}")
        print(f"obrms -m <2 A:      {int((aligned < 2).sum())}/{len(aligned)} "
              f"({100*(aligned < 2).mean():.0f}%)")
        print(f"best sampled <2 A:  {int((good.name_best_sampled < 2).sum())}/{len(good)}")
    print(f"wrote {OUT / 'redock_full_metrics.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
