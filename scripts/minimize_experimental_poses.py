#!/usr/bin/env python3
"""Minimize the experimental poses and classify redock misses.

For every miss:
- score-only the deposited crystal pose;
- BFGS-minimize the crystal pose locally (``--minimize``);
- compare the minimized energy with the docked global-minimum energy.

If the minimized crystal pose is lower than the docked pose, the search missed
a lower minimum (sampling failure).  If it is higher, the scoring function
genuinely prefers a different pose (scoring failure).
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

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as base  # noqa: E402

OUT = ROOT / "analysis/minimize_full"
RUNS = ROOT / "analysis/redock_full/runs"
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


def run_variant(pub: str, pdb: str, variant: str):
    tag = f"{pub}_{pdb}_A_pad1.2"
    redock = RUNS / tag
    receptor = ROOT / f"analysis/redock_native/receptors/{pdb}_A.pdbt"
    ligdir = redock / "lig"
    crystal_pdbt = redock / "crystal.pdbt"
    crystal_pdb = redock / "crystal.pdb"
    if not (receptor.is_file() and ligdir.is_dir() and crystal_pdbt.is_file()):
        return {"error": "missing inputs"}
    run_dir = OUT / f"{pub}_{pdb}" / variant
    out = run_dir / "DOCK"
    config = run_dir / "config.txt"
    run_dir.mkdir(parents=True, exist_ok=True)
    lines = [
        f"--receptor {receptor}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {base.PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {base.PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {base.PARAM / 'dun2010bbdep.bin'}",
        "--threads 6", "--conformations 1", "--calc_lig_rmsd",
        f"--autobox_ligand {crystal_pdbt}", "--autobox 8", "--seed 42",
    ]
    if variant == "score":
        lines.append("--score_only")
    else:
        lines.extend(["--docking_mode pso_mc", "--minimize"])
    config.write_text("\n".join(lines) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            result = subprocess.run([str(base.BIN), "--config", str(config)],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            return {"error": "run failed"}
    try:
        log = list(csv.DictReader((out / "log.csv").open()))[0]
    except (IndexError, FileNotFoundError):
        return {"error": "no log"}
    score = float(log["vinardo score (kcal/mol)"])
    result = {"score": score, "ligand": log["Ligand"]}
    if variant == "min":
        source = out / f"{log['Ligand']}.pdbt"
        if not source.is_file():
            source = out / log["Ligand"][:2] / log["Ligand"] / f"{log['Ligand']}.pdbt"
        if not source.is_file():
            return {"error": "no minimized pose"}
        pose = run_dir / "min.pdb"
        subprocess.run([str(base.OBABEL), "-ipdbt", str(source), "-O", str(pose),
                        "-f", "1", "-l", "1"], check=True, capture_output=True)
        inframe, aligned = obrms_values(crystal_pdb, pose)
        result.update({"obrms": inframe, "aligned": aligned,
                       "vinardock_rmsd": float(log.get("RMSD", "nan"))
                       if log.get("RMSD") not in (None, "") else None})
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--all", action="store_true",
                        help="process successes as well as misses")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    metrics = pd.read_csv(ROOT / "analysis/redock_full/redock_full_metrics.csv")
    metrics = metrics[metrics.get("error").isna()].copy()
    if not args.all:
        metrics = metrics[pd.to_numeric(metrics.obrms_inframe, errors="coerce") > 2]
    metrics = metrics.reset_index(drop=True)
    if args.limit:
        metrics = metrics.head(args.limit)
    print(f"minimizing {len(metrics)} experimental poses")

    rows = []
    for _, row in metrics.iterrows():
        pub, pdb = row.pub, row.pdb
        score = run_variant(pub, pdb, "score")
        minimum = run_variant(pub, pdb, "min")
        if "error" in score or "error" in minimum:
            rows.append({"pub": pub, "pdb": pdb, "error": score.get("error")
                         or minimum.get("error")})
            print(f"  {pub} {pdb}: error")
            continue
        docked = float(row.score)
        gap = minimum["score"] - docked
        if gap < -0.1:
            diagnosis = "sampling failure (crystal basin lower)"
        elif gap > 0.1:
            diagnosis = "scoring failure (docked basin lower)"
        else:
            diagnosis = "degenerate (within 0.1 kcal/mol)"
        rows.append({
            "pub": pub, "pdb": pdb, "resname": row.resname,
            "heavy_atoms": int(row.heavy_atoms),
            "crystal_score_only": score["score"],
            "minimized_score": minimum["score"],
            "min_obrms_from_crystal": minimum.get("obrms"),
            "min_aligned_from_crystal": minimum.get("aligned"),
            "docked_score": docked,
            "energy_gap_min_minus_docked": gap,
            "diagnosis": diagnosis,
            "docked_obrms": float(row.obrms_inframe),
        })
        print(f"  {pub} {pdb} {row.resname:>4s}: crystal {score['score']:+.2f} "
              f"min {minimum['score']:+.2f} docked {docked:+.2f} "
              f"gap {gap:+.2f} -> {diagnosis.split('(')[0].strip()}")

    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "minimized_poses.csv", index=False)
    good = frame[frame.get("error").isna()] if "error" in frame else frame
    if len(good):
        print("\ndiagnosis:")
        print(good.diagnosis.value_counts().to_string())
        print(f"\ncrystal pose is a local minimum (<2 A): "
              f"{int((pd.to_numeric(good.min_obrms_from_crystal, errors='coerce') < 2).sum())}/{len(good)}")
    print(f"wrote {OUT / 'minimized_poses.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
