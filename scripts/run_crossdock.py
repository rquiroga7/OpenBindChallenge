#!/usr/bin/env python3
"""Run vinardock-26-10 dockmode cross-docking on the receptor ensemble."""
from __future__ import annotations

import csv
import json
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/bin/vinardock-26-10-4")
PARAM = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/param")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
AUTOBOX = ROOT / "runs/zika_v1_std_s42/prep/autobox_ref_autobox.pdbt"
RECEPTORS = ROOT / "analysis/receptor_ensemble/receptors"
LIGANDS = {
    "public": ROOT / "analysis/receptor_ensemble/public_supported/ligands",
    "challenge": ROOT / "analysis/receptor_ensemble/challenge/ligands",
}
RUNS = ROOT / "runs/crossdock"


def receptor_list():
    names = ["29HN_clean"]
    for path in sorted(RECEPTORS.glob("*.pdbt")):
        name = path.stem
        if name != "29HN_clean" and name != "7ZMI":
            names.append(name)
    return names


def run_one(receptor: str, category: str) -> None:
    run_dir = RUNS / receptor / category
    out_dir = run_dir / "DOCK"
    config = run_dir / "config.txt"
    log = run_dir / "vinardock.log"
    run_dir.mkdir(parents=True, exist_ok=True)
    config.write_text(
        f"--receptor {RECEPTORS / (receptor + '.pdbt')}\n"
        f"--ligand {LIGANDS[category]}\n"
        f"--out {out_dir}\n"
        "--scoring 2vinardo\n"
        f"--scoring.table {PARAM / 'param.24type.dat'}\n"
        f"--scoring.tableTxT {PARAM / 'param.24type.TxT.dat'}\n"
        f"--rotamer_lib {PARAM / 'dun2010bbdep.bin'}\n"
        "--threads 24\n"
        "--conformations 20\n"
        "--calc_lig_rmsd\n"
        "--exhaustiveness dock\n"
        f"--autobox_ligand {AUTOBOX}\n"
        "--autobox 8\n"
        "--seed 42\n"
    )
    if not (out_dir / "log.csv").is_file():
        with log.open("w") as stream:
            subprocess.run([str(BIN), "--config", str(config)],
                           check=True, stdout=stream, stderr=subprocess.STDOUT)
    # convert pose 1 to PDB
    poses = run_dir / "poses"
    poses.mkdir(exist_ok=True)
    for row in csv.DictReader((out_dir / "log.csv").open()):
        name = row["Ligand"]
        target = poses / f"{name}.pdb"
        if target.is_file():
            continue
        source = out_dir / name[:2] / name / f"{name}.pdbt"
        subprocess.run([str(OBABEL), "-ipdbt", str(source), "-O", str(target),
                        "-f", "1", "-l", "1"], check=True, capture_output=True)


def main() -> int:
    for receptor in receptor_list():
        for category in ("public", "challenge"):
            print(f"==> {receptor} / {category}")
            run_one(receptor, category)
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
