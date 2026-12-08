#!/usr/bin/env python3
"""Cross-dock the public/challenge ligands on the corrected altloc receptors."""
from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/bin/vinardock-26-10-4")
PARAM = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/param")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
AUTOBOX = ROOT / "runs/zika_v1_std_s42/prep/autobox_ref_autobox.pdbt"
RUNS = ROOT / "runs/crossdock_altloc"
PUBLIC = ROOT / "analysis/receptor_ensemble/public_supported/ligands"
CHALLENGE = ROOT / "analysis/receptor_ensemble/challenge/ligands"


def receptors():
    data = json.loads((ROOT / "analysis/receptor_ensemble/altloc_receptors/altloc_ensemble.json").read_text())
    return [(Path(item["pdbt_path"]).stem, Path(item["pdbt_path"])) for item in data]


def run_one(name: str, pdbt: Path, category: str, ligdir: Path) -> None:
    run_dir = RUNS / name / category
    out = run_dir / "DOCK"
    cfg = run_dir / "config.txt"
    run_dir.mkdir(parents=True, exist_ok=True)
    cfg.write_text("\n".join([
        f"--receptor {pdbt}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {PARAM / 'dun2010bbdep.bin'}",
        "--threads 24", "--conformations 20", "--calc_lig_rmsd",
        "--exhaustiveness dock",
        f"--autobox_ligand {AUTOBOX}", "--autobox 8", "--seed 42",
    ]) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            subprocess.run([str(BIN), "--config", str(cfg)], check=True,
                           stdout=stream, stderr=subprocess.STDOUT)
    poses = run_dir / "poses"
    poses.mkdir(exist_ok=True)
    for row in csv.DictReader((out / "log.csv").open()):
        lig = row["Ligand"]
        dest = poses / f"{lig}.pdb"
        if dest.is_file():
            continue
        source = out / lig[:2] / lig / f"{lig}.pdbt"
        subprocess.run([str(OBABEL), "-ipdbt", str(source), "-O", str(dest),
                        "-f", "1", "-l", "1"], check=True, capture_output=True)


def main() -> int:
    for name, pdbt in receptors():
        for category, ligdir in (("public", PUBLIC), ("challenge", CHALLENGE)):
            print(f"==> {name} / {category}")
            run_one(name, pdbt, category, ligdir)
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
