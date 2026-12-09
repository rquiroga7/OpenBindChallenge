#!/usr/bin/env python3
"""Cross-dock the 155 active-site unique public ligands on the 22-receptor ensemble."""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/bin/vinardock-26-10-4")
PARAM = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/param")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
AUTOBOX = ROOT / "runs/vinardock_26_10_dock/prep/autobox_ref_autobox.pdbt"
LIGANDS = ROOT / "analysis/crossdock_full/ligands"
RUNS = ROOT / "analysis/crossdock_full/runs"
ENSEMBLE = ROOT / "analysis/receptor_ensemble/altloc_receptors/altloc_ensemble.json"


def receptors():
    data = json.loads(ENSEMBLE.read_text())
    return [(Path(item["pdbt_path"]).stem, Path(item["pdbt_path"])) for item in data]


def run_one(name: str, pdbt: Path, threads: int) -> None:
    run_dir = RUNS / name
    out = run_dir / "DOCK"
    config = run_dir / "config.txt"
    run_dir.mkdir(parents=True, exist_ok=True)
    config.write_text("\n".join([
        f"--receptor {pdbt}", f"--ligand {LIGANDS}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {PARAM / 'dun2010bbdep.bin'}",
        f"--threads {threads}", "--conformations 20", "--calc_lig_rmsd",
        "--exhaustiveness dock",
        f"--autobox_ligand {AUTOBOX}", "--autobox 8", "--seed 42",
    ]) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            result = subprocess.run([str(BIN), "--config", str(config)],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            print(f"{name}: dock failed")
            return
    rows = list(csv.DictReader((out / "log.csv").open()))
    poses = run_dir / "poses"
    poses.mkdir(exist_ok=True)
    for row in rows:
        ligand = row["Ligand"]
        dest = poses / f"{ligand}.pdb"
        if dest.is_file():
            continue
        source = out / ligand[:2] / ligand / f"{ligand}.pdbt"
        if not source.is_file():
            continue
        subprocess.run([str(OBABEL), "-ipdbt", str(source), "-O", str(dest),
                        "-f", "1", "-l", "1"], check=True, capture_output=True)
    print(f"{name}: {len(rows)} ligands, {len(list(poses.glob('*.pdb')))} poses")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="*", default=[])
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    items = receptors()
    if args.only:
        items = [item for item in items if item[0] in set(args.only)]
    print(f"cross-docking {len(items)} receptors on {len(list(LIGANDS.glob('*.pdbt')))} ligands")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda item: run_one(item[0], item[1], args.threads), items))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
