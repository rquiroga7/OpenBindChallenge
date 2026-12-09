#!/usr/bin/env python3
"""Validate every cross-docking ligand PDBT with a one-ligand score-only run."""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/bin/vinardock-26-10-4")
PARAM = Path("/home/rquiroga/2vinardo_code/Vinardock-26-10/Vinardock/param")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
AUTOBOX = ROOT / "runs/vinardock_26_10_dock/prep/autobox_ref_autobox.pdbt"
LIGANDS = ROOT / "analysis/crossdock_full/ligands"
BAD = ROOT / "analysis/crossdock_full/ligands_bad"
TEMP = Path("/tmp/opencode/validate_lig")
RECEPTOR = ROOT / "analysis/receptor_ensemble/altloc_receptors/29HN_A.pdbt"


def validate(path: Path) -> tuple[str, bool]:
    work = TEMP / path.stem
    ligdir = work / "lig"
    ligdir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(path, ligdir / path.name)
    out = work / "DOCK"
    config = work / "config.txt"
    config.write_text("\n".join([
        f"--receptor {RECEPTOR}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {PARAM / 'dun2010bbdep.bin'}",
        "--threads 1", "--score_only",
        f"--autobox_ligand {AUTOBOX}", "--autobox 8",
    ]) + "\n")
    result = subprocess.run([str(BIN), "--config", str(config)],
                            capture_output=True, text=True)
    return path.stem, result.returncode == 0 and (out / "log.csv").is_file()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    BAD.mkdir(parents=True, exist_ok=True)
    TEMP.mkdir(parents=True, exist_ok=True)
    ligands = sorted(LIGANDS.glob("*.pdbt"))
    print(f"validating {len(ligands)} ligand PDBTs")
    bad = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, ok in pool.map(validate, ligands):
            if not ok:
                bad.append(name)
    for name in bad:
        shutil.move(str(LIGANDS / f"{name}.pdbt"), str(BAD / f"{name}.pdbt"))
    with (ROOT / "analysis/crossdock_full/ligand_validation.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["pub", "status"])
        for path in ligands:
            writer.writerow([path.stem, "bad" if path.stem in bad else "ok"])
    print(f"valid: {len(ligands) - len(bad)}  bad: {len(bad)}")
    print("bad:", bad)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
