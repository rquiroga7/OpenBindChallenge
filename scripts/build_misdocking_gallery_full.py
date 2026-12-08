#!/usr/bin/env python3
"""Build the big-box mis-docking gallery from the full 245-ligand redock misses.

For each selected miss the source receptor is kept in its original crystal
frame, the ligand is docked with a large box (autobox 8 A around the crystal
ligand), and the resulting pose is shown against the crystal pose in a
ChimeraX session.
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_misdocking_gallery as gal  # noqa: E402
import redock_public_native as base  # noqa: E402

OUT = ROOT / "analysis/redock_full/misdocking_gallery"
RUNS = ROOT / "analysis/redock_full/runs"
BIGBOX = ROOT / "analysis/redock_full/bigbox"
CHIMERAX = Path.home() / ".local/bin/chimerax"
OBRMS = Path("/tmp/opencode/obrms")
ENV = dict(os.environ, LD_LIBRARY_PATH="/usr/local/lib:/usr/lib/x86_64-linux-gnu")

# Diverse misses: correct conformer but translated, unsampled translation,
# and genuine conformational/placement failures.
CASES = [
    "lig_242",  # 9RGG A1J  9.26 A, aligned 1.14, best sampled 0.88
    "lig_130",  # 7HPD A1B  9.71 A, aligned 1.32, best sampled 2.65
    "lig_164",  # 7I9Z A1B  7.68 A, aligned 0.86, best sampled 0.92
    "lig_128",  # 7HPB A1B  8.96 A, aligned 0.74, best sampled 3.35
    "lig_061",  # 7GA7 ZW5  6.58 A, aligned 0.83, best sampled 1.45
    "lig_106",  # 7H2L TT3  6.01 A, aligned 0.68, best sampled 0.77
    "lig_108",  # 7H2N A1A  5.25 A, aligned 0.42, best sampled 0.63
    "lig_025",  # 5ZMS 2UE  3.50 A, aligned 1.23, largest centroid shift
    "lig_211",  # 7M1V YO1  8.43 A, aligned 2.77, best sampled 4.89
    "lig_227",  # 7ZLD IY3  8.43 A, aligned 5.00, best sampled 5.04
    "lig_226",  # 7ZLC IXU  7.90 A, aligned 2.63, best sampled 1.81
]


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


def run_bigbox(pub: str, pdb: str):
    tag = f"{pub}_{pdb}_A_pad1.2"
    redock = RUNS / tag
    receptor = ROOT / f"analysis/redock_native/receptors/{pdb}_A.pdbt"
    ligdir = redock / "lig"
    crystal = redock / "crystal.pdbt"
    crystal_pdb = redock / "crystal.pdb"
    if not (receptor.is_file() and ligdir.is_dir() and crystal.is_file()):
        return None, "missing inputs"
    run_dir = BIGBOX / f"{pub}_{pdb}"
    out = run_dir / "DOCK"
    config = run_dir / "config.txt"
    run_dir.mkdir(parents=True, exist_ok=True)
    config.write_text("\n".join([
        f"--receptor {receptor}", f"--ligand {ligdir}", f"--out {out}",
        "--scoring 2vinardo",
        f"--scoring.table {base.PARAM / 'param.24type.dat'}",
        f"--scoring.tableTxT {base.PARAM / 'param.24type.TxT.dat'}",
        f"--rotamer_lib {base.PARAM / 'dun2010bbdep.bin'}",
        "--threads 6", "--conformations 20", "--calc_lig_rmsd",
        "--exhaustiveness dock",
        f"--autobox_ligand {crystal}", "--autobox 8", "--seed 42",
    ]) + "\n")
    if not (out / "log.csv").is_file():
        with (run_dir / "vinardock.log").open("w") as stream:
            result = subprocess.run([str(base.BIN), "--config", str(config)],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode != 0:
            return None, "dock failed"
    try:
        log = list(csv.DictReader((out / "log.csv").open()))[0]
    except (IndexError, FileNotFoundError):
        return None, "no log"
    source = out / f"{log['Ligand']}.pdbt"
    if not source.is_file():
        source = out / log["Ligand"][:2] / log["Ligand"] / f"{log['Ligand']}.pdbt"
    if not source.is_file():
        return None, "no pose"
    pose = run_dir / "pose.pdb"
    subprocess.run([str(base.OBABEL), "-ipdbt", str(source), "-O", str(pose),
                    "-f", "1", "-l", "1"], check=True, capture_output=True)
    inframe, aligned = obrms_values(crystal_pdb, pose)
    return {"pose": pose, "crystal": crystal_pdb, "score": float(log["vinardo score (kcal/mol)"]),
            "obrms": inframe, "aligned": aligned}, None


def chimerax_script(case, pdb, resname, tight, big, big_aligned, diagnosis, gap,
                    session_dir):
    complex_pdb = OUT / "pdbs" / f"{case}_complex.pdb"
    lines = [
        f"open {complex_pdb}",
        "set bgColor white",
        "lighting full",
        "color #1/A,B gray",
        "color #1/C green",
        "color #1/D magenta",
        "style #1/A,B stick",
        "style #1/C,D stick",
        "size #1/C,D stickRadius 0.32",
        "select zone #1/C 5",
        "show sel & sidechain",
        "style sel & sidechain stick",
        "color sel & sidechain tan",
        f'2dlabels create rmsd text "big box obrms {big:.2f} A | obrms -m {big_aligned:.2f} A | tight box {tight:.2f} A" color black xpos 0.02 ypos 0.94',
        f'2dlabels create case text "{case} / {pdb} / {resname}" color black xpos 0.02 ypos 0.90',
        f'2dlabels create diag text "{diagnosis} (gap {gap:+.2f} kcal/mol)" color black xpos 0.02 ypos 0.86',
        '2dlabels create legend text "green = crystal ligand | magenta = big-box vinardock pose | tan = pocket side chains" color black xpos 0.02 ypos 0.82',
        "view #1/C",
        "zoom 1.5",
        f"save {session_dir / (case + '.cxs')}",
        "quit",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    metrics = pd.read_csv(ROOT / "analysis/redock_full/redock_full_metrics.csv")
    metrics = metrics.set_index("pub")
    diag = pd.read_csv(ROOT / "analysis/minimize_full/minimized_poses.csv")
    diag = diag.set_index("pub")
    pdbs = OUT / "pdbs"
    scripts = OUT / "chimerax"
    sessions = OUT / "sessions"
    for path in (pdbs, scripts, sessions):
        path.mkdir(parents=True, exist_ok=True)
    rows = []
    for case in CASES:
        if case not in metrics.index:
            print(f"skip {case}: not in metrics")
            continue
        row = metrics.loc[case]
        pdb = row.pdb
        big, error = run_bigbox(case, pdb)
        if big is None:
            print(f"skip {case}: {error}")
            continue
        receptor_path = ROOT / f"analysis/redock_native/receptors/{pdb}_A.pdb"
        receptor = gal.heavy_atoms(receptor_path)
        crystal = gal.heavy_atoms(big["crystal"])
        docked = gal.heavy_atoms(big["pose"])
        gal.write_complex(receptor, crystal, docked, pdbs / f"{case}_complex.pdb",
                          {"resname": "CRY", "chain": "C"},
                          {"resname": "DCK", "chain": "D"})
        diagnosis, gap = "", 0.0
        if case in diag.index:
            diagnosis = str(diag.loc[case].diagnosis).split("(")[0].strip()
            gap = float(diag.loc[case].energy_gap_min_minus_docked)
        (scripts / f"{case}.cxc").write_text(
            chimerax_script(case, pdb, row.resname, row.obrms_inframe,
                            big["obrms"], big["aligned"], diagnosis, gap, sessions))
        if CHIMERAX.is_file():
            try:
                result = subprocess.run([str(CHIMERAX), "--nogui", "--exit", "--script",
                                         str(scripts / f"{case}.cxc")],
                                        capture_output=True, text=True, timeout=180)
            except subprocess.TimeoutExpired:
                print(f"  chimerax timeout for {case}")
                result = None
            if result.returncode != 0:
                print(f"  chimerax failed for {case}: {result.stderr[-160:]}")
        rows.append({
            "case": case, "pdb": pdb, "resname": row.resname,
            "heavy_atoms": int(row.heavy_atoms),
            "tight_box_obrms": round(float(row.obrms_inframe), 2),
            "tight_box_aligned": round(float(row.obrms_aligned), 2)
            if pd.notna(row.obrms_aligned) else "",
            "big_box_obrms": round(big["obrms"], 2) if big["obrms"] is not None else "",
            "big_box_aligned": round(big["aligned"], 2) if big["aligned"] is not None else "",
            "big_box_score": big["score"],
            "diagnosis": diagnosis,
            "energy_gap_min_minus_docked": round(gap, 2),
        })
        print(f"{case} {pdb} {row.resname}: tight {row.obrms_inframe:.2f} | "
              f"big {big['obrms']:.2f} | big aligned {big['aligned']:.2f}")
    if rows:
        with (OUT / "cases.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
