#!/usr/bin/env python3
"""Build one ChimeraX session per heavy-atom size bin.

All scoring-failure complexes in a bin are superposed onto 29HN, translated
into a grid, and shown together.  Only the in-frame (no-alignment) pose RMSD is
reported, since conformation is not the question.
"""
from __future__ import annotations

import csv
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import scan_pdb_holo as scan  # noqa: E402

GALLERY = ROOT / "analysis/redock_full/misdocking_gallery_scoring"
GROUP_PDBS = GALLERY / "group_pdbs"
SESSIONS = GALLERY / "sessions"
SCRIPTS = GALLERY / "chimerax"
CHIMERAX = Path.home() / ".local/bin/chimerax"
GRID_X = 78.0
GRID_Y = 78.0
NCOLS = 4


def parse_complex(path: Path):
    receptor, crystal, docked = [], [], []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("ATOM  "):
            receptor.append(line)
        elif line.startswith("HETATM"):
            if line[21] == "C":
                crystal.append(line)
            elif line[21] == "D":
                docked.append(line)
    return receptor, crystal, docked


def ca_map(lines):
    result = {}
    for line in lines:
        if line[12:16].strip() == "CA":
            result[(line[21], int(line[22:26]), line[26])] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def transform_line(line, rotation, mc, rc, offset):
    xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    xyz = rotation @ (xyz - mc) + rc - scan.POCKET + offset
    return line[:30] + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}" + line[54:]


def main() -> int:
    cases = pd.read_csv(GALLERY / "cases.csv")
    ref_ca = ca_map([line for line in (ROOT / "data/29HN.pdb").read_text().splitlines()
                     if line.startswith("ATOM  ")])
    for path in (GROUP_PDBS, SESSIONS, SCRIPTS):
        path.mkdir(parents=True, exist_ok=True)

    bin_tags = {"12": "12", "13-18": "13-18", "19-25": "19-25", ">=25": "ge25"}
    summary = []
    for bin_name, group in cases.groupby("bin", sort=False):
        tag = bin_tags[bin_name]
        out_dir = GROUP_PDBS / tag
        out_dir.mkdir(parents=True, exist_ok=True)
        models = []
        for index, row in group.reset_index(drop=True).iterrows():
            receptor, crystal, docked = parse_complex(
                GALLERY / "pdbs" / f"{row.pub}_complex.pdb")
            mobile_ca = ca_map(receptor)
            shared = sorted(set(mobile_ca) & set(ref_ca))
            if len(shared) >= 50:
                mobile = np.array([mobile_ca[k] for k in shared])
                reference = np.array([ref_ca[k] for k in shared])
                rotation, mc, rc = scan.kabsch(mobile, reference)
            else:
                rotation, mc, rc = np.eye(3), np.zeros(3), np.zeros(3)
            col, row_index = index % NCOLS, index // NCOLS
            offset = np.array([col * GRID_X, -row_index * GRID_Y, 0.0])
            lines = []
            for line in receptor + crystal + docked:
                lines.append(transform_line(line, rotation, mc, rc, offset))
            dest = out_dir / f"{row.pub}.pdb"
            dest.write_text("\n".join(lines) + "\nEND\n")
            models.append({
                "pub": row.pub, "pdb": row.pdb, "resname": row.resname,
                "heavy": int(row.heavy_atoms), "rmsd": float(row.big_box_obrms),
                "col": col, "row": row_index, "path": dest,
            })

        nrows = math.ceil(len(models) / NCOLS)
        commands = []
        for model in models:
            commands.append(f"open {model['path']}")
        for index, model in enumerate(models, 1):
            commands.extend([
                f"color #{index}/A,B gray",
                f"color #{index}/C green",
                f"color #{index}/D magenta",
                f"hide #{index}/A,B",
                f"select zone #{index}/C 5",
                "show sel & sidechain",
                "style sel & sidechain stick",
                "color sel & sidechain tan",
                f"show #{index}/C,D",
                f"style #{index}/C,D stick",
                f"size #{index}/C,D stickRadius 0.35",
            ])
        commands.extend([
            f'2dlabels create title text "{bin_name} heavy atoms | {len(models)} scoring failures | in-frame obrms (A)" color black xpos 0.02 ypos 0.96',
            '2dlabels create legend text "green = crystal ligand | magenta = big-box vinardock pose | tan = pocket side chains" color black xpos 0.02 ypos 0.92',
        ])
        for model in models:
            x = 0.04 + model["col"] * (0.92 / NCOLS)
            y = 0.84 - model["row"] * (0.76 / max(nrows, 1))
            commands.append(
                f'2dlabels create {model["pub"]} text "{model["pub"]} {model["pdb"]} {model["rmsd"]:.2f}" color black xpos {x:.3f} ypos {y:.3f}')
            summary.append({
                "bin": bin_name, "pub": model["pub"], "pdb": model["pdb"],
                "resname": model["resname"], "heavy_atoms": model["heavy"],
                "big_box_obrms": model["rmsd"],
                "session": f"group_{tag}.cxs",
            })
        commands.extend([
            "view",
            f"save {SESSIONS / ('group_' + tag + '.cxs')}",
            "quit",
        ])
        cxc = SCRIPTS / f"group_{tag}.cxc"
        cxc.write_text("\n".join(commands) + "\n")
        if CHIMERAX.is_file():
            try:
                result = subprocess.run([str(CHIMERAX), "--nogui", "--exit",
                                         "--script", str(cxc)],
                                        capture_output=True, text=True, timeout=240)
                if result.returncode != 0:
                    print(f"chimerax failed for {bin_name}: {result.stderr[-200:]}")
            except subprocess.TimeoutExpired:
                print(f"chimerax timeout for {bin_name}")
        print(f"{bin_name}: {len(models)} models -> group_{tag}.cxs")

    pd.DataFrame(summary).to_csv(GALLERY / "group_cases.csv", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
