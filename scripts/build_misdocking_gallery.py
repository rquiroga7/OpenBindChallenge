#!/usr/bin/env python3
"""Build a ChimeraX gallery of big-box vinardock mis-docking on reference receptors.

Each case gets standalone receptor/crystal/docked PDBs, a combined complex PDB,
a ChimeraX command file and (when ChimeraX is available) a saved .cxs session.
The docked pose is the production big-box result (autobox 8 on the production
reference), not the tight 1.2 A redocking box.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/redock_native/misdocking_gallery"
RUNS = Path("/tmp/opencode/bigbox_gallery")
CHIMERAX = Path.home() / ".local/bin/chimerax"
OBRMS = Path("/tmp/opencode/obrms")

CASES = [
    ("pub_032", "Pure translation: the docked conformation is identical "
                 "(aligned RMSD 0.00 A) but the ligand is shifted ~4.5 A."),
    ("pub_051", "Pure translation: aligned RMSD 0.00 A, shifted ~4.3 A."),
    ("pub_005", "Translation with a tiny rotation: aligned RMSD 0.09 A, "
                 "shifted ~4.6 A."),
    ("pub_020", "Moves to a second pocket: in-frame RMSD 10.7 A; the centroid "
                 "drops from z~17 to z~7.5 while the conformation is retained."),
    ("pub_048", "Moves to a second pocket: in-frame RMSD 10.3 A, aligned "
                 "RMSD 0.41 A."),
    ("pub_052", "Large ligand shifted ~9.7 A; most of the conformation is "
                 "retained (aligned RMSD 1.28 A)."),
    ("pub_151", "Shifted ~6.5 A in the same groove (aligned RMSD 1.45 A)."),
    ("pub_030", "Shifted ~3.9 A in the same pocket."),
    ("pub_137", "40-heavy-atom ligand: genuine conformational and placement "
                 "failure (aligned RMSD 5.55 A)."),
    ("pub_046", "Control: the big box still finds the crystal pose (1.88 A)."),
]


def heavy_atoms(path: Path):
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[76:78].strip().upper() == "H":
            continue
        atoms.append(line)
    return atoms


def parse_xyz(lines):
    result = {}
    for line in lines:
        name = line[12:16].strip()
        result[name] = np.array([float(line[30:38]), float(line[38:46]),
                                 float(line[46:54])])
    return result


def kabsch_rmsd(a, b):
    common = sorted(set(a) & set(b))
    if len(common) < 3:
        return None
    P = np.array([a[n] for n in common])
    C = np.array([b[n] for n in common])
    pc, cc = P.mean(0), C.mean(0)
    u, _, vt = np.linalg.svd((P - pc).T @ (C - cc))
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, sign]) @ u.T
    return float(np.sqrt(np.mean(np.sum(((P - pc) @ rotation.T + cc - C) ** 2, axis=1))))


def in_frame_rmsd(a, b):
    common = sorted(set(a) & set(b))
    if len(common) < 0.7 * max(len(a), len(b)):
        return None
    diff = np.array([a[n] - b[n] for n in common])
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def rewrite_ligand(lines, resname, chain, serial_start=1):
    out = []
    for index, line in enumerate(lines, serial_start):
        atom_name = line[12:16]
        element = line[76:78].strip()
        if not element:
            stripped = atom_name.strip()
            element = stripped[0] if stripped and stripped[0].isalpha() else "C"
        out.append(f"HETATM{index:5d} {atom_name} {resname:>3s} {chain}"
                   f"{line[22:27]}   {line[30:38]}{line[38:46]}{line[46:54]}"
                   f"  1.00  0.00          {element.upper():>2s}")
    return out


def obrms_values(crystal: Path, pose: Path):
    """Return (no-alignment, aligned) RMSD from Open Babel obrms."""
    env = dict(os.environ, LD_LIBRARY_PATH="/usr/local/lib:/usr/lib/x86_64-linux-gnu")

    def run(flag):
        command = [str(OBRMS)] + ([flag] if flag else []) + [str(crystal), str(pose)]
        result = subprocess.run(command, capture_output=True, text=True, env=env)
        for line in result.stdout.splitlines():
            if line.startswith("RMSD"):
                try:
                    value = float(line.rsplit(None, 1)[-1])
                except ValueError:
                    return None
                return value if value != float("inf") else None
        return None

    return run(None), run("-m")


def max_serial(lines):
    value = 0
    for line in lines:
        try:
            value = max(value, int(line[6:11]))
        except ValueError:
            pass
    return value


def write_complex(receptor, crystal, docked, dest, crystal_info, docked_info):
    lines = []
    for line in receptor:
        lines.append(line)
    lines.append("TER")
    offset = max_serial(receptor)
    lines.extend(rewrite_ligand(crystal, "CRY", "C", offset + 1))
    lines.append("TER")
    offset = max_serial(lines)
    lines.extend(rewrite_ligand(docked, "DCK", "D", offset + 1))
    lines.append("END")
    dest.write_text("\n".join(lines) + "\n")
    (dest.parent / f"{dest.stem}_crystal.pdb").write_text(
        "\n".join(rewrite_ligand(crystal, "CRY", "C", 1)) + "\nEND\n")
    (dest.parent / f"{dest.stem}_docked.pdb").write_text(
        "\n".join(rewrite_ligand(docked, "DCK", "D", 1)) + "\nEND\n")
    (dest.parent / f"{dest.stem}_receptor.pdb").write_text(
        "\n".join(receptor) + "\nEND\n")


def chimerax_script(case, name, rmsd, aligned, note, session_dir):
    complex_pdb = OUT / "pdbs" / f"{case}_complex.pdb"
    rmsd_text = f"obrms {rmsd:.2f} A (no align) | obrms -m {aligned:.2f} A"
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
        f'2dlabels create rmsd text "{rmsd_text}" color black xpos 0.02 ypos 0.94',
        f'2dlabels create case text "{case} / {name}" color black xpos 0.02 ypos 0.90',
        '2dlabels create legend text "green = crystal ligand | magenta = vinardock pose | tan = pocket side chains" color black xpos 0.02 ypos 0.86',
        "view #1/C",
        "zoom 1.5",
        f"save {session_dir / (case + '.cxs')}",
        "quit",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", default="", help="comma-separated pub ids")
    parser.add_argument("--no-sessions", action="store_true")
    args = parser.parse_args()
    wanted = {item.strip() for item in args.only.split(",") if item.strip()}

    pdbs = OUT / "pdbs"
    scripts = OUT / "chimerax"
    sessions = OUT / "sessions"
    for path in (pdbs, scripts, sessions):
        path.mkdir(parents=True, exist_ok=True)

    mapping = pd.read_csv(ROOT / "analysis/receptor_ensemble/public_ligand_map_supported.csv")
    mapping = mapping[mapping.supported == True]

    rows = []
    for pub, note in CASES:
        if wanted and pub not in wanted:
            continue
        row = mapping[mapping.public_id == pub].iloc[0]
        pdb = row.source_pdb
        run = RUNS / f"{pub}_{pdb}_A"
        pose = run / "pose.pdb"
        receptor_path = ROOT / f"analysis/receptor_ensemble/source_altloc_receptors/{pdb}_A.pdb"
        crystal_path = ROOT / row.crystal_pose
        if not pose.is_file() or not receptor_path.is_file() or not crystal_path.is_file():
            print(f"skip {pub}: missing inputs")
            continue
        receptor = heavy_atoms(receptor_path)
        crystal = heavy_atoms(crystal_path)
        docked = heavy_atoms(pose)
        case = f"{pub}_{pdb}"
        write_complex(receptor, crystal, docked, pdbs / f"{case}_complex.pdb",
                      {"resname": "CRY", "chain": "C"},
                      {"resname": "DCK", "chain": "D"})
        crystal_xyz = parse_xyz(crystal)
        docked_xyz = parse_xyz(docked)
        rmsd = in_frame_rmsd(docked_xyz, crystal_xyz)
        aligned = kabsch_rmsd(docked_xyz, crystal_xyz)
        obrms_inframe, obrms_aligned = obrms_values(crystal_path, pose)
        if obrms_inframe is not None:
            rmsd = obrms_inframe
        if obrms_aligned is not None:
            aligned = obrms_aligned
        script = chimerax_script(case, pdb, rmsd, aligned, note, sessions)
        (scripts / f"{case}.cxc").write_text(script)
        if not args.no_sessions and CHIMERAX.is_file():
            try:
                result = subprocess.run([str(CHIMERAX), "--nogui", "--exit", "--script",
                                         str(scripts / f"{case}.cxc")],
                                        capture_output=True, text=True, timeout=180)
            except subprocess.TimeoutExpired:
                print(f"  chimerax timeout for {case}")
                result = None
            if result.returncode != 0:
                print(f"  chimerax failed for {case}: {result.stderr[-200:]}")
        # provenance
        case_run = OUT / "runs" / case
        case_run.mkdir(parents=True, exist_ok=True)
        for filename in ("config.txt", "log.csv"):
            if (run / filename).is_file():
                shutil.copyfile(run / filename, case_run / filename)
        rows.append({
            "case": case,
            "public_id": pub,
            "source_pdb": pdb,
            "ligand": row.ligand,
            "heavy_atoms": int(row.heavy_atoms),
            "in_frame_rmsd": round(rmsd, 2),
            "aligned_rmsd": round(aligned, 2),
            "note": note,
        })
        print(f"{case}: in-frame {rmsd:.2f} A, aligned {aligned:.2f} A")

    if rows:
        with (OUT / "cases.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
