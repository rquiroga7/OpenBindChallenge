#!/usr/bin/env python3
"""Build the OpenBind Blind Challenge 1 submission zip from a vinardock run.

Each ``analysis/<ligand>_complex.pdb`` written by the vinardock-skill
pipeline is copied to ``<ligand>.pdb`` with:

* its ligand residue renamed to ``LIG`` on chain C, residue 1;
* ligand hydrogens removed (the challenge validator's RDKit template
  matching rejects the pH-7.4 protonated N-H valence);
* every atom serial renumbered sequentially (the pipeline concatenates
  receptor and ligand, both of which start at serial 1).

The resulting directory is zipped and can be checked with the challenge's
own validator.

Usage:
    python3 scripts/build_submission.py --run_dir runs/zika_v1_std_s42 \
        --out submission/v1
"""
from __future__ import annotations

import argparse
import json
import sys
import zipfile
from pathlib import Path


def is_hydrogen(line: str) -> bool:
    return line[76:78].strip().upper() == "H"


def split_complex(complex_path: Path):
    """Return (protein_lines, ligand_lines) from a pipeline complex PDB."""
    lines = complex_path.read_text().splitlines()
    protein_chains = {line[21:22] for line in lines if line.startswith("ATOM  ")}
    protein = []
    ligand = []
    for line in lines:
        if line.startswith("ATOM  "):
            protein.append(line)
        elif line.startswith("HETATM"):
            chain = line[21:22]
            if chain and chain not in protein_chains:
                ligand.append(line)
            else:
                # A HETATM on a protein chain is kept as-is rather than
                # silently dropped.
                protein.append(line)
    return protein, ligand


def ligand_conect(ligand_pdb: Path, old_to_new: dict[int, int]):
    """Return CONECT lines for heavy-atom bonds, renumbered.

    ``ligand_pdb`` is the pipeline's ``analysis/<name>_ligand.pdb``; its
    atom serials match the ligand lines in the complex.  ``old_to_new``
    maps those serials to the renumbered serials in the submission.
    """
    bonds = []
    for line in ligand_pdb.read_text().splitlines():
        if not line.startswith("CONECT"):
            continue
        fields = line[6:].split()
        if len(fields) < 2:
            continue
        try:
            src = int(fields[0])
            dsts = [int(x) for x in fields[1:]]
        except ValueError:
            continue
        for dst in dsts:
            if src in old_to_new and dst in old_to_new:
                a, b = old_to_new[src], old_to_new[dst]
                if a < b:
                    bonds.append((a, b))
    return sorted(set(bonds))


def renumber(line: str, serial: int) -> str:
    line = line.ljust(80)
    return line[:6] + f"{serial:5d}" + line[11:]


def write_ligand_complex(src: Path, dest: Path) -> None:
    protein, ligand = split_complex(src)
    if not ligand:
        raise ValueError(f"{src}: no ligand HETATM records found")

    ligand_pdb = src.with_name(src.name.replace("_complex.pdb", "_ligand.pdb"))

    serial = len(protein)
    old_to_new = {}
    fixed = []
    for line in ligand:
        line = line.ljust(80)
        old_serial = int(line[6:11])
        if is_hydrogen(line):
            continue
        serial += 1
        old_to_new[old_serial] = serial
        # record(1-6) serial..altLoc(7-17) resName(18-20) space(21)
        # chain(22) resSeq(23-26) rest
        line = "HETATM" + line[6:17] + "LIG" + line[20] + "C" + "   1" + line[26:]
        fixed.append(renumber(line, serial))

    out = []
    for index, line in enumerate(protein, 1):
        out.append(renumber(line, index))
    out.append("TER")
    out.extend(fixed)

    if ligand_pdb.is_file():
        for a, b in ligand_conect(ligand_pdb, old_to_new):
            out.append(f"CONECT{a:5d}{b:5d}")
    out.append("END")
    dest.write_text("\n".join(out) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run_dir", type=Path,
                        help="single run directory with an analysis/ tree")
    parser.add_argument("--selection", type=Path,
                        help="selection.json produced by scripts/select_poses.py")
    parser.add_argument("--out", type=Path, required=True,
                        help="directory for individual <ligand>.pdb files")
    parser.add_argument("--zip", type=Path, default=None,
                        help="zip path (default: <out>.zip)")
    args = parser.parse_args()
    if bool(args.run_dir) == bool(args.selection):
        raise SystemExit("give exactly one of --run_dir or --selection")

    if args.selection:
        selection = json.loads(args.selection.read_text())
        sources = []
        for name, entry in sorted(selection["ligands"].items()):
            src = Path(entry["run"]) / "analysis" / f"{name}_complex.pdb"
            if not src.is_file():
                raise SystemExit(f"missing selected complex: {src}")
            sources.append((name, src))
    else:
        complexes = sorted((args.run_dir / "analysis").glob("*_complex.pdb"))
        if not complexes:
            raise SystemExit(f"no complexes under {args.run_dir / 'analysis'}")
        sources = [(src.name[: -len("_complex.pdb")], src) for src in complexes]

    args.out.mkdir(parents=True, exist_ok=True)
    names = []
    for name, src in sources:
        write_ligand_complex(src, args.out / f"{name}.pdb")
        names.append(name)

    zip_path = args.zip or args.out.with_suffix(".zip")
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for name in names:
            zf.write(args.out / f"{name}.pdb", arcname=f"{name}.pdb")

    print(f"wrote {len(names)} PDB files to {args.out}")
    print(f"wrote {zip_path} ({zip_path.stat().st_size / 1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
