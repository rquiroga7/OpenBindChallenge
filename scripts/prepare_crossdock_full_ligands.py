#!/usr/bin/env python3
"""Prepare the 155 active-site unique public ligands for 29HN-frame cross-docking.

Uses the existing 29HN-frame ligand PDBs where available and regenerates the
missing ones from the source PDB (the local /tmp cache was cleared, so the
required source entries were re-downloaded).
"""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import scan_pdb_holo as scan  # noqa: E402

SRC = Path("/tmp/opencode/pdb_holo")
OUT = ROOT / "analysis/crossdock_full"
OLD = ROOT / "analysis/pdb_holo/ligands"
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"


def write_group(atoms, dest: Path, resname: str, chain: str, resseq: int):
    lines = []
    for index, (name, element, xyz) in enumerate(atoms, 1):
        value = (element or "").strip().upper()
        if not value:
            stripped = name.strip()
            value = stripped[0].upper() if stripped and stripped[0].isalpha() else "C"
        lines.append(f"HETATM{index:5d} {name:<4s} {resname:>3s} {chain}"
                     f"{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                     f"  1.00  0.00          {value:>2s}")
    dest.write_text("\n".join(lines) + "\nEND\n")


def generate_from_source(row, ref_ca) -> Path | None:
    path = SRC / f"{row.pdb}.pdb"
    if not path.is_file():
        return None
    try:
        _, _, _, ca, het, _ = scan.parse_pdb(path)
    except Exception:
        return None
    key = (row.resname, row.chain, int(row.resseq))
    atoms = het.get(key)
    if not atoms:
        return None
    shared = sorted(set(ca) & set(ref_ca))
    if len(shared) < 30:
        return None
    mobile = np.array([ca[k] for k in shared])
    reference = np.array([ref_ca[k] for k in shared])
    rotation, mc, rc = scan.kabsch(mobile, reference)
    transformed = [(name, element, rotation @ (xyz - mc) + rc)
                   for name, element, xyz in atoms]
    dest = OUT / "crystal" / f"{row.pub}.pdb"
    write_group(transformed, dest, row.resname, row.chain, int(row.resseq))
    return dest


def main() -> int:
    u = pd.read_csv(ROOT / "analysis/pdb_holo/all_ligands_unique.csv")
    u = u[u.has_boron == 0].reset_index(drop=True)
    u["pub"] = [f"lig_{index:03d}" for index in range(len(u))]
    sel = u[(u.aligned == 1)
            & (pd.to_numeric(u.min_dist_pocket, errors="coerce") <= 12)].copy()
    print(f"active-site unique ligands: {len(sel)}")

    for path in (OUT / "crystal", OUT / "ligands"):
        path.mkdir(parents=True, exist_ok=True)
    _, _, _, ref_ca, _, _ = scan.parse_pdb(ROOT / "data/29HN.pdb")

    mapping = []
    for _, row in sel.iterrows():
        old = OLD / f"{row.pdb}_{row.resname}_{row.chain}{int(row.resseq)}.pdb"
        if old.is_file():
            crystal = old
            source = "existing"
        else:
            generated = generate_from_source(row, ref_ca)
            if generated is None:
                print(f"  skip {row.pub} {row.pdb} {row.resname}: source missing")
                continue
            crystal = generated
            source = "generated"
        pdbt = OUT / "ligands" / f"{row.pub}.pdbt"
        result = subprocess.run([str(OBABEL), str(crystal), "-O", str(pdbt), "-p7.4"],
                                capture_output=True, text=True)
        if result.returncode != 0 or not pdbt.is_file():
            print(f"  skip {row.pub}: PDBT prep failed")
            continue
        mapping.append({
            "pub": row.pub, "pdb": row.pdb, "resname": row.resname,
            "chain": row.chain, "resseq": int(row.resseq),
            "heavy_atoms": int(row.heavy_atoms), "smiles": row.smiles,
            "crystal_pdb": str(crystal.relative_to(ROOT)),
            "source": source,
        })

    with (OUT / "ligands.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(mapping[0]))
        writer.writeheader()
        writer.writerows(mapping)
    print(f"prepared {len(mapping)} ligands ({sum(m['source'] == 'generated' for m in mapping)} regenerated)")
    print(f"wrote {OUT / 'ligands.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
