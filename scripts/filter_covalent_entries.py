#!/usr/bin/env python3
"""Remove entries whose small-molecule ligand is covalently linked to the protein.

Covalent links are taken from PDB LINK records, matched to the ligand inventory
(analysis/pdb_holo/all_ligands.csv) and restricted to bonding distances <=2.0 A
so metal coordination and hydrogen bonds are not counted as covalent.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PDB_DIR = Path("/tmp/opencode/pdb_holo")
IDS = ROOT / "data/pdb_holo_ids.txt"
INVENTORY = ROOT / "analysis/pdb_holo/all_ligands.csv"
OUT = ROOT / "analysis/pdb_holo"

WATER = {"HOH", "WAT", "DOD"}
IONS = {"NA", "CL", "MG", "ZN", "CA", "K", "MN", "FE", "CU", "CO", "NI",
        "CD", "HG", "SO4", "PO4", "NO3", "ACT", "GOL", "EDO", "PEG", "PGE",
        "PG4", "1PE", "MPD", "DMS", "FMT", "ACE", "TRS", "HEP", "MES",
        "EPE", "BOG", "LDA", "SDS", "NH4", "CIT", "TAR", "MAL", "SIN",
        "FLC", "CAC", "IPA"}


def parse_link(line: str):
    try:
        res1 = line[17:20].strip()
        chain1 = line[21].strip()
        seq1 = int(line[22:26])
        name1 = line[12:16].strip()
        res2 = line[47:50].strip()
        chain2 = line[51].strip()
        seq2 = int(line[52:56])
        name2 = line[42:46].strip()
        dist = float(line[73:78])
    except (ValueError, IndexError):
        return None
    return (name1, res1, chain1, seq1, name2, res2, chain2, seq2, dist)


def main() -> int:
    ids = [line.strip() for line in IDS.read_text().splitlines() if line.strip()]
    inventory = pd.read_csv(INVENTORY)
    ligands = {
        (row.pdb, row.resname, row.chain.strip(), int(row.resseq))
        for row in inventory.itertuples()
    }
    links = []
    covalent_entries = set()
    for pdb in ids:
        path = PDB_DIR / f"{pdb}.pdb"
        if not path.is_file():
            print(f"missing {pdb}")
            continue
        for line in path.read_text(errors="replace").splitlines():
            if not line.startswith("LINK"):
                continue
            parsed = parse_link(line)
            if parsed is None:
                continue
            name1, res1, chain1, seq1, name2, res2, chain2, seq2, dist = parsed
            if dist > 2.0:
                continue
            ligand1 = (pdb, res1, chain1, seq1) in ligands
            ligand2 = (pdb, res2, chain2, seq2) in ligands
            if ligand1 == ligand2:
                continue
            if ligand1:
                ligand_side, protein_side = (name1, res1, chain1, seq1), (name2, res2, chain2, seq2)
            else:
                ligand_side, protein_side = (name2, res2, chain2, seq2), (name1, res1, chain1, seq1)
            if protein_side[1] in WATER or protein_side[1] in IONS:
                continue
            links.append({
                "pdb": pdb, "ligand_resname": ligand_side[1],
                "ligand_chain": ligand_side[2], "ligand_resseq": ligand_side[3],
                "ligand_atom": ligand_side[0], "protein_resname": protein_side[1],
                "protein_chain": protein_side[2], "protein_resseq": protein_side[3],
                "protein_atom": protein_side[0], "distance": dist,
            })
            covalent_entries.add(pdb)

    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "covalent_links.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(links[0]) if links else
                                ["pdb", "ligand_resname", "ligand_chain",
                                 "ligand_resseq", "ligand_atom", "protein_resname",
                                 "protein_chain", "protein_resseq", "protein_atom",
                                 "distance"])
        writer.writeheader()
        writer.writerows(links)

    noncovalent = [pdb for pdb in ids if pdb not in covalent_entries]
    (ROOT / "data/pdb_holo_ids_covalent.txt").write_text(
        "\n".join(sorted(covalent_entries)) + "\n")
    (ROOT / "data/pdb_holo_ids_noncovalent.txt").write_text(
        "\n".join(noncovalent) + "\n")
    print(f"entries: {len(ids)}")
    print(f"covalent entries removed: {len(covalent_entries)}")
    print(f"noncovalent entries kept: {len(noncovalent)}")
    print(f"covalent links: {len(links)}")
    print("removed:", ", ".join(sorted(covalent_entries)))
    if links:
        print("\nexamples:")
        for row in links[:15]:
            print(f"  {row['pdb']} {row['ligand_resname']} {row['ligand_chain']}"
                  f"{row['ligand_resseq']} {row['ligand_atom']} - "
                  f"{row['protein_resname']} {row['protein_chain']}"
                  f"{row['protein_resseq']} {row['protein_atom']} "
                  f"{row['distance']:.2f} A")
    print(f"\nwrote {OUT / 'covalent_links.csv'}, "
          f"{ROOT / 'data/pdb_holo_ids_noncovalent.txt'}, and "
          f"{ROOT / 'data/pdb_holo_ids_covalent.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
