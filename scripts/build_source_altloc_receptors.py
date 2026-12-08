#!/usr/bin/env python3
"""Build altloc-separated receptor states for any set of holo structures.

Every receptor is superposed into the 29HN frame, keeps the 29HN atom names and
element fields, and is written as one PDB/PDBT per altloc letter.  Ligands in
``analysis/pdb_holo/ligands`` are already in the same frame, so a crystal pose
can be used directly as an autobox reference.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_receptor_ensemble as ens  # noqa: E402
import build_altloc_receptors as alt  # noqa: E402


def states_for(pdb: str, out_dir: Path, ref_atoms, ref_ca):
    path = ens.REF if pdb == "29HN" else ens.PDB_DIR / f"{pdb}.pdb"
    if not path.is_file():
        return []
    atoms, ca = alt.parse_all(path)
    letters = sorted({letter for names in atoms.values()
                      for variants in names.values()
                      for letter, _ in variants if letter != " "})
    if not letters:
        letters = [" "]
    selected = ens.best_pair(ref_ca, ca)
    if selected is None:
        return []
    _, _, assignment, rotation, mc, rc = selected
    written = []
    for letter in letters:
        out_pdb, out_pdbt = alt.write_state(
            pdb, atoms, assignment, rotation, mc, rc, ref_atoms, letter, out_dir)
        written.append({"pdb": pdb, "letter": letter.strip() or "A",
                        "pdb_path": str(out_pdb), "pdbt_path": str(out_pdbt)})
    return written


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path,
                        default=ROOT / "analysis/receptor_ensemble/source_altloc_receptors")
    parser.add_argument("--from-public-map", action="store_true",
                        help="build every source PDB in the public ligand map")
    parser.add_argument("--pdbs", nargs="*", default=[])
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    pdbs = list(args.pdbs)
    if args.from_public_map:
        mapping = csv.DictReader(
            (ROOT / "analysis/receptor_ensemble/public_ligand_map_supported.csv").open())
        pdbs.extend(sorted({row["source_pdb"] for row in mapping if row["supported"] == "True"}))
    pdbs = sorted(set(pdbs))

    ref_atoms, ref_ca = ens.parse_pdb(ens.REF)
    receptors = []
    for pdb in pdbs:
        written = states_for(pdb, args.out, ref_atoms, ref_ca)
        if not written:
            print(f"skip {pdb}: no alignment")
            continue
        receptors.extend(written)
        print(f"{pdb}: {', '.join(item['letter'] for item in written)}")
    (args.out / "source_altloc_ensemble.json").write_text(
        json.dumps(receptors, indent=2) + "\n")
    print(f"wrote {len(receptors)} receptor states for {len(pdbs)} PDBs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
