#!/usr/bin/env python3
"""Build altloc-separated receptor states for 29HN and the ensemble medoids."""
from __future__ import annotations

import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_receptor_ensemble as ens  # noqa: E402

OUT = ROOT / "analysis/receptor_ensemble/altloc_receptors"


def parse_all(path: Path):
    """{(chain,resseq,icode,resname): {atom: [(altloc, xyz)]}}"""
    atoms = defaultdict(lambda: defaultdict(list))
    ca = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        key = (line[21], int(line[22:26]), line[26], line[17:20].strip())
        name = line[12:16].strip()
        alt = line[16] if line[16].strip() else " "
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        atoms[key][name].append((alt, xyz))
        if name == "CA" and alt in (" ", "A"):
            ca[key] = xyz
    return atoms, ca


def write_state(pdb: str, atoms, assignment, rotation, mc, rc, ref_atoms,
                letter: str, out_dir: Path):
    ref_fields = ens.reference_fields(ens.REF)
    lines = []
    for ref_chain in ("A", "B"):
        for ref_key in sorted((k for k in ref_atoms if k[0] == ref_chain),
                              key=lambda k: (k[1], k[2])):
            chain, resseq, icode, resname = ref_key
            mobile_chain = dict(assignment)[ref_chain]
            mobile_key = (mobile_chain, resseq, icode, resname)
            if mobile_key not in atoms:
                continue
            for name in ref_atoms[ref_key]:
                if name.startswith("H"):
                    continue
                variants = atoms[mobile_key].get(name)
                if not variants:
                    continue
                chosen = None
                # prefer the requested altloc; otherwise use the blank copy
                for alt, xyz in variants:
                    if alt == letter:
                        chosen = xyz
                        break
                if chosen is None:
                    for alt, xyz in variants:
                        if alt == " ":
                            chosen = xyz
                            break
                if chosen is None:
                    continue
                xyz = rotation @ (np.array(chosen) - mc) + rc
                field = ref_fields[(ref_chain, resseq, icode, resname, name)]
                lines.append(
                    f"ATOM  {len(lines)+1:5d} {field['name_field']} {resname:>3s} "
                    f"{chain}{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                    f"  1.00  0.00          {field['element']}")
        lines.append("TER")
    lines.append("END")
    out_dir.mkdir(parents=True, exist_ok=True)
    tag = letter if letter != " " else "A"
    out_pdb = out_dir / f"{pdb}_{tag}.pdb"
    out_pdbt = out_dir / f"{pdb}_{tag}.pdbt"
    out_pdb.write_text("\n".join(lines) + "\n")
    subprocess.run([str(ens.OBABEL), str(out_pdb), "-O", str(out_pdbt),
                    "-xr", "-xc"], check=True, capture_output=True)
    return out_pdb, out_pdbt


def main() -> int:
    ref_atoms, ref_ca = ens.parse_pdb(ens.REF)
    medoids = ["29HN", "5H6V", "6KK5", "7H26", "7H2R", "7HOO", "7IAS", "7ZYS", "9QSP"]
    receptors = []
    for pdb in medoids:
        path = ens.REF if pdb == "29HN" else ens.PDB_DIR / f"{pdb}.pdb"
        atoms, ca = parse_all(path)
        letters = sorted({alt for key, names in atoms.items()
                          for name, variants in names.items()
                          for alt, _ in variants if alt != " "})
        if not letters:
            letters = [" "]
        for letter in letters:
            # align using the A/blank CA atoms
            selected_ca = {}
            for key, variants in atoms.items():
                if key in ca:
                    selected_ca[key] = ca[key]
            if pdb == "29HN":
                selected = ens.best_pair(ref_ca, selected_ca)
            else:
                selected = ens.best_pair(ref_ca, selected_ca)
            if selected is None:
                print(f"skip {pdb}_{letter}: no alignment")
                continue
            _, _, assignment, rotation, mc, rc = selected
            out_pdb, out_pdbt = write_state(
                pdb, atoms, assignment, rotation, mc, rc, ref_atoms, letter, OUT)
            receptors.append({"pdb": pdb, "letter": letter,
                              "pdb_path": str(out_pdb), "pdbt_path": str(out_pdbt)})
            print(f"wrote {out_pdb}")
    (OUT / "altloc_ensemble.json").write_text(json.dumps(receptors, indent=2) + "\n")
    print(f"receptors: {len(receptors)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
