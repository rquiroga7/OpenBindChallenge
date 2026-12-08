#!/usr/bin/env python3
"""Build the complete public Zika NS2B-NS3 ligand inventory from the PDB.

The 294-entry RCSB full-text set contains many ligand instances that reuse a
CCD code (A1A, A1B, ...) for *different* molecules, so uniqueness must be
established from the deposited coordinates, not the residue name.  Each
non-water/non-ion HETATM group with 6-45 heavy atoms is transformed into the
29HN frame, converted to a canonical SMILES with the static obabel-vinardock,
and deduplicated by that SMILES.
"""
from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import scan_pdb_holo as scan  # noqa: E402

SRC = Path("/tmp/opencode/pdb_holo")
OUT = ROOT / "analysis/pdb_holo"
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
POCKET = scan.POCKET


def element(line: str) -> str:
    value = line[76:78].strip()
    if value:
        return value.upper()
    name = line[12:16].strip()
    return name[0].upper() if name and name[0].isalpha() else "C"


def elem_of(name: str, elem: str) -> str:
    value = (elem or "").strip().upper()
    if value:
        return value
    stripped = name.strip()
    return stripped[0].upper() if stripped and stripped[0].isalpha() else "C"


def write_group(atoms, dest: Path, resname: str, chain: str, resseq: int):
    lines = []
    for index, (name, _elem, xyz) in enumerate(atoms, 1):
        lines.append(f"HETATM{index:5d} {name:<4s} {resname:>3s} {chain}"
                     f"{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                     f"  1.00  0.00          {elem_of(name, _elem):>2s}")
    dest.write_text("\n".join(lines) + "\nEND\n")


def canonical_smiles(pdb: Path):
    result = subprocess.run([str(OBABEL), str(pdb), "-ocan"],
                            capture_output=True, text=True)
    if result.returncode != 0:
        return None
    line = result.stdout.strip().splitlines()
    if not line:
        return None
    return line[0].split("\t")[0].strip() or None


def contacts(points, protein):
    result = set()
    for (chain, resseq, resname), xyz in protein:
        if np.min(np.linalg.norm(points - xyz, axis=1)) <= 4.0:
            result.add(f"{chain}:{resname}{resseq}")
    return sorted(result)


def main() -> int:
    ref_path = Path("/tmp/opencode/pdb_holo/29HN.pdb")
    if not ref_path.is_file():
        ref_path = ROOT / "data/29HN.pdb"
    ref_res, _, _, ref_ca, _, _ = scan.parse_pdb(ref_path)
    rows = []
    temp = Path(tempfile.mkdtemp(prefix="ligand_smiles_"))
    for path in sorted(SRC.glob("*.pdb")):
        try:
            resolution, title, hetnam, ca, het, protein = scan.parse_pdb(path)
        except Exception:
            continue
        shared = sorted(set(ca) & set(ref_ca))
        aligned = len(shared) >= 30
        rotation = mobile_center = reference_center = None
        rmsd = None
        if aligned:
            mobile = np.array([ca[k] for k in shared])
            reference = np.array([ref_ca[k] for k in shared])
            rotation, mobile_center, reference_center = scan.kabsch(mobile, reference)
            rmsd = float(np.sqrt(np.mean(np.sum(
                ((mobile - mobile_center) @ rotation.T
                 + reference_center - reference) ** 2, axis=1))))
            aligned = rmsd <= 3.0
        if aligned:
            protein_t = [((chain, resseq, resname),
                          (rotation @ (xyz - mobile_center)) + reference_center)
                         for chain, resseq, resname, xyz in protein]
        else:
            protein_t = [((chain, resseq, resname), xyz)
                         for chain, resseq, resname, xyz in protein]
        for key, atoms in het.items():
            resname, chain, resseq = key
            if resname in scan.WATER or resname in scan.ION:
                continue
            heavy = [a for a in atoms if elem_of(a[0], a[1]) != "H"]
            if not (6 <= len(heavy) <= 45):
                continue
            if aligned:
                transformed = [(name, elem,
                                (rotation @ (xyz - mobile_center)) + reference_center)
                               for name, elem, xyz in heavy]
            else:
                transformed = [(name, elem, xyz) for name, elem, xyz in heavy]
            group_pdb = temp / f"{path.stem}_{resname}_{chain}{resseq}.pdb"
            write_group(transformed, group_pdb, resname, chain, resseq)
            smiles = canonical_smiles(group_pdb)
            points = np.array([xyz for _, _, xyz in transformed])
            centroid = points.mean(0)
            has_boron = any(elem_of(name, elem) == "B"
                            for name, elem, _ in transformed)
            if aligned:
                min_dist = float(np.min(np.linalg.norm(points - POCKET, axis=1)))
                contact_set = contacts(points, protein_t)
                pocket_distance = round(float(np.linalg.norm(centroid - POCKET)), 2)
                min_distance = round(min_dist, 2)
            else:
                contact_set = []
                pocket_distance = ""
                min_distance = ""
            rows.append({
                "pdb": path.stem,
                "resolution": resolution,
                "aligned": int(aligned),
                "align_rmsd": round(rmsd, 2) if rmsd is not None else "",
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "heavy_atoms": len(transformed),
                "has_boron": int(has_boron),
                "smiles": smiles or "",
                "centroid_x": round(float(centroid[0]), 2),
                "centroid_y": round(float(centroid[1]), 2),
                "centroid_z": round(float(centroid[2]), 2),
                "centroid_dist_pocket": pocket_distance,
                "min_dist_pocket": min_distance,
                "n_contacts": len(contact_set),
                "contacts": ",".join(contact_set),
                "ligand_name": hetnam.get(resname, ""),
            })
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "all_ligands.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    valid = [r for r in rows if r["smiles"]]
    by_smiles = {}
    for row in valid:
        key = row["smiles"]
        # representative: aligned first, then closest to the pocket, then most contacts
        distance = row["min_dist_pocket"] if row["min_dist_pocket"] != "" else 999.0
        score = (0 if row["aligned"] else 1, distance, -row["n_contacts"])
        if key not in by_smiles or score < by_smiles[key][0]:
            by_smiles[key] = (score, row)
    unique = [value[1] for value in by_smiles.values()]
    with (OUT / "all_ligands_unique.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(unique)

    print(f"entries with ligands: {len({r['pdb'] for r in rows})}")
    print(f"  of which aligned to 29HN: {len({r['pdb'] for r in rows if r['aligned']})}")
    print(f"ligand instances (6-45 heavy, non-water/ion): {len(rows)}")
    print(f"unique canonical SMILES: {len(unique)}")
    print(f"  with boron: {sum(r['has_boron'] for r in unique)}")
    print(f"  without boron: {sum(1 for r in unique if not r['has_boron'])}")
    print(f"instances with boron: {sum(r['has_boron'] for r in rows)}")
    print("reused residue names (instances, unique SMILES):")
    for name, count in Counter(r["resname"] for r in rows).most_common(12):
        smiles_count = len({r["smiles"] for r in rows if r["resname"] == name and r["smiles"]})
        print(f"  {name:>4s}: {count:3d} instances, {smiles_count:3d} unique SMILES")
    print(f"wrote {OUT / 'all_ligands.csv'} and {OUT / 'all_ligands_unique.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
