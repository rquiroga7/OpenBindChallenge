#!/usr/bin/env python3
"""Scan public Zika NS2B-NS3 holo structures against the 29HN receptor.

Aligns each PDB onto ``data/29HN.pdb`` by shared Cα atoms, transforms the
non-water/non-ion HETATM groups into the 29HN frame, keeps groups near the
active-site box, and writes a summary CSV plus one PDB per ligand.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/scan_pdb_holo.py \
        --pdb_dir /tmp/opencode/pdb_holo --out_dir analysis/pdb_holo
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import numpy as np

WATER = {"HOH", "WAT", "DOD"}
ION = {
    "NA", "CL", "MG", "ZN", "CA", "K", "MN", "FE", "CU", "CO", "NI",
    "CD", "HG", "SO4", "PO4", "NO3", "ACT", "GOL", "EDO", "PEG", "PGE",
    "PG4", "1PE", "MPD", "DMS", "FMT", "ACE", "TRS", "HEP", "MES",
    "EPE", "BOG", "LDA", "SDS", "NH4", "CIT", "TAR", "MAL", "SIN",
    "FLC", "CAC",
}
POCKET = np.array([13.0785, 17.0475, 14.138])
TRIAD = np.array([6.953, 17.948, 10.645])


def parse_pdb(path: Path):
    resolution = None
    title = []
    hetnam = {}
    ca = {}
    het = {}
    protein = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("TITLE"):
            title.append(line[10:].strip())
        elif line.startswith("REMARK   2 RESOLUTION"):
            fields = line.split()
            if len(fields) > 3:
                try:
                    resolution = float(fields[3])
                except ValueError:
                    pass
        elif line.startswith("HETNAM"):
            hetnam[line[11:14].strip()] = line[15:].strip()
        elif line.startswith("ATOM  "):
            element = line[76:78].strip().upper()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if line[12:16].strip() == "CA" and element in ("C", ""):
                ca[(line[21], int(line[22:26]), line[26])] = xyz
            protein.append((line[21], int(line[22:26]), line[17:20].strip(), xyz))
        elif line.startswith("HETATM"):
            element = line[76:78].strip().upper()
            if element == "H":
                continue
            key = (line[17:20].strip(), line[21], int(line[22:26]))
            het.setdefault(key, []).append(
                (line[12:16].strip(), element,
                 np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]))
            )
    return resolution, " ".join(title), hetnam, ca, het, protein


def kabsch(mobile: np.ndarray, reference: np.ndarray):
    mobile_center = mobile.mean(0)
    reference_center = reference.mean(0)
    covariance = (mobile - mobile_center).T @ (reference - reference_center)
    u, _, vt = np.linalg.svd(covariance)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, sign]) @ u.T
    return rotation, mobile_center, reference_center


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb_dir", type=Path, required=True)
    parser.add_argument("--receptor", type=Path,
                        default=Path("data/29HN.pdb"))
    parser.add_argument("--out_dir", type=Path,
                        default=Path("analysis/pdb_holo"))
    parser.add_argument("--min_atoms", type=int, default=6)
    parser.add_argument("--max_atoms", type=int, default=45)
    parser.add_argument("--max_pocket_dist", type=float, default=12.0,
                        help="keep ligands whose nearest atom is within this "
                             "distance of the docking-box centre")
    parser.add_argument("--max_align_rmsd", type=float, default=3.0)
    parser.add_argument("--min_shared_ca", type=int, default=30)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ligand_dir = args.out_dir / "ligands"
    ligand_dir.mkdir(exist_ok=True)

    _, _, _, reference_ca, _, _ = parse_pdb(args.receptor)
    rows = []

    for path in sorted(args.pdb_dir.glob("*.pdb")):
        pdb = path.stem
        try:
            resolution, title, hetnam, ca, het, protein = parse_pdb(path)
        except Exception:
            continue
        shared = sorted(set(ca) & set(reference_ca))
        if len(shared) < args.min_shared_ca:
            continue
        mobile = np.array([ca[k] for k in shared])
        reference = np.array([reference_ca[k] for k in shared])
        rotation, mobile_center, reference_center = kabsch(mobile, reference)
        rmsd = float(np.sqrt(
            np.mean(np.sum(((mobile - mobile_center) @ rotation.T
                            + reference_center - reference) ** 2, axis=1))))
        if rmsd > args.max_align_rmsd:
            continue

        protein_pts = np.array([p[3] for p in protein])
        protein_t = (rotation @ (protein_pts - mobile_center).T).T + reference_center

        for key, atoms in het.items():
            resname, chain, resseq = key
            if resname in WATER or resname in ION:
                continue
            if not (args.min_atoms <= len(atoms) <= args.max_atoms):
                continue
            pts = np.array([a[2] for a in atoms])
            transformed = (rotation @ (pts - mobile_center).T).T + reference_center
            centroid = transformed.mean(0)
            min_dist = float(np.min(np.linalg.norm(transformed - POCKET, axis=1)))
            if min_dist > args.max_pocket_dist:
                continue

            distances = np.linalg.norm(
                transformed[:, None, :] - protein_t[None, :, :], axis=2)
            contact_idx = np.where(distances.min(0) < 4.0)[0]
            contacts = sorted({
                f"{protein[i][0]}:{protein[i][2]}{protein[i][1]}"
                for i in contact_idx
            })

            out = ligand_dir / f"{pdb}_{resname}_{chain}{resseq}.pdb"
            with out.open("w") as stream:
                for index, (atom_name, element, _) in enumerate(atoms, 1):
                    x, y, z = transformed[index - 1]
                    stream.write(
                        f"HETATM{index:5d} {atom_name:<4s} {resname:>3s} "
                        f"{chain}{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                        f"  1.00  0.00          {element:>2s}\n")
                stream.write("END\n")

            rows.append({
                "pdb": pdb,
                "resolution": resolution,
                "n_shared_ca": len(shared),
                "align_rmsd": round(rmsd, 2),
                "ligand": resname,
                "ligand_name": hetnam.get(resname, ""),
                "heavy_atoms": len(atoms),
                "centroid_x": round(float(centroid[0]), 1),
                "centroid_y": round(float(centroid[1]), 1),
                "centroid_z": round(float(centroid[2]), 1),
                "centroid_dist_pocket": round(float(np.linalg.norm(centroid - POCKET)), 1),
                "centroid_dist_triad": round(float(np.linalg.norm(centroid - TRIAD)), 1),
                "min_dist_pocket": round(min_dist, 1),
                "n_contacts": len(contacts),
                "contacts": ",".join(contacts),
                "title": title[:100],
            })

    out_csv = args.out_dir / "holo_ligands.csv"
    with out_csv.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out_csv} ({len(rows)} ligands from "
          f"{len({r['pdb'] for r in rows})} PDB entries)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
