#!/usr/bin/env python3
"""Build a pocket-side-chain receptor ensemble from the 201 Zika holo structures.

Clusters structures on the side-chain atoms of the flexible pocket residues
(B:TRP50, B:LYS54, B:ASP129, B:TYR150, B:VAL154, B:ASN158, B:SER160),
selects medoids, writes clean receptor PDBs in the 29HN frame, and prepares
PDBT files with the static obabel-vinardock binary.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "data/29HN.pdb"
PDB_DIR = Path("/tmp/opencode/pdb_holo")
OUT = ROOT / "analysis/receptor_ensemble"
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"

POCKET_RESIDUES = [
    ("B", 50, " ", "TRP"),
    ("B", 54, " ", "LYS"),
    ("B", 129, " ", "ASP"),
    ("B", 150, " ", "TYR"),
    ("B", 154, " ", "VAL"),
    ("B", 158, " ", "ASN"),
    ("B", 160, " ", "SER"),
]
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def parse_pdb(path: Path):
    atoms = {}
    ca = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A"):
            continue
        key = (line[21], int(line[22:26]), line[26], line[17:20].strip())
        name = line[12:16].strip()
        xyz = np.array([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])])
        atoms.setdefault(key, {})[name] = xyz
        if name == "CA":
            ca[key] = xyz
    return atoms, ca


def reference_fields(path: Path):
    fields = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        key = (line[21], int(line[22:26]), line[26], line[17:20].strip(),
               line[12:16].strip())
        fields[key] = {"name_field": line[12:16], "element": line[76:78]}
    return fields


def kabsch(mobile, reference):
    mc = mobile.mean(0)
    rc = reference.mean(0)
    cov = (mobile - mc).T @ (reference - rc)
    u, _, vt = np.linalg.svd(cov)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, sign]) @ u.T
    return rotation, mc, rc


def best_pair(ref_ca, mobile_ca):
    best = None
    chains = sorted({k[0] for k in mobile_ca})
    for i, c1 in enumerate(chains):
        for c2 in chains[i + 1:]:
            for assignment in ((("A", c1), ("B", c2)), (("A", c2), ("B", c1))):
                pairs = []
                for ref_chain, mobile_chain in assignment:
                    ref_keys = {k[1:] for k in ref_ca if k[0] == ref_chain}
                    mob_keys = {k[1:] for k in mobile_ca if k[0] == mobile_chain}
                    for key in ref_keys & mob_keys:
                        pairs.append((mobile_ca[(mobile_chain, *key)],
                                      ref_ca[(ref_chain, *key)]))
                if len(pairs) < 150:
                    continue
                mobile = np.array([p[0] for p in pairs])
                reference = np.array([p[1] for p in pairs])
                rotation, mc, rc = kabsch(mobile, reference)
                rmsd = float(np.sqrt(np.mean(np.sum(
                    ((mobile - mc) @ rotation.T + rc - reference) ** 2, axis=1))))
                if rmsd > 3.0:
                    continue
                candidate = (len(pairs), -rmsd, assignment, rotation, mc, rc)
                if best is None or candidate[:2] > best[:2]:
                    best = candidate
    return best


def feature_vector(atoms, assignment):
    chain_map = dict(assignment)
    values = []
    names = []
    for ref_chain, resseq, icode, resname in POCKET_RESIDUES:
        mobile_chain = chain_map[ref_chain]
        mobile_key = (mobile_chain, resseq, icode, resname)
        mobile_atoms = atoms.get(mobile_key, {})
        for atom in sorted(n for n in mobile_atoms if n not in BACKBONE):
            values.append(mobile_atoms[atom])
            names.append((ref_chain, resseq, resname, atom))
    return np.array(values) if values else np.zeros((0, 3)), names


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--clusters", type=int, default=4)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "receptors").mkdir(exist_ok=True)

    ref_atoms, ref_ca = parse_pdb(REF)
    ref_fields = reference_fields(REF)
    diversity = list(csv.DictReader(
        (ROOT / "analysis/conformational_diversity/structure_summary.csv").open()))
    entries = []
    for row in diversity:
        pdb = row["pdb"]
        path = PDB_DIR / f"{pdb}.pdb"
        if not path.is_file():
            continue
        atoms, ca = parse_pdb(path)
        selected = best_pair(ref_ca, ca)
        if selected is None:
            continue
        n_shared, neg_rmsd, assignment, rotation, mc, rc = selected
        # transform all atoms into the 29HN frame
        transformed = {}
        for key, names in atoms.items():
            transformed[key] = {
                name: rotation @ (xyz - mc) + rc for name, xyz in names.items()
            }
        vec, names = feature_vector(transformed, assignment)
        if len(vec) < 30:
            continue
        entries.append({
            "pdb": pdb,
            "chain_pair": f"{dict(assignment)['A']}/{dict(assignment)['B']}",
            "align_rmsd": -neg_rmsd,
            "assignment": assignment,
            "rotation": rotation,
            "mc": mc,
            "rc": rc,
            "atoms": transformed,
            "features": vec,
            "feature_names": names,
        })

    n = len(entries)
    print(f"structures with pocket features: {n}")
    feature_names = entries[0]["feature_names"]
    # all feature vectors must share the same atom-name order; if not, align by name
    by_name = []
    for entry in entries:
        mapping = {name: i for i, name in enumerate(entry["feature_names"])}
        vector = np.full((len(feature_names), 3), np.nan)
        for j, name in enumerate(feature_names):
            if name in mapping:
                vector[j] = entry["features"][mapping[name]]
        by_name.append(vector)
    features = np.array(by_name)

    dist = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            common = np.isfinite(features[i, :, 0]) & np.isfinite(features[j, :, 0])
            if common.sum() < 20:
                value = 10.0
            else:
                diff = features[i, common] - features[j, common]
                value = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
            dist[i, j] = dist[j, i] = value

    condensed = squareform(dist, checks=False)
    tree = linkage(condensed, method="average")
    labels = fcluster(tree, args.clusters, criterion="maxclust")
    rows = []
    medoids = []
    for cluster in sorted(set(labels)):
        members = np.where(labels == cluster)[0]
        # medoid: minimum sum of distances to the other members
        sub = dist[np.ix_(members, members)]
        medoid = members[int(np.argmin(sub.sum(axis=1)))]
        medoids.append(medoid)
        for index in members:
            rows.append({
                "pdb": entries[index]["pdb"],
                "cluster": int(cluster),
                "medoid": entries[medoid]["pdb"],
                "distance_to_medoid": round(float(dist[index, medoid]), 3),
                "chain_pair": entries[index]["chain_pair"],
                "align_rmsd": round(entries[index]["align_rmsd"], 3),
            })
        print(f"cluster {cluster}: n={len(members)} medoid={entries[medoid]['pdb']}")

    with (args.out / "clusters.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # write clean receptors for medoids
    selected_pdbs = []
    for index in medoids:
        entry = entries[index]
        pdb = entry["pdb"]
        selected_pdbs.append(pdb)
        lines = []
        for ref_chain in ("A", "B"):
            for ref_key in sorted(
                    (k for k in ref_atoms if k[0] == ref_chain),
                    key=lambda k: (k[1], k[2])):
                chain, resseq, icode, resname = ref_key
                mobile_chain = dict(entry["assignment"])[ref_chain]
                mobile_key = (mobile_chain, resseq, icode, resname)
                if mobile_key not in entry["atoms"]:
                    continue
                for name, ref_xyz in ref_atoms[ref_key].items():
                    if name.startswith("H") or name not in entry["atoms"][mobile_key]:
                        continue
                    xyz = entry["atoms"][mobile_key][name]
                    field = ref_fields[(ref_chain, resseq, icode, resname, name)]
                    lines.append(
                        f"ATOM  {len(lines)+1:5d} {field['name_field']} {resname:>3s} "
                        f"{chain}{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                        f"  1.00  0.00          {field['element']}")
            lines.append("TER")
        lines.append("END")
        out_pdb = args.out / "receptors" / f"{pdb}.pdb"
        out_pdb.write_text("\n".join(lines) + "\n")
        out_pdbt = args.out / "receptors" / f"{pdb}.pdbt"
        subprocess.run([str(OBABEL), str(out_pdb), "-O", str(out_pdbt),
                        "-xr", "-xc"], check=True, capture_output=True)
        print(f"wrote {out_pdb} and {out_pdbt}")

    (args.out / "ensemble.json").write_text(json.dumps({
        "clusters": args.clusters,
        "medoids": selected_pdbs,
        "single_receptor": "29HN",
    }, indent=2) + "\n")
    print("medoids:", ", ".join(selected_pdbs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
