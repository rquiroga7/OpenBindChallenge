#!/usr/bin/env python3
"""Analyze backbone and side-chain conformational diversity across PDB entries.

Selects one Zika NS2B-NS3 chain pair per entry, superposes it on the 29HN
reference, and reports per-residue backbone CA deviation, side-chain RMSD,
chi angles and rotamer-state diversity. Also builds a pairwise CA-RMSD
matrix and clusters the structures.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/analyze_conformational_diversity.py \
        --pdb_dir /tmp/opencode/pdb_holo --out_dir analysis/conformational_diversity
"""
from __future__ import annotations

import argparse
import collections
import csv
import math
import re
from pathlib import Path

import numpy as np

BACKBONE = {"N", "CA", "C", "O", "OXT"}
CHI_ATOMS = {
    "ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "NE"), ("CG", "CD", "NE", "CZ")],
    "ASN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "CYS": [("N", "CA", "CB", "SG")],
    "GLN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "OE1")],
    "GLU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "OE1")],
    "HIS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "ND1")],
    "ILE": [("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1")],
    "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "LYS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"),
            ("CB", "CG", "CD", "CE"), ("CG", "CD", "CE", "NZ")],
    "MET": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "SD"),
            ("CB", "CG", "SD", "CE")],
    "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "PRO": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
    "SER": [("N", "CA", "CB", "OG")],
    "THR": [("N", "CA", "CB", "OG1")],
    "TRP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "VAL": [("N", "CA", "CB", "CG1")],
}
HIS_NAMES = {"HIS", "HID", "HIE", "HIP"}
ROTAMERS = {"g-": -60.0, "t": 180.0, "g+": 60.0}
CONTACT_RE = re.compile(r"([A-Za-z0-9]):([A-Z]{3})(-?\d+)")
POCKET = np.array([13.0785, 17.0475, 14.138])


def parse_structure(path: Path):
    """Return atoms[residue_key][atom_name] = xyz for ATOM records."""
    atoms = collections.defaultdict(dict)
    resolution = None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("REMARK   2 RESOLUTION"):
            fields = line.split()
            if len(fields) > 3:
                try:
                    resolution = float(fields[3])
                except ValueError:
                    pass
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A"):
            continue
        element = line[76:78].strip().upper()
        atom = line[12:16].strip()
        if element == "H" or (not element and atom.startswith("H")):
            continue
        key = (line[21], int(line[22:26]), line[26], line[17:20].strip())
        atoms[key][atom] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        )
    return atoms, resolution


def chain_ca(atoms):
    """{chain: {(resseq, icode, resname): CA xyz}}."""
    result = collections.defaultdict(dict)
    for (chain, resseq, icode, resname), names in atoms.items():
        if "CA" in names:
            result[chain][(resseq, icode, resname)] = names["CA"]
    return result


def kabsch(mobile, reference):
    mobile_center = mobile.mean(0)
    reference_center = reference.mean(0)
    covariance = (mobile - mobile_center).T @ (reference - reference_center)
    u, _, vt = np.linalg.svd(covariance)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, sign]) @ u.T
    return rotation, mobile_center, reference_center


def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def chi_angles(resname, names):
    if resname in HIS_NAMES:
        resname = "HIS"
    angles = []
    for atoms in CHI_ATOMS.get(resname, []):
        if all(name in names for name in atoms):
            angles.append(dihedral(*(names[name] for name in atoms)))
        else:
            angles.append(None)
    return angles


def nearest_rotamer(angle):
    return min(ROTAMERS, key=lambda k: abs(((angle - ROTAMERS[k] + 180) % 360) - 180))


def circular_stats(values):
    values = np.asarray([v for v in values if v is not None], dtype=float)
    if len(values) == 0:
        return None, None
    radians = np.deg2rad(values)
    mean = math.degrees(math.atan2(np.mean(np.sin(radians)), np.mean(np.cos(radians))))
    r = math.hypot(np.mean(np.sin(radians)), np.mean(np.cos(radians)))
    std = math.degrees(math.sqrt(-2.0 * math.log(r))) if r > 0 else float("nan")
    return mean, std


def entropy(counts):
    total = sum(counts.values())
    if total == 0:
        return 0.0
    return -sum((c / total) * math.log2(c / total) for c in counts.values())


def best_chain_pair(ref_ca, mobile_ca, min_shared, max_rmsd):
    best = None
    chains = list(mobile_ca)
    for i, c1 in enumerate(chains):
        for c2 in chains[i + 1:]:
            for assignment in ((("A", c1), ("B", c2)), (("A", c2), ("B", c1))):
                pairs = []
                for ref_chain, mobile_chain in assignment:
                    shared = set(ref_ca[ref_chain]) & set(mobile_ca[mobile_chain])
                    for key in shared:
                        pairs.append((mobile_ca[mobile_chain][key], ref_ca[ref_chain][key]))
                if len(pairs) < min_shared:
                    continue
                mobile = np.array([p[0] for p in pairs])
                reference = np.array([p[1] for p in pairs])
                rotation, mc, rc = kabsch(mobile, reference)
                rmsd = float(np.sqrt(np.mean(
                    np.sum(((mobile - mc) @ rotation.T + rc - reference) ** 2, axis=1))))
                if rmsd > max_rmsd:
                    continue
                candidate = (len(pairs), -rmsd, assignment, rotation, mc, rc)
                if best is None or candidate[:2] > best[:2]:
                    best = candidate
    return best


def read_holo_contacts(path: Path):
    counts = collections.Counter()
    total = 0
    pdb_ligands = collections.defaultdict(list)
    if not path.is_file():
        return counts, total, pdb_ligands
    for row in csv.DictReader(path.open()):
        total += 1
        pdb_ligands[row["pdb"]].append(row["ligand"])
        for match in CONTACT_RE.finditer(row.get("contacts", "") or ""):
            chain, resname, resseq = match.groups()
            counts[(chain, int(resseq), resname)] += 1
    return counts, total, pdb_ligands


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb_dir", type=Path, required=True)
    parser.add_argument("--receptor", type=Path, default=Path("data/29HN.pdb"))
    parser.add_argument("--holo_csv", type=Path,
                        default=Path("analysis/pdb_holo/holo_ligands.csv"))
    parser.add_argument("--out_dir", type=Path,
                        default=Path("analysis/conformational_diversity"))
    parser.add_argument("--min_shared_ca", type=int, default=150)
    parser.add_argument("--max_align_rmsd", type=float, default=3.0)
    parser.add_argument("--min_structures", type=int, default=20)
    parser.add_argument("--limit", type=int, default=0,
                        help="debug: only process the first N PDB files")
    parser.add_argument("--no_plots", action="store_true")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    ref_atoms, _ = parse_structure(args.receptor)
    ref_ca = chain_ca(ref_atoms)
    contact_counts, n_holo, pdb_ligands = read_holo_contacts(args.holo_csv)

    ref_residues = [
        key for key in ref_atoms
        if key[0] in ("A", "B") and "CA" in ref_atoms[key] and key[3] != "HOH"
    ]
    ref_residues.sort(key=lambda k: (k[0], k[1], k[2]))

    observations = collections.defaultdict(lambda: {
        "ca": [], "sc_global": [], "sc_local": [], "chi1": [], "chi2": [],
    })
    structure_rows = []
    structure_ca = {}
    structure_coords = {}

    files = sorted(args.pdb_dir.glob("*.pdb"))
    if args.limit:
        files = files[: args.limit]

    for path in files:
        pdb = path.stem
        try:
            atoms, resolution = parse_structure(path)
        except Exception:
            continue
        mobile_ca = chain_ca(atoms)
        if len(mobile_ca) < 2:
            continue
        selected = best_chain_pair(
            ref_ca, mobile_ca, args.min_shared_ca, args.max_align_rmsd)
        if selected is None:
            continue
        n_shared, neg_rmsd, assignment, rotation, mobile_center, ref_center = selected
        chain_map = dict(assignment)

        transformed = {}
        for key, names in atoms.items():
            chain = key[0]
            if chain in chain_map.values():
                transformed[key] = {
                    name: rotation @ (xyz - mobile_center) + ref_center
                    for name, xyz in names.items()
                }

        structure_ca[pdb] = {}
        for ref_key in ref_residues:
            ref_chain, resseq, icode, resname = ref_key
            mobile_chain = chain_map[ref_chain]
            mobile_key = (mobile_chain, resseq, icode, resname)
            if mobile_key not in transformed:
                continue
            ref_names = ref_atoms[ref_key]
            mob_names = transformed[mobile_key]
            if "CA" not in mob_names or "CA" not in ref_names:
                continue
            ca_dev = float(np.linalg.norm(mob_names["CA"] - ref_names["CA"]))
            structure_ca[pdb][ref_key] = ca_dev
            structure_coords.setdefault(pdb, {})[ref_key] = mob_names["CA"]

            ref_side = {n: x for n, x in ref_names.items() if n not in BACKBONE}
            mob_side = {n: x for n, x in mob_names.items() if n not in BACKBONE}
            common = sorted(set(ref_side) & set(mob_side))
            obs = observations[ref_key]
            obs["ca"].append(ca_dev)
            if common:
                diff = np.array([mob_side[n] - ref_side[n] for n in common])
                obs["sc_global"].append(float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))))
            backbone = [n for n in ("N", "CA", "C") if n in ref_names and n in mob_names]
            if len(backbone) == 3 and common:
                mob_bb = np.array([mob_names[n] for n in backbone])
                ref_bb = np.array([ref_names[n] for n in backbone])
                rot, mc, rc = kabsch(mob_bb, ref_bb)
                diff = np.array([
                    (rot @ (mob_side[n] - mc) + rc) - ref_side[n]
                    for n in common
                ])
                obs["sc_local"].append(float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))))

            chis = chi_angles(resname, mob_names)
            if chis and chis[0] is not None:
                obs["chi1"].append(chis[0])
            if len(chis) > 1 and chis[1] is not None:
                obs["chi2"].append(chis[1])

        # closure metric: NS2B tip (A 80-87 CA) to NS3 catalytic triad
        tip = [transformed[k]["CA"] for k in transformed
               if k[0] == chain_map["A"] and 80 <= k[1] <= 87 and "CA" in transformed[k]]
        core = [transformed[k]["CA"] for k in transformed
                if k[0] == chain_map["B"] and k[1] in (51, 75, 135) and "CA" in transformed[k]]
        closure = float(np.linalg.norm(np.mean(tip, 0) - np.mean(core, 0))) \
            if tip and core else None
        structure_rows.append({
            "pdb": pdb,
            "resolution": resolution,
            "chain_pair": f"{chain_map['A']}/{chain_map['B']}",
            "n_shared_ca": n_shared,
            "align_rmsd": round(-neg_rmsd, 2),
            "closure_distance": round(closure, 2) if closure is not None else "",
            "active_site_ligands": ",".join(sorted(set(pdb_ligands.get(pdb, [])))),
        })

    # Per-residue table
    residue_rows = []
    for ref_key in ref_residues:
        chain, resseq, icode, resname = ref_key
        obs = observations[ref_key]
        n = len(obs["ca"])
        if n == 0:
            continue
        ca = np.array(obs["ca"])
        scg = np.array(obs["sc_global"]) if obs["sc_global"] else None
        scl = np.array(obs["sc_local"]) if obs["sc_local"] else None
        chi1_mean, chi1_std = circular_stats(obs["chi1"])
        chi2_mean, chi2_std = circular_stats(obs["chi2"])
        chi1_states = collections.Counter(nearest_rotamer(v) for v in obs["chi1"])
        chi2_states = collections.Counter(nearest_rotamer(v) for v in obs["chi2"])
        if chi1_states and chi2_states and len(obs["chi2"]) >= max(5, 0.5 * n):
            combined = collections.Counter()
            for a, b in zip(obs["chi1"], obs["chi2"]):
                combined[f"{nearest_rotamer(a)}/{nearest_rotamer(b)}"] += 1
            state_counts = combined
        else:
            state_counts = chi1_states
        dominant_fraction = (
            state_counts.most_common(1)[0][1] / sum(state_counts.values())
            if state_counts else np.nan
        )
        n_rotamers = sum(1 for v in state_counts.values() if v >= 2)
        rot_entropy = entropy(state_counts) if state_counts else np.nan
        contact_freq = contact_counts.get((chain, resseq, resname), 0) / n_holo \
            if n_holo else 0.0
        ref_atom_coords = np.array(list(ref_atoms[ref_key].values()))
        min_pocket = float(np.min(np.linalg.norm(ref_atom_coords - POCKET, axis=1)))
        residue_rows.append({
            "chain": chain,
            "resseq": resseq,
            "icode": icode,
            "resname": resname,
            "n_structures": n,
            "ca_rmsd_mean": round(float(ca.mean()), 2),
            "ca_rmsd_median": round(float(np.median(ca)), 2),
            "ca_rmsd_max": round(float(ca.max()), 2),
            "ca_rmsd_std": round(float(ca.std()), 2),
            "sidechain_global_mean": stat(scg, np.mean),
            "sidechain_global_median": stat(scg, np.median),
            "sidechain_global_max": stat(scg, np.max),
            "sidechain_local_mean": stat(scl, np.mean),
            "sidechain_local_median": stat(scl, np.median),
            "sidechain_local_max": stat(scl, np.max),
            "chi1_mean": round(chi1_mean, 1) if chi1_mean is not None else "",
            "chi1_circstd": round(chi1_std, 1) if chi1_std is not None else "",
            "chi2_mean": round(chi2_mean, 1) if chi2_mean is not None else "",
            "chi2_circstd": round(chi2_std, 1) if chi2_std is not None else "",
            "n_chi1": len(obs["chi1"]),
            "n_rotamers": n_rotamers,
            "dominant_rotamer": state_counts.most_common(1)[0][0] if state_counts else "",
            "dominant_fraction": round(dominant_fraction, 2) if state_counts else "",
            "rotamer_entropy": round(rot_entropy, 2) if state_counts else "",
            "contact_freq": round(contact_freq, 2),
            "min_dist_pocket": round(min_pocket, 1),
            "binding_site": int(contact_freq > 0 or min_pocket < 12.0),
            "low_coverage": int(n < args.min_structures),
        })

    write_csv(args.out_dir / "per_residue_diversity.csv", residue_rows)
    write_csv(args.out_dir / "structure_summary.csv", structure_rows)

    # Pairwise CA RMSD and clustering
    pdbs = [row["pdb"] for row in structure_rows]
    matrix = np.full((len(pdbs), len(pdbs)), np.nan)
    for i, pdb_i in enumerate(pdbs):
        for j in range(i, len(pdbs)):
            pdb_j = pdbs[j]
            shared = set(structure_coords[pdb_i]) & set(structure_coords[pdb_j])
            if len(shared) < 100:
                continue
            diff = np.array([
                structure_coords[pdb_i][k] - structure_coords[pdb_j][k]
                for k in shared
            ])
            matrix[i, j] = matrix[j, i] = float(
                np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))

    with (args.out_dir / "pairwise_ca_rmsd.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["pdb"] + pdbs)
        for i, pdb in enumerate(pdbs):
            writer.writerow([pdb] + [f"{v:.3f}" if not np.isnan(v) else ""
                                     for v in matrix[i]])

    clusters = {}
    try:
        from scipy.cluster.hierarchy import fcluster, linkage
        from scipy.spatial.distance import squareform
        finite = np.nan_to_num(matrix, nan=0.0)
        condensed = squareform(finite, checks=False)
        for threshold in (0.5, 1.0):
            labels = fcluster(linkage(condensed, method="average"), threshold,
                              criterion="distance")
            for row, label in zip(structure_rows, labels):
                row[f"cluster_{threshold}"] = int(label)
            clusters[threshold] = collections.Counter(labels.tolist())
    except Exception:
        pass
    write_csv(args.out_dir / "structure_summary.csv", structure_rows)

    # Plots
    if not args.no_plots:
        try:
            make_plots(args.out_dir, residue_rows, matrix, pdbs, structure_rows)
        except Exception as error:
            print("plotting failed:", error)

    print(f"structures: {len(structure_rows)}")
    print(f"residues: {len(residue_rows)}")
    if clusters:
        print("clusters:", {k: dict(v) for k, v in clusters.items()})
    return 0


def stat(values, function):
    if values is None or len(values) == 0:
        return ""
    value = float(function(values))
    return round(value, 2) if np.isfinite(value) else ""


def write_csv(path: Path, rows):
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def make_plots(out_dir: Path, residue_rows, matrix, pdbs, structure_rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for chain in ("A", "B"):
        rows = [r for r in residue_rows if r["chain"] == chain]
        x = [r["resseq"] for r in rows]
        fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True)
        axes[0].plot(x, [r["ca_rmsd_mean"] for r in rows], color="#1f77b4")
        axes[0].set_ylabel("CA RMSD (Å)")
        axes[0].set_title(f"Chain {chain}: backbone deviation across structures")
        axes[1].plot(x, [r["sidechain_local_mean"] for r in rows], color="#d62728")
        axes[1].set_ylabel("side-chain RMSD (Å)")
        axes[1].set_xlabel("residue number")
        for ax in axes:
            ax.grid(alpha=0.2)
            for r in rows:
                if r["binding_site"]:
                    ax.axvspan(r["resseq"] - 0.5, r["resseq"] + 0.5,
                               color="#ffd700", alpha=0.15, linewidth=0)
        fig.tight_layout()
        fig.savefig(out_dir / f"per_residue_chain_{chain}.png", dpi=160)
        plt.close(fig)

    rows = [r for r in residue_rows if r["rotamer_entropy"] != ""]
    rows.sort(key=lambda r: -float(r["rotamer_entropy"]))
    top = rows[:30]
    fig, ax = plt.subplots(figsize=(9, 8))
    labels = [f"{r['chain']}:{r['resname']}{r['resseq']}" for r in top]
    values = [float(r["rotamer_entropy"]) for r in top]
    colors = ["#d62728" if r["binding_site"] else "#1f77b4" for r in top]
    ax.barh(range(len(top)), values, color=colors)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("rotamer-state entropy (bits)")
    ax.set_title("Most rotamer-diverse residues")
    fig.tight_layout()
    fig.savefig(out_dir / "rotamer_entropy.png", dpi=160)
    plt.close(fig)

    finite = np.nan_to_num(matrix, nan=0.0)
    fig, ax = plt.subplots(figsize=(8, 7))
    image = ax.imshow(finite, cmap="viridis", interpolation="nearest")
    ax.set_title("Pairwise CA RMSD (Å)")
    fig.colorbar(image, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(out_dir / "pairwise_ca_rmsd.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
