#!/usr/bin/env python3
"""Summarize the 245-ligand public redock and rank misses for the gallery."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import redock_public_native as base  # noqa: E402

OUT = ROOT / "analysis/redock_full"


def heavy(path: Path):
    result = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip().upper() != "H":
            result[line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def centroid(atoms):
    return np.array(list(atoms.values())).mean(0)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pad", type=float, default=1.2)
    args = parser.parse_args()
    frame = pd.read_csv(OUT / "redock_full_metrics.csv")
    good = frame[frame.get("error").isna()].copy() if "error" in frame else frame.copy()
    good["obrms_inframe"] = pd.to_numeric(good.obrms_inframe, errors="coerce")
    good["obrms_aligned"] = pd.to_numeric(good.obrms_aligned, errors="coerce")
    good = good.dropna(subset=["obrms_inframe"])

    print(f"ligands: {len(good)}")
    for column, label in [("obrms_inframe", "obrms default (no align)"),
                          ("obrms_aligned", "obrms -m (aligned)"),
                          ("name_best_sampled", "best sampled (name)")]:
        values = pd.to_numeric(good[column], errors="coerce").dropna()
        print(f"{label:28s} median {values.median():5.2f} "
              f"<2A {int((values < 2).sum()):3d}/{len(values)} "
              f"<1.5A {int((values < 1.5).sum()):3d}/{len(values)}")

    good["bin"] = pd.cut(good.heavy_atoms, [0, 12, 18, 25, 100],
                         labels=["<=12", "13-18", "19-25", ">25"])
    print("\nby heavy atoms:")
    for name, group in good.groupby("bin", observed=True):
        print(f"  {name:>6s} n={len(group):3d} "
              f"<2A {int((group.obrms_inframe < 2).sum()):3d} "
              f"<1.5A {int((group.obrms_inframe < 1.5).sum()):3d}")

    misses = good[good.obrms_inframe > 2].copy()
    rows = []
    for _, row in misses.iterrows():
        tag = f"{row.pub}_{row.pdb}_A_pad{args.pad:g}"
        run = OUT / "runs" / tag
        crystal_path = run / "crystal.pdb"
        pose_path = run / "pose.pdb"
        if not crystal_path.is_file() or not pose_path.is_file():
            continue
        crystal = heavy(crystal_path)
        pose = heavy(pose_path)
        displacement = float(np.linalg.norm(centroid(pose) - centroid(crystal)))
        aligned = row.obrms_aligned
        if pd.notna(aligned) and aligned < 2:
            kind = "translation/second pocket" if displacement > 3 else "translation"
        else:
            kind = "conformation + placement"
        rows.append({
            "pub": row.pub, "pdb": row.pdb, "resname": row.resname,
            "heavy_atoms": int(row.heavy_atoms), "score": row.score,
            "obrms_inframe": round(float(row.obrms_inframe), 2),
            "obrms_aligned": None if pd.isna(aligned) else round(float(aligned), 2),
            "centroid_displacement": round(displacement, 2),
            "best_sampled": round(float(row.name_best_sampled), 2),
            "kind": kind,
        })
    misses_df = pd.DataFrame(rows).sort_values("obrms_inframe", ascending=False)
    misses_df.to_csv(OUT / "redock_full_misses.csv", index=False)
    print(f"\nmisses (in-frame >2 A): {len(misses_df)}")
    print(misses_df.head(20).to_string(index=False))
    print(f"\nwrote {OUT / 'redock_full_misses.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
