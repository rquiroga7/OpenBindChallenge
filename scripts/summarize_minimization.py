#!/usr/bin/env python3
"""Summarize the experimental-pose minimization diagnostic."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/minimize_full"


def main() -> int:
    frame = pd.read_csv(OUT / "minimized_poses.csv")
    good = frame[frame.get("error").isna()].copy() if "error" in frame else frame.copy()
    good["energy_gap_min_minus_docked"] = pd.to_numeric(
        good.energy_gap_min_minus_docked, errors="coerce")
    good["min_obrms_from_crystal"] = pd.to_numeric(
        good.min_obrms_from_crystal, errors="coerce")

    misses = pd.read_csv(ROOT / "analysis/redock_full/redock_full_misses.csv")
    good = good.merge(misses[["pub", "kind"]], on="pub", how="left")

    print(f"ligands: {len(good)}")
    for column, label in [
        ("crystal_score_only", "crystal pose, score-only"),
        ("minimized_score", "crystal pose, BFGS-minimized"),
        ("docked_score", "docked global minimum"),
        ("energy_gap_min_minus_docked", "minimized - docked"),
    ]:
        values = pd.to_numeric(good[column], errors="coerce").dropna()
        print(f"{label:32s} median {values.median():+6.2f}  "
              f"range {values.min():+.2f} .. {values.max():+.2f}")

    print("\ndiagnosis:")
    print(good.diagnosis.value_counts().to_string())
    local = int((good.min_obrms_from_crystal < 2).sum())
    print(f"\ncrystal pose is a local minimum (<2 A after minimization): "
          f"{local}/{len(good)}")

    print("\nby heavy atoms:")
    good["bin"] = pd.cut(good.heavy_atoms, [0, 12, 18, 25, 100],
                         labels=["<=12", "13-18", "19-25", ">25"])
    for name, group in good.groupby("bin", observed=True):
        counts = group.diagnosis.str.split("(").str[0].str.strip().value_counts()
        print(f"  {name:>6s} n={len(group):3d}  " +
              "  ".join(f"{k}:{v}" for k, v in counts.items()))

    print("\nby miss kind:")
    for name, group in good.groupby("kind", dropna=False):
        counts = group.diagnosis.str.split("(").str[0].str.strip().value_counts()
        print(f"  {name} n={len(group):3d}  " +
              "  ".join(f"{k}:{v}" for k, v in counts.items()))

    print("\nlargest sampling failures (crystal basin lowest):")
    sampling = good[good.energy_gap_min_minus_docked < -0.1].sort_values(
        "energy_gap_min_minus_docked")
    print(sampling[["pub", "pdb", "resname", "heavy_atoms",
                    "minimized_score", "docked_score", "energy_gap_min_minus_docked",
                    "min_obrms_from_crystal", "kind"]].head(12).to_string(index=False))

    print("\nlargest scoring failures (docked basin lowest):")
    scoring = good[good.energy_gap_min_minus_docked > 0.1].sort_values(
        "energy_gap_min_minus_docked", ascending=False)
    print(scoring[["pub", "pdb", "resname", "heavy_atoms",
                   "minimized_score", "docked_score", "energy_gap_min_minus_docked",
                   "min_obrms_from_crystal", "kind"]].head(12).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
