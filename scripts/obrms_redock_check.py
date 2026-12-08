#!/usr/bin/env python3
"""Recompute the public redocking metrics with Open Babel obrms.

`obrms` without `-m` is the symmetry-corrected, **no-alignment** RMSD (the
in-frame/BiSyRMSD-like metric).  `obrms -m` adds rigid-body superposition and is
reported only for comparison.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OBRMS = Path("/tmp/opencode/obrms")
OBABEL = ROOT / "vinardock-skill/bin/obabel-vinardock"
OUT = ROOT / "analysis/redock_native"
ENV = dict(os.environ, LD_LIBRARY_PATH="/usr/local/lib:/usr/lib/x86_64-linux-gnu")


def value(output: str):
    for line in output.strip().splitlines():
        if line.startswith("RMSD"):
            token = line.rsplit(None, 1)[-1]
            try:
                return float(token)
            except ValueError:
                return None
    return None


def main() -> int:
    summary = pd.read_csv(OUT / "redock_native_summary.csv")
    metrics = pd.read_csv(OUT / "redock_native_metrics.csv")
    metrics = metrics[metrics.get("error").isna()] if "error" in metrics else metrics

    rows = []
    for _, item in summary.iterrows():
        pub = item.pub
        states = metrics[metrics.pub == pub]
        if not len(states):
            continue
        best = states.loc[states.top_energy_rmsd.idxmin()]
        tag = f"{pub}_{best.pdb}_{best.letter}_pad1.2"
        run = OUT / "runs" / tag
        pdbt = run / "DOCK" / f"{pub}.pdbt"
        crystal = run / "crystal.pdb"
        pose = run / "obrms_pose.pdb"
        if not pdbt.is_file() or not crystal.is_file():
            continue
        if not pose.is_file():
            subprocess.run([str(OBABEL), "-ipdbt", str(pdbt), "-O", str(pose),
                            "-f", "1", "-l", "1"], check=True, capture_output=True)
        plain = subprocess.run([str(OBRMS), str(crystal), str(pose)],
                               capture_output=True, text=True, env=ENV)
        aligned = subprocess.run([str(OBRMS), "-m", str(crystal), str(pose)],
                                 capture_output=True, text=True, env=ENV)
        inframe = value(plain.stdout)
        align = value(aligned.stdout)
        fallback = False
        if inframe is None or inframe == float("inf"):
            inframe = float(item.top1_rmsd)
            fallback = True
        rows.append({
            "pub": pub, "pdb": item.pdb, "state": f"{best.pdb}_{best.letter}",
            "heavy_atoms": int(item.heavy_atoms),
            "name_inframe": float(item.top1_rmsd),
            "obrms_inframe": inframe,
            "obrms_aligned": align,
            "obrms_fallback": fallback,
        })
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "obrms_redock_metrics.csv", index=False)
    print(f"ligands: {len(frame)}  obrms fallbacks: {int(frame.obrms_fallback.sum())}")
    for column, label in [("obrms_inframe", "obrms default (no alignment)"),
                          ("obrms_aligned", "obrms -m (aligned)"),
                          ("name_inframe", "name-based in-frame")]:
        values = pd.to_numeric(frame[column], errors="coerce").dropna()
        print(f"{label:34s} median {values.median():.2f} "
              f"<2A {int((values < 2).sum()):3d}/{len(values)} "
              f"<1.5A {int((values < 1.5).sum()):3d}/{len(values)}")
    for limit in (15, 19):
        subset = frame[frame.heavy_atoms >= limit]
        values = subset.obrms_inframe
        print(f"  >= {limit} heavy: <2A {int((values < 2).sum()):2d}/{len(values):2d}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
