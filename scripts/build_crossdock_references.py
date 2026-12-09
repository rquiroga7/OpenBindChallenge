#!/usr/bin/env python3
"""Build clean 29HN-frame RMSD references from the redock crystal poses."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import scan_pdb_holo as scan  # noqa: E402

OUT = ROOT / "analysis/crossdock_full"


def ca_map(lines):
    result = {}
    for line in lines:
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            result[(line[21], int(line[22:26]), line[26])] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return result


def main() -> int:
    ligands = pd.read_csv(OUT / "ligands.csv")
    _, _, _, ref_ca, _, _ = scan.parse_pdb(ROOT / "data/29HN.pdb")
    dest_dir = OUT / "crystal_redock"
    dest_dir.mkdir(parents=True, exist_ok=True)
    written = 0
    for _, row in ligands.iterrows():
        pub, pdb = row.pub, row.pdb
        receptor = ROOT / f"analysis/redock_native/receptors/{pdb}_A.pdb"
        crystal = ROOT / f"analysis/redock_full/runs/{pub}_{pdb}_A_pad1.2/crystal.pdb"
        if not receptor.is_file() or not crystal.is_file():
            print(f"skip {pub}: missing inputs")
            continue
        mobile_ca = ca_map(receptor.read_text().splitlines())
        shared = sorted(set(mobile_ca) & set(ref_ca))
        if len(shared) < 50:
            print(f"skip {pub}: poor alignment ({len(shared)} CA)")
            continue
        rotation, mc, rc = scan.kabsch(
            np.array([mobile_ca[k] for k in shared]),
            np.array([ref_ca[k] for k in shared]))
        lines = []
        for line in crystal.read_text().splitlines():
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            xyz = np.array([float(line[30:38]), float(line[38:46]),
                            float(line[46:54])])
            xyz = rotation @ (xyz - mc) + rc
            lines.append(line[:30] + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                         + line[54:].rstrip("\n"))
        (dest_dir / f"{pub}.pdb").write_text("\n".join(lines) + "\nEND\n")
        written += 1
    print(f"wrote {written} clean references to {dest_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
