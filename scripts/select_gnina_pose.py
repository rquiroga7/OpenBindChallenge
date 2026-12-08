#!/usr/bin/env python3
"""Select the top CNN-scored GNINA pose from a rescored SDF and write PDB."""
from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


def main() -> int:
    source = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    supplier = Chem.SDMolSupplier(str(source), removeHs=False, sanitize=False)
    best = None
    best_score = None
    for mol in supplier:
        if mol is None:
            continue
        props = mol.GetPropsAsDict()
        score = props.get("CNNscore")
        if score is None:
            score = props.get("minimizedAffinity", 0.0)
        if best is None or score > best_score:
            best = mol
            best_score = score
    if best is None:
        raise SystemExit(f"no valid molecule in {source}")
    Chem.MolToPDBFile(best, str(destination))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
