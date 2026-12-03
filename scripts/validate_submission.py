#!/usr/bin/env python3
"""Validate a structure-track submission with the challenge's own validator.

Wraps ``challenge-tools/validation/structure_validation.py`` (copied from
the OpenBind tutorial repository) and supplies the 400 expected IDs and
SMILES from the blinded test set.

Run with the validation environment:
    .tools/validate-venv/bin/python scripts/validate_submission.py \
        submission/consensus.zip
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "challenge-tools"))

from validation.structure_validation import validate_structure_submission  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("zip", type=Path)
    parser.add_argument(
        "--csv",
        type=Path,
        default=ROOT / "data" / "openbind-blind-challenge-1-TEST-BLINDED.csv",
    )
    args = parser.parse_args()

    rows = list(csv.DictReader(args.csv.open()))
    expected_ids = {row["Molecule_Name"] for row in rows}
    expected_smiles = {row["Molecule_Name"]: row["SMILES"] for row in rows}

    ok, errors = validate_structure_submission(
        args.zip,
        expected_ids=expected_ids,
        expected_ligand_smiles=expected_smiles,
    )
    print(f"{args.zip}: {'PASS' if ok else 'FAIL'} ({len(errors)} errors)")
    for error in errors:
        print(f"  - {error}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
