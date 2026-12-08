#!/usr/bin/env python3
"""Prepare clean receptors from the source PDBs of the high-Tanimoto analogues."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_receptor_ensemble as ens  # noqa: E402

SOURCE_PDBS = ["7H1X", "7H1P", "7H23", "7H1I", "5H4I", "7H1N",
               "7H2O", "7H1T", "7H1J"]


def write_receptor(pdb: str, out_dir: Path):
    path = ens.PDB_DIR / f"{pdb}.pdb"
    if not path.is_file():
        raise FileNotFoundError(path)
    ref_atoms, ref_ca = ens.parse_pdb(ens.REF)
    ref_fields = ens.reference_fields(ens.REF)
    atoms, ca = ens.parse_pdb(path)
    selected = ens.best_pair(ref_ca, ca)
    if selected is None:
        raise RuntimeError(f"{pdb}: no chain-pair alignment")
    _, _, assignment, rotation, mc, rc = selected
    transformed = {
        key: {name: rotation @ (xyz - mc) + rc for name, xyz in names.items()}
        for key, names in atoms.items()
    }
    lines = []
    for ref_chain in ("A", "B"):
        for ref_key in sorted((k for k in ref_atoms if k[0] == ref_chain),
                              key=lambda k: (k[1], k[2])):
            chain, resseq, icode, resname = ref_key
            mobile_chain = dict(assignment)[ref_chain]
            mobile_key = (mobile_chain, resseq, icode, resname)
            if mobile_key not in transformed:
                continue
            for name, ref_xyz in ref_atoms[ref_key].items():
                if name.startswith("H") or name not in transformed[mobile_key]:
                    continue
                xyz = transformed[mobile_key][name]
                field = ref_fields[(ref_chain, resseq, icode, resname, name)]
                lines.append(
                    f"ATOM  {len(lines)+1:5d} {field['name_field']} {resname:>3s} "
                    f"{chain}{resseq:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                    f"  1.00  0.00          {field['element']}")
        lines.append("TER")
    lines.append("END")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_pdb = out_dir / f"src_{pdb}.pdb"
    out_pdbt = out_dir / f"src_{pdb}.pdbt"
    out_pdb.write_text("\n".join(lines) + "\n")
    subprocess.run([str(ens.OBABEL), str(out_pdb), "-O", str(out_pdbt),
                    "-xr", "-xc"], check=True, capture_output=True)
    print(f"wrote {out_pdb} and {out_pdbt}")


def main() -> int:
    out = ROOT / "analysis/receptor_ensemble/receptors"
    for pdb in SOURCE_PDBS:
        write_receptor(pdb, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
