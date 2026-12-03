# Reproducing the PDB holo-structure scan

The 267 RCSB entry IDs are in `data/pdb_holo_ids.txt`.

```bash
mkdir -p /tmp/pdb_holo
while read -r id; do
  if ! curl -fsSL "https://files.rcsb.org/download/${id}.pdb" \
       -o "/tmp/pdb_holo/${id}.pdb"; then
    curl -fsSL "https://files.rcsb.org/download/${id}.cif" \
      -o "/tmp/pdb_holo/${id}.cif"
  fi
done < data/pdb_holo_ids.txt
```

Some entries are mmCIF-only. Convert them with gemmi (installed by
`setup.sh`):

```bash
.tools/validate-venv/bin/python - <<'EOF'
import gemmi, glob, os
for cif in glob.glob("/tmp/pdb_holo/*.cif"):
    st = gemmi.read_structure(cif)
    st.setup_entities()
    st.write_pdb(cif[:-4] + ".pdb")
EOF
```

Then scan and align the structures to `29HN`:

```bash
.tools/validate-venv/bin/python scripts/scan_pdb_holo.py \
  --pdb_dir /tmp/pdb_holo --out_dir analysis/pdb_holo
```

This writes `holo_ligands.csv` and `ligands/*.pdb` (the latter is
gitignored; only the nine `analog_ligands/` used in the report are
committed).

`predicted_ligands.csv` is derived from the selected poses in
`selection/hybrid.json` and the receptor in
`runs/zika_v1_std_s42/analysis/blind_challenge_001_receptor.pdb`; it
contains each prediction's centroid and 4 Å contact residues.

`analog_comparison.csv` maps the closest public analogues to challenge
compounds by Morgan fingerprint and compares the common scaffold in the
`29HN` frame. See `REPORT.md` for the interpretation.
