# Reproducing the conformational-diversity analysis

Download and convert the 267 PDB entries as described in
`analysis/pdb_holo/README.md`, then run:

```bash
.tools/validate-venv/bin/python scripts/analyze_conformational_diversity.py \
  --pdb_dir /tmp/pdb_holo \
  --out_dir analysis/conformational_diversity
```

The script selects one chain pair per entry, requires at least 150 shared
Cα atoms with `29HN`, superposes each structure, and writes the CSVs and
plots described in `REPORT.md`. Use `--limit N` for a quick test and
`--no_plots` to skip figure generation.
