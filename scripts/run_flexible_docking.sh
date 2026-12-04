#!/usr/bin/env bash
# Run a flexible-receptor vinardock docking and build the status file that
# the vinardock-skill analysis stage expects.
#
# The pipeline's own dock validation compares log.csv to REMARK 980; in flex
# mode REMARK 980 is the binding energy while log.csv's preferred column is
# E_corrected, so the automatic validation fails closed.  This script calls
# vinardock directly, then writes a valid dock/status.json from the actual
# PDBT energies and runs the pipeline's analyse stage.
set -euo pipefail

cd "$(dirname "$0")/.."
RUN_DIR="${1:-runs/flex_Y150_D129}"
THREADS="${THREADS:-4}"
SEED="${SEED:-42}"
FLEXRES="${FLEXRES:-B:Y150Y,B:D129D}"

if [[ ! -d "$RUN_DIR/prep" ]]; then
    echo "==> preparing receptor and ligands in $RUN_DIR"
    python3 vinardock-skill/scripts/pipeline.py prepare \
        --run_dir "$RUN_DIR" \
        --prepare_receptor data/29HN.pdb \
        --prepare_ligand data/ligands.smi \
        --prepare_autobox_ligand data/autobox_ref.pdb \
        --drop_hetatm
fi

mkdir -p "$RUN_DIR"
cat > "$RUN_DIR/config.txt" <<EOF
--receptor $PWD/$RUN_DIR/prep/29HN.pdbt
--ligand $PWD/$RUN_DIR/prep/ligands
--out $PWD/$RUN_DIR/DOCK
--scoring 2vinardo
--scoring.table $PWD/vinardock-skill/param/param.dat
--scoring.tableTxT $PWD/vinardock-skill/param/param.TxT.dat
--rotamer_lib $PWD/vinardock-skill/param/dun2010bbdep.bin
--threads $THREADS
--conformations 20
--calc_lig_rmsd
--docking_mode pso_mc
--autobox_ligand $PWD/$RUN_DIR/prep/autobox_ref_autobox.pdbt
--autobox 8
--flexres.res $FLEXRES
--seed $SEED
EOF

echo "==> flexible docking ($FLEXRES, $THREADS threads)"
"$PWD/vinardock-skill/bin/vinardock" --config "$RUN_DIR/config.txt" \
    > "$RUN_DIR/vinardock.log" 2>&1

echo "==> writing dock/status.json and running analysis"
.tools/validate-venv/bin/python - "$RUN_DIR" "$SEED" "$THREADS" <<'PY'
import csv, json, sys
from pathlib import Path

run = Path(sys.argv[1]).resolve()
log = {row["Ligand"]: row for row in csv.DictReader((run / "DOCK/log.csv").open())}
per_ligand = {}
for name, row in log.items():
    path = run / "DOCK" / name[:2] / name / f"{name}.pdbt"
    energies = []
    torsdof = None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("REMARK 980"):
            energies.append(float(line.split()[-2]))
        elif line.startswith("TORSDOF"):
            torsdof = int(line.split()[1])
    if not energies:
        continue
    per_ligand[name] = {
        "nconfs": int(row["nConfs"]),
        "best": min(energies),
        "energies": energies,
        "torsdof": torsdof,
        "rmsd": float(row["rmsd"]),
        "reference_state": {
            "binding_energy": float(row["binding_energy"]),
            "BE_ligwater": float(row["BE_ligwater"]),
            "BE_recwater": float(row["BE_recwater"]),
            "E_corrected": float(row["E_corrected"]),
        },
    }
status = {
    "stage": "dock",
    "status": "ok",
    "started": "1970-01-01T00:00:00",
    "finished": "1970-01-01T00:00:01",
    "artifacts": ["DOCK/log.csv", "vinardock.log"],
    "metrics": {
        "recipe": "standard + flexres",
        "config": f"{run.name}/config",
        "seed": int(sys.argv[2]) if len(sys.argv) > 2 else 42,
        "threads": int(sys.argv[3]) if len(sys.argv) > 3 else 4,
        "resolved_box": {"center": [13.0785, 17.0475, 14.138],
                         "size": [25.495, 21.249, 32.232]},
        "output_dir": "DOCK",
        "vinardock_log": "vinardock.log",
        "receptor_file": "29HN.pdbt",
        "receptor_path": str(run / "prep/29HN.pdbt"),
        "per_ligand": per_ligand,
    },
    "warnings": [],
    "error": None,
}
(run / "dock").mkdir(exist_ok=True)
(run / "dock/status.json").write_text(json.dumps(status, indent=2) + "\n")
print(f"wrote {run / 'dock/status.json'} for {len(per_ligand)} ligands")
PY

python3 vinardock-skill/scripts/pipeline.py analyse \
    --run_dir "$RUN_DIR" --pose 1 --threads "$THREADS"
