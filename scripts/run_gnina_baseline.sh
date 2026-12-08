#!/usr/bin/env bash
# GNINA 1.3.3 baseline on CPU.
#
# The CPU-only GNINA build is very slow when the CNN is inside the docking
# search, so we run the equivalent two-step protocol used by GNINA's default
# "rescore" mode:
#   1. Vina search with --cnn_scoring none, 9 modes;
#   2. GNINA default CNN ensemble rescoring of those 9 poses;
#   3. select the highest-CNNscore pose.
set -euo pipefail

cd "$(dirname "$0")/.."
GNINA="${GNINA:-$PWD/.tools/gnina_local/bin/gnina}"
RECEPTOR="${RECEPTOR:-$PWD/data/29HN_clean.pdb}"
LIG_DIR="${LIG_DIR:-$PWD/analysis/baselines/ligands/sdf}"
OUT="${OUT:-$PWD/analysis/baselines/gnina}"
JOBS="${JOBS:-6}"
EXHAUSTIVENESS="${EXHAUSTIVENESS:-8}"
NUM_MODES="${NUM_MODES:-9}"

mkdir -p "$OUT/search" "$OUT/rescore" "$OUT/poses" "$OUT/logs"

run_one() {
    local lig="$1"
    local name
    name="$(basename "$lig" .sdf)"
    if [[ -s "$OUT/poses/$name.pdb" ]]; then
        return 0
    fi
    "$GNINA" -r "$RECEPTOR" -l "$lig" \
        --center_x 13.0785 --center_y 17.0475 --center_z 14.138 \
        --size_x 22.607 --size_y 21.249 --size_z 28.640 \
        --no_gpu --cpu 4 --exhaustiveness "$EXHAUSTIVENESS" --num_modes "$NUM_MODES" \
        --seed 42 --cnn_scoring none \
        --out "$OUT/search/$name.sdf" \
        > "$OUT/logs/$name.search.log" 2>&1
    "$GNINA" -r "$RECEPTOR" -l "$OUT/search/$name.sdf" \
        --score_only --no_gpu --cpu 4 \
        --out "$OUT/rescore/$name.sdf" \
        > "$OUT/logs/$name.rescore.log" 2>&1
    .tools/validate-venv/bin/python scripts/select_gnina_pose.py \
        "$OUT/rescore/$name.sdf" "$OUT/poses/$name.pdb"
}
export -f run_one
export GNINA RECEPTOR OUT EXHAUSTIVENESS NUM_MODES

ls "$LIG_DIR"/*.sdf | xargs -P "$JOBS" -I{} bash -c 'run_one "$@"' _ {}

echo "GNINA poses: $(ls "$OUT/poses" | wc -l)"
