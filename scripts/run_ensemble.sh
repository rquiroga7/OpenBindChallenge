#!/usr/bin/env bash
# Dock all 400 challenge ligands with an ensemble of vinardock seeds.
#
# The first seed prepares the receptor/ligands; the remaining seeds reuse
# that prep directory, so only docking + analysis is repeated.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT="$PWD"

SEEDS="${SEEDS:-20}"
FIRST_SEED="${FIRST_SEED:-42}"
THREADS="${THREADS:-$(nproc)}"
RUN_PREFIX="zika_v1_std_s"

if [[ ! -d vinardock-skill ]]; then
    echo "vinardock-skill is missing; run ./setup.sh first." >&2
    exit 1
fi

mkdir -p runs

for i in $(seq 0 $((SEEDS - 1))); do
    seed=$((FIRST_SEED + i))
    run_dir="runs/${RUN_PREFIX}${seed}"
    echo "==> seed ${seed} (${run_dir})"

    if [[ $i -gt 0 && ! -d "${run_dir}/prep" ]]; then
        mkdir -p "${run_dir}"
        cp -a "runs/${RUN_PREFIX}${FIRST_SEED}/prep" "${run_dir}/prep"
    fi

    python3 vinardock-skill/scripts/pipeline.py workflow \
        --run_dir "${run_dir}" \
        --prepare_receptor data/29HN.pdb \
        --prepare_ligand data/ligands.smi \
        --prepare_autobox_ligand data/autobox_ref.pdb \
        --autobox 8 \
        --recipe standard \
        --drop_hetatm \
        --pose 1 \
        --threads "${THREADS}" \
        --conformations 20 \
        --seed "${seed}"
done

echo "==> selecting poses"
.tools/validate-venv/bin/python scripts/select_poses.py \
    --runs 'runs/zika_v1_std_s*' --out selection/consensus.json --method consensus
.tools/validate-venv/bin/python scripts/select_poses.py \
    --runs 'runs/zika_v1_std_s*' --out selection/global_min.json --method global_min
.tools/validate-venv/bin/python scripts/select_poses.py \
    --runs 'runs/zika_v1_std_s*' --out selection/hybrid_base.json --method hybrid

echo "==> done"
echo "Build a submission with:"
echo "  python3 scripts/build_submission.py --selection selection/hybrid_base.json --out submission/hybrid"
echo "The committed selection/hybrid.json includes four manual PoseBusters fixes."
