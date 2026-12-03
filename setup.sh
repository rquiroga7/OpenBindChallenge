#!/usr/bin/env bash
# Set up the OpenBindChallenge docking workspace.
#
# Installs the vinardock-skill dependency, PLIP, and the validation
# environment. Everything except the cloned skill lives under .tools/ or
# vinardock-skill/.tools/, all of which are gitignored.
set -euo pipefail

cd "$(dirname "$0")"
ROOT="$PWD"
SKILL="$ROOT/vinardock-skill"

if [[ "$(uname -s)" != "Linux" || "$(uname -m)" != "x86_64" ]]; then
    echo "vinardock-skill requires Linux x86_64 (found $(uname -s) $(uname -m))." >&2
    exit 1
fi
if ! command -v python3 >/dev/null; then
    echo "python3 is required." >&2
    exit 1
fi

# 1. Clone the skill (kept as an external dependency, not committed).
if [[ ! -d "$SKILL/.git" ]]; then
    echo "==> cloning vinardock-skill"
    git clone https://github.com/arloa/vinardock-skill.git "$SKILL"
fi

# 2. Register the skill for OpenCode in this project.
mkdir -p "$ROOT/.opencode/skills"
ln -sfn ../../vinardock-skill "$ROOT/.opencode/skills/vinardock-skill"

# 3. Install a local uv (used only to provision the PLIP venv).
if [[ ! -x "$ROOT/.tools/uvbin/uv" ]]; then
    echo "==> installing uv into .tools/uvbin"
    mkdir -p "$ROOT/.tools/uvbin"
    archive="$ROOT/.tools/uvbin/uv.tar.gz"
    curl -fsSL \
        https://github.com/astral-sh/uv/releases/latest/download/uv-x86_64-unknown-linux-gnu.tar.gz \
        -o "$archive"
    tar -xzf "$archive" -C "$ROOT/.tools/uvbin" --strip-components=1
    rm -f "$archive"
fi

# 4. Install PLIP and record the bundled binary/parameter paths.
echo "==> installing PLIP (this needs network access)"
PATH="$ROOT/.tools/uvbin:$PATH" python3 "$SKILL/scripts/setup.py" install

# 5. Validation environment: challenge validator + PoseBusters.
if [[ ! -x "$ROOT/.tools/validate-venv/bin/python" ]]; then
    echo "==> creating validation venv"
    "$ROOT/.tools/uvbin/uv" venv --python python3 "$ROOT/.tools/validate-venv"
fi
echo "==> installing validation packages"
"$ROOT/.tools/uvbin/uv" pip install \
    --python "$ROOT/.tools/validate-venv/bin/python" \
    mdanalysis rdkit posebusters gemmi

echo
echo "==> probe"
python3 "$SKILL/scripts/setup.py" probe

cat <<'EOF'

Setup complete.

Next:
  ./scripts/run_ensemble.sh          # dock the 400 ligands with 20 seeds
  .tools/validate-venv/bin/python scripts/select_poses.py \
      --runs 'runs/zika_v1_std_s*' --out selection/consensus.json
  python3 scripts/build_submission.py \
      --selection selection/hybrid.json --out submission/hybrid
  .tools/validate-venv/bin/python scripts/validate_submission.py submission/hybrid.zip
EOF
