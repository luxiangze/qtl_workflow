#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)
RUN_DIR="${1:-${RUN_DIR:-$ROOT/workflow/eQTL-workflow_20261106}}"
CONFIG_FILE="${2:-${CONFIG_FILE:-$RUN_DIR/config/tu-eqtl.yaml}}"
WORK="$RUN_DIR/work"
CONTROLLER="$ROOT/.pixi/envs/default/bin"  # root pixi default environment
SNAKEFILE="$ROOT/workflow/eQTL-workflow/Snakefile"
PROFILE="$ROOT/config/profiles/slurm"
mkdir -p "$WORK" "$WORK/slurm"
exec 9>"$WORK/run.lock"
flock -n 9 || { printf 'Another tu-eqtl controller is running for %s\n' "$RUN_DIR" >&2; exit 1; }
printf '%s\n' "$$" > "$WORK/run.pid"
trap 'printf "failed %s\n" "$(date --iso-8601=seconds)" > "$WORK/run.status"' ERR
export PATH="$CONTROLLER:$HOME/miniforge3/bin:$PATH"
export CONDA_CHANNEL_PRIORITY=strict
export XDG_CACHE_HOME="$WORK/cache"
cd "$ROOT"
ARGS=(-s "$SNAKEFILE" --configfile "$CONFIG_FILE"
      --workflow-profile "$PROFILE" --directory "$WORK"
      --slurm-logdir "$WORK/slurm")
# Optional extra snakemake arguments for the full run only, e.g.
#   TU_EQTL_EXTRA_ARGS="--rerun-triggers mtime"
# The pilot stages always run without them.
FULL_ARGS=("${ARGS[@]}")
if [ -n "${TU_EQTL_EXTRA_ARGS:-}" ]; then
  # shellcheck disable=SC2206
  FULL_ARGS+=(${TU_EQTL_EXTRA_ARGS})
fi
printf 'waiting_input_checksums %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
python - "$CONFIG_FILE" <<'PY'
import json
import sys
import time
from pathlib import Path
import yaml

config = yaml.safe_load(Path(sys.argv[1]).read_text())
report = config.get("local_batch_checksum_report")
if report:
    path = Path(report)
    deadline = time.monotonic() + 14400
    while not path.is_file():
        if time.monotonic() >= deadline:
            raise TimeoutError(f"local batch checksum report not available: {path}")
        time.sleep(30)
    audit = json.loads(path.read_text())
    if audit["status"] != "passed":
        raise ValueError(f"local batch checksum verification failed: {path}")
    print(f"Local batch checksums passed: {audit['files']} files; report: {path}", flush=True)
PY
printf 'preparing_pilot_environments %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
snakemake "${ARGS[@]}" --conda-create-envs-only --cores 2 pilot
printf 'pilot_running %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
snakemake "${ARGS[@]}" pilot
python "$ROOT/workflow/eQTL-workflow/scripts/pilot_qc.py" --config "$CONFIG_FILE"
printf 'preparing_full_environments %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
snakemake "${FULL_ARGS[@]}" --conda-create-envs-only --cores 2
printf 'full_running %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
# --keep-going: a single failed sample must not freeze the scheduler and leave
# the remaining samples unprocessed.  The exit status is still propagated below.
FULL_RC=0
snakemake "${FULL_ARGS[@]}" --keep-going || FULL_RC=$?
STATUS=$(python -c 'import sys,yaml; cfg=yaml.safe_load(open(sys.argv[1])); print("preprocessed_pending_eqtl_review" if cfg.get("eqtl", {}).get("pending_review_samples") else "completed")' "$CONFIG_FILE")
if [ "$FULL_RC" -ne 0 ]; then
    printf 'preprocessing_incomplete %s\n' "$(date --iso-8601=seconds)" > "$WORK/run.status"
    exit "$FULL_RC"
fi
printf '%s %s\n' "$STATUS" "$(date --iso-8601=seconds)" > "$WORK/run.status"
