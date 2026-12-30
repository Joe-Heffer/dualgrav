#!/usr/bin/env bash
# Regenerate every result with one command. See docs/code/reproducing.md.
#
# It runs each script in turn, carries on after a failure, and writes
# manifest.json with the commit, the environment and a hash of every file.
# The locked Stage 1 held-out runs are never run from here. --real also repeats
# the steps that read survey data already in data/.
#
# Usage: scripts/reproduce.sh [--real] [--list] [--output-dir DIR] [--data-dir DIR]
set -uo pipefail

SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT=results
DATA=data
REAL=0
LIST=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --real) REAL=1 ;;
    --list) LIST=1 ;;
    --output-dir) OUTPUT="${2:?--output-dir needs a folder}"; shift ;;
    --data-dir) DATA="${2:?--data-dir needs a folder}"; shift ;;
    --help | -h) sed -n '2,9s/^# \{0,1\}//p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
  shift
done

FAILED=()
step() {
  local script="$1"
  shift
  if [[ ${LIST} -eq 1 ]]; then
    echo "${script}${*:+ $*}"
    return
  fi
  echo "== ${script} $*"
  local start=${SECONDS}
  uv run --locked python "${SCRIPTS}/${script}" "$@" --output-dir "${OUTPUT}" ||
    FAILED+=("${script} $*")
  echo "== ${script} took $((SECONDS - start)) s"
}

# In order, because some steps read what an earlier one wrote.
step toy_reference_table.py
step self_gravity_table.py
step self_gravity_figure.py
step animation_data.py
step explain_figures.py --data-dir "${DATA}"
step convergence_table.py
step self_gravity_convergence.py
step late_convergence.py
step self_gravity_late.py --stage sweep
step self_gravity_late.py --stage noise
step self_gravity_late.py --stage proposed
step self_gravity_late.py --stage mixing
step forcing_table.py --check
step forcing_search.py
step realistic_breathing.py
step banik_figures.py
step velocity_test_table.py
step diagnostic_checks.py
step make_mock.py
step first_pass_jeans.py --data-dir "${DATA}"
step errors_table.py --data-dir "${DATA}"
step parallax_smearing_table.py
step null_test_2.py
step full_height_table.py
step flexible_fit_table.py
step pulsar_detectability.py
step li_widrow_force_check.py
step h3_joint_test.py
step stage2_cause_budget_mock.py
step stage1_training_design.py --settings coarse
# Up to an hour on 4 cores, and about 12 GB of memory. Training runs only.
step stage1_training_design.py --settings held_out
step stage1_settings_comparison.py \
  --coarse "${OUTPUT}/stage1_training_coarse_settings.json" \
  --fine "${OUTPUT}/stage1_training_held_out_settings.json"
step dark_matter_error.py \
  --input "${OUTPUT}/stage1_training_held_out_settings.json"

if [[ ${REAL} -eq 1 ]]; then
  step select_first_pass_sample.py --data-dir "${DATA}"
  step first_pass_jeans.py --real --data-dir "${DATA}"
  step tilt_table.py --data-dir "${DATA}"
  step audit_counts.py --data-dir "${DATA}"
  step selection_model.py --data-dir "${DATA}"
  step slice_inputs.py --data-dir "${DATA}"
  # This replaces the mock run above with the measured distribution of radius.
  step null_test_2.py --measured-radii "${DATA}"
  step dust_labels.py --data-dir "${DATA}"
  step errors_table.py --real --data-dir "${DATA}"
  step purity_table.py --data-dir "${DATA}"
  # It queries the Gaia archive, unless its counts are already saved in data/.
  step tracer_counts.py --data-dir "${DATA}"
fi

[[ ${LIST} -eq 1 ]] && exit 0

uv run --locked python "${SCRIPTS}/results_manifest.py" write --output-dir "${OUTPUT}" ||
  FAILED+=("results_manifest.py")

if [[ ${#FAILED[@]} -gt 0 ]]; then
  printf 'Failed: %s\n' "${FAILED[@]}"
  exit 1
fi
echo "All steps succeeded"
