#!/bin/bash -l
#SBATCH --partition=msismall
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=24:00:00

# Run on MSI: bash scripts/computational_reproducibility_harper_errors_fixed.sh
# Optional: append "submit /path/to/original_run/regenerated_data" to compare
# with a completed original MSI run instead of the deposited results.
# The first call submits jobs. Slurm then calls this file with a stage name.
set -eu
stage=${1:-submit}
models="no-selection selection non-heritable-preferences lekking"

# ==============================================================================
# Submit setup, four simulation arrays, and the final analysis
# ==============================================================================
if [ "$stage" = submit ]; then
  if ! command -v sbatch > /dev/null; then
    echo "Run this script on MSI, where sbatch is available." >&2
    exit 1
  fi

  project_dir=$(cd "$(dirname "$0")/.." && pwd)
  cd "$project_dir"
  reference_dir=${2:-$project_dir/harper_2025/zrv5h-osfstorage-archive}
  reference_dir=$(cd "$reference_dir" && pwd)
  for suffix in 0 1 0_0h2 1_lek; do
    if [ ! -f "$reference_dir/Combined_Assortative_Output_N300g0_M.01_diff-rep${suffix}.csv" ]; then
      echo "Missing reference results in $reference_dir (diff-rep${suffix})." >&2
      exit 1
    fi
  done
  output_dir="$project_dir/output/computational_reproducibility_harper_errors_fixed"
  run_dir="$output_dir/msi_$(date -u +%Y%m%dT%H%M%SZ)_$$"
  mkdir -p "$run_dir/logs" "$run_dir/code/original" "$run_dir/regenerated_data" "$run_dir/reference_data"
  ln -sfn "$(basename "$run_dir")" "$output_dir/latest"

  # Freeze the code so later edits cannot affect queued jobs.
  cp scripts/harper_code_errors_fixed/*.R "$run_dir/code/"
  cp scripts/harper_code_minor_edits/*.R "$run_dir/code/original/"
  cp scripts/computational_reproducibility_harper_errors_fixed.sh "$run_dir/code/"
  for suffix in 0 1 0_0h2 1_lek; do
    cp "$reference_dir/Combined_Assortative_Output_N300g0_M.01_diff-rep${suffix}.csv" "$run_dir/reference_data/"
  done
  printf '%s\n' "$reference_dir" > "$run_dir/reference_source.txt"
  script="$run_dir/code/computational_reproducibility_harper_errors_fixed.sh"
  logs="$run_dir/logs/%x_%A_%a.log"
  git rev-parse HEAD > "$run_dir/git_commit.txt"
  printf 'stage\tjob_id\n' > "$run_dir/jobs.tsv"
  trap 'echo "Submission stopped. Check $run_dir/jobs.tsv before retrying." >&2' EXIT

  # Install packages, test the fixes and analyse the reference results first.
  setup_job=$(sbatch --parsable --job-name=harper_fixed_setup --output="$logs" \
    --cpus-per-task=2 --mem=8G --time=02:00:00 \
    "$script" setup "$project_dir" "$run_dir")
  setup_job=${setup_job%%;*}  # Remove the cluster name if Slurm appends one.
  printf 'setup\t%s\n' "$setup_job" >> "$run_dir/jobs.tsv"

  # Each array can run all ten preference settings at once.
  # All four model arrays can run together: at most forty simulation jobs.
  after_simulations="afterok"
  for model in $models; do
    job=$(sbatch --parsable --job-name="harper_fixed_$model" --output="$logs" \
      --array=1-10%10 --dependency="afterok:$setup_job" --kill-on-invalid-dep=yes \
      "$script" simulate "$project_dir" "$run_dir" "$model")
    job=${job%%;*}
    printf '%s\t%s\n' "$model" "$job" >> "$run_dir/jobs.tsv"
    after_simulations="$after_simulations:$job"
  done

  # Combine and analyse only after every simulation job succeeds.
  analysis_job=$(sbatch --parsable --job-name=harper_fixed_analysis --output="$logs" \
    --cpus-per-task=1 --mem=8G --time=01:00:00 \
    --dependency="$after_simulations" --kill-on-invalid-dep=yes \
    "$script" analyse "$project_dir" "$run_dir")
  analysis_job=${analysis_job%%;*}
  printf 'analyse\t%s\n' "$analysis_job" >> "$run_dir/jobs.tsv"
  trap - EXIT

  cat "$run_dir/jobs.tsv"
  echo "Results: $run_dir"
  echo "Reference: $reference_dir"
  echo "Monitor jobs: squeue --me"
  exit 0
fi

# ==============================================================================
# Compute-node setup, shared by all jobs
# ==============================================================================
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "The setup, simulate, and analyse stages must run through Slurm." >&2
  exit 1
fi
project_dir=$2
run_dir=$3
code_dir="$run_dir/code"
cd "$project_dir"

module purge
module load R/4.4.0-openblas-rocky8
export R_LIBS_USER="$project_dir/.R-library/4.4.0-openblas-rocky8"
mkdir -p "$R_LIBS_USER"
# Each R worker uses one CPU; prevent nested BLAS/OpenMP threads.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module list

case "$stage" in
  setup)
    # Install once, before the simulation arrays start.
    Rscript --vanilla - "$run_dir/reference_data" <<'RSCRIPT' > "$run_dir/logs/environment.txt" 2>&1
packages <- c("dplyr", "tidyr", "truncnorm", "ggplot2", "colorspace",
              "iterators", "parallel", "foreach", "doParallel", "here")
installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
missing <- packages[!installed]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org", Ncpus = 2)
}
for (package in packages) library(package, character.only = TRUE)
sessionInfo()

# Reject incomplete reference runs before starting the expensive simulations.
files <- list.files(commandArgs(TRUE)[1], full.names = TRUE,
                    pattern = "^Combined_Assortative_Output_.*[.]csv$")
stopifnot(length(files) == 4L)
for (file in files) {
  data <- read.csv(file, row.names = 1)
  stopifnot(
    nrow(data) == 100000L,
    all(data$num_prefs %in% 1:10), all(data$gen %in% 1:100),
    length(unique(data$sim)) == 100L,
    anyDuplicated(data[c("num_prefs", "sim", "gen")]) == 0L
  )
}
RSCRIPT
    Rscript --vanilla "$code_dir/ABM_Checks.R" "$code_dir" "$code_dir/original" \
      > "$run_dir/logs/correction_checks.txt" 2>&1
    Rscript --vanilla "$code_dir/ABM_Analyses.R" \
      "$run_dir/reference_data" "$run_dir/reference_analysis"
    ;;

  simulate)
    model=$4
    preference=$SLURM_ARRAY_TASK_ID
    model_dir="$run_dir/models/$model/preference_$preference"
    mkdir -p "$model_dir"
    cd "$model_dir"
    # The R scripts retain master seed 15112026 and the original model settings.
    Rscript --vanilla "$code_dir/ABM_Assortative_${model}.R" "$preference"
    ;;

  analyse)
    # Gather the ten batches for each model and use the authors' combining code.
    for model in $models; do
      combined_dir="$run_dir/models/$model/combined"
      mkdir -p "$combined_dir"
      for preference in 1 2 3 4 5 6 7 8 9 10; do
        batch_dir="$run_dir/models/$model/preference_$preference"
        cp "$batch_dir"/Assortative_output_*.csv "$combined_dir/"
      done
      (
        cd "$combined_dir"
        Rscript --vanilla "$code_dir/ABM_Assortative_${model}.R" combine
      )
      cp "$combined_dir"/Combined_Assortative_Output_*.csv "$run_dir/regenerated_data/"
    done

    # Check that every model contains the complete, unique simulation grid.
    Rscript --vanilla - "$run_dir/regenerated_data" <<'RSCRIPT'
files <- list.files(commandArgs(TRUE)[1], full.names = TRUE,
                    pattern = "^Combined_Assortative_Output_.*[.]csv$")
stopifnot(length(files) == 4L)
for (file in files) {
  data <- read.csv(file, row.names = 1)
  stopifnot(
    nrow(data) == 100000L,
    all(data$num_prefs %in% 1:10),
    all(data$sim %in% 1:100),
    all(data$gen %in% 1:100),
    anyDuplicated(data[c("num_prefs", "sim", "gen")]) == 0L
  )
}
RSCRIPT
    Rscript --vanilla "$code_dir/ABM_Analyses.R" \
      "$run_dir/regenerated_data" "$run_dir/regenerated_analysis"
    Rscript --vanilla "$code_dir/ABM_Compare.R" \
      "$run_dir/regenerated_data" "$run_dir/reference_data" "$run_dir/comparison"
    date -u > "$run_dir/complete.txt"
    ;;

  *)
    echo "Unknown stage: $stage" >&2
    exit 1
    ;;
esac
