# Harper simulations with coding errors fixed

These scripts copy `scripts/harper_code_minor_edits/` and apply the two agreed
programming corrections:

1. Offspring loops use `seq_len()` so zero assigned children produces zero births.
2. Poisson offspring counts use random tie-breaking for equal fitness scores,
   preserving every sampled count. When fitness is untied, the allocation and
   random-number state match the original implementation.

Both corrections are applied together. The selection and lekking models execute
the corrected Poisson branch. The no-selection script contains a corrected copy
of that branch but does not execute it at its default settings; the nonheritable
model also remains substantively unchanged. Half-sibling exclusions, correlation
populations and weighting, pooling, and preference distributions are unchanged.
The only additional execution changes are closing each parallel cluster and
allowing one simulation to use one worker.

All original settings are retained: master seed 15112026, 100 repetitions per
preference setting, preferences 1-10, 100 generations, 300 founders, ten traits,
40 loci per trait/preference, mutation probability .01, and selection ideal 60.
The two control models should match an original run using the same seeds and
software. Corrected selection and lekking trajectories can diverge even with
matching starting seeds, because changed births and tie-breaking consume random
numbers differently.

## Run on MSI

From the repository root:

```bash
git pull --ff-only origin main
bash scripts/computational_reproducibility_harper_errors_fixed.sh
```

The launcher submits a setup job, four Slurm arrays (ten preference settings
each, up to forty simulation jobs running concurrently), and a final analysis
job. Each simulation job requests 32 CPUs, 64 GB and 24 hours on `msismall`.
It uses the same `R/4.4.0-openblas-rocky8` module as the original runner.
Submission does not require an interactive compute allocation or a separate
`sbatch` command. The setup job installs missing packages and runs the correction
checks; simulations depend on its success, and analysis depends on all arrays.

By default the comparison uses the authors' deposited CSVs. To compare with a
completed original MSI run using the same seed settings, pass its data directory:

```bash
bash scripts/computational_reproducibility_harper_errors_fixed.sh submit \
  output/computational_reproducibility/latest/regenerated_data
```

Use the actual completed run directory if `latest` points to an unfinished run.
The launcher freezes both code and the selected reference CSVs at submission.
An incomplete reference dataset will fail setup before simulations start. Comparisons with
deposited data include variation from different seeds and must not attribute
every small numerical difference to the corrections.

## Outputs

Each submission writes to a new directory under
`output/computational_reproducibility_harper_errors_fixed/`; `latest` points to
the newest submission. Original reproduction results are not overwritten.

- `jobs.tsv`: submitted job IDs; use `squeue --me` to monitor progress.
- `logs/correction_checks.txt`: executable regression-check results.
- `reference_source.txt`, `reference_data/`, `code/`: frozen input provenance.
- `regenerated_data/`: all four corrected model CSVs.
- `regenerated_analysis/figures.pdf` and `correlations.txt`: the original eight
  plots and original pooled correlation tests, applied to corrected results.
- `comparison/headline_correlations.csv`: original-style correlations for each source.
- `comparison/late_generation_changes.csv`: corrected minus reference means for
  generations 50-100, separately for each model and preference setting.
- `comparison/late_generation_summary.csv`: those means and Monte Carlo SEs
  computed across independent repetitions after averaging within each trajectory.
- `comparison/population_summary.csv`: population-size means and ranges.
- `comparison/*_comparison.pdf`: overlays of the five recorded outcomes, with
  panels for all ten preference settings. Trait/preference outcomes are population
  means averaged over the ten dimensions; the original CSVs do not retain their
  within-population variances.
- `comparison/report.txt`: interpretation notes and numerical summary.
- `complete.txt`: written only after every analysis succeeds. Its absence means
  the run is incomplete, even if some output files already exist.

The pooled Pearson tests are retained for comparability with the paper; their
nominal P-values treat dependent generations as independent and should not be
used as the main evidence for an effect of correction. Compare the trajectories,
late-generation effects, Monte Carlo uncertainty, and population diagnostics.

Run the small regression checks locally, without launching the full simulation:

```bash
Rscript --vanilla scripts/harper_code_errors_fixed/ABM_Checks.R
```
