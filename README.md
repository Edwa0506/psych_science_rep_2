# Reproduction of Harper & Zietsch (2025)

Computational reproduction of "Assortative Mating Is a Natural Consequence of
Heritable Variation in Preferences and Preferred Traits" (Psychological
Science, 36(10), 771-779), prepared for the second Institute for Replication
x Psychological Science project.

Authors: Tobias Edwards and Luca Donghi.

The simulations were run on the supercomputing cluster of the Minnesota
Supercomputing Institute (MSI).

Kaitlyn T. Harper and Brendan P. Zietsch's [article](https://doi.org/10.1177/09567976251365900)
and [original replication materials](https://doi.org/10.17605/OSF.IO/X7WG3)
are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The copies in `harper_2025/` are unmodified. Our changes to the scripts are described below.

## Contents

| Folder | What it holds |
|---|---|
| `harper_2025/` | The article, its supplement and the authors' replication package, unmodified |
| `scripts/harper_code_minor_edits/` | The authors' scripts with a seed (15112026), cluster settings and file paths added. The model is unchanged |
| `scripts/harper_code_errors_fixed/` | The same scripts with two coding corrections. See the README in that folder |
| `scripts/computational_reproducibility.sh` | Runs the reproduction on the MSI cluster |
| `scripts/computational_reproducibility_harper_errors_fixed.sh` | Runs the corrected simulations and compares them with the original results |
| `scripts/review_results.R` | Reviews the deposited outputs and both completed MSI runs, including direct effects of the coding corrections |
| `i4r_report/` | The reproduction report (LaTeX source and PDF) |
| `output/` | Results |

## How to reproduce

The simulations need a Slurm cluster. From the repository root on MSI:

    bash scripts/computational_reproducibility.sh
    bash scripts/computational_reproducibility_harper_errors_fixed.sh

Each run writes to a new folder under `output/`. A run is complete only when
its folder contains `complete.txt`.

After downloading the completed MSI results, review them locally from the
repository root:

    Rscript --vanilla scripts/review_results.R

This reads the two fixed MSI run directories named at the top of the script.
It writes checks, comparison tables, figures, and `review.txt` under
`output/results_review/`. Monte Carlo intervals use simulation repetitions,
with generations 50-100 averaged within each repetition. The original and
corrected MSI runs are paired by starting seed when estimating correction effects.
The review installs its R packages if they are missing.

The report builds with LuaLaTeX and Biber; see `i4r_report/README.md`.

## Software

R 4.4.0 on MSI. Packages: dplyr, tidyr, truncnorm, ggplot2, colorspace,
iterators, parallel, foreach, doParallel, here. The launchers install any
that are missing.
