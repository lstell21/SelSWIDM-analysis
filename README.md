# SelSWIDM analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24685090.svg)](https://doi.org/10.5281/zenodo.24685090)

`targets` pipeline consuming simulation output from
[nidm-simulation-sel](https://github.com/lstell21/nidm-simulation-sel)
(release selcor-v1.0, <https://doi.org/10.5281/zenodo.24563238>). It
produces every number, table and figure file the manuscript uses.

## Data

The simulation output is in the data deposit, <https://doi.org/10.5281/zenodo.24561685>: one archive per
batch. Unpack the archives into `data/` (gitignored), running from the repository root with
the archives in `<deposit>/`:

```sh
for b in main w0 tie1 tie2; do              # each archive unpacks into the current folder
  mkdir -p data/rerun/$b && tar -xzf <deposit>/$b.tgz -C data/rerun/$b
done
for a in EX-A EX-B EX-P; do                 # likewise
  mkdir -p data/exploratory/$a && tar -xzf <deposit>/$a.tgz -C data/exploratory/$a
done
tar -xzf <deposit>/recording-check.tgz -C data    # unpacks into data/recording-check/
```

On Windows, run these commands in Git Bash and write `<deposit>` in the form `/c/Users/...`: with
`C:/Users/...`, GNU tar reads `C:` as a remote host and stops (`--force-local` also avoids this). The commands
do not run in PowerShell as written.

| folder | batch | read by |
|---|---|---|
| `data/rerun/main/` | main design | design `main` (`R/00_data-wrangling.R`) |
| `data/rerun/w0/` | omega = 0 | design `w0` |
| `data/rerun/tie1/` | tie-level record, main design | design `m1` (`R/05_mechanism.R`) |
| `data/rerun/tie2/` | tie-level record, omega = 0 | design `m2` |
| `data/exploratory/EX-A/`, `EX-B/`, `EX-P/` | exploratory batch | `R/09_exploratory.R` |
| `data/recording-check/` | tie-level record on vs off | `R/17_recording_check.R` |

Each batch folder holds `split/<shard>/` (a shard's `config.properties` and
`data/nunnerbuskens/*.csv`) and `batch-info.txt`.

The paired batch (`data/rerun/paired/`, design `p3` in `R/04_phase3.R`: a
frozen and an adapting arm from the same network) is not in the deposit: the
paper and the supplement do not use it. Only scope `all` reads it (see Run).

## Setup (once per machine)

**R.** R 4.6.1, the version in `renv.lock`. If several R versions are installed, or `Rscript` is not on
PATH (Windows), call the `Rscript` of R 4.6.1 by its full path, for example
`C:\Program Files\R\R-4.6.1\bin\Rscript.exe`, or put its folder first on PATH.

**R packages.** `Rscript automate_renv_restore.R` — restores package by package
so one compilation failure does not block the rest, and records anything it had
to upgrade. The first restore downloads renv and the packages, so it needs internet.

**Pandoc.** `tar_render()` uses rmarkdown, which does not find Quarto's bundled
pandoc on its own; without it the `report_analysis` target fails with
"pandoc version 1.12.3 or higher is required and was not found". Point
`RSTUDIO_PANDOC` at Quarto's copy in `.Renviron` (gitignored, since the path is
machine-specific):

```
RSTUDIO_PANDOC=<quarto>/tools/bin/tools
```

On a chocolatey install that is
`C:/ProgramData/chocolatey/lib/quarto/tools/bin/tools`.

**Quarto extension.** The report references `leovan/quarto-pseudocode`. It is not
currently installed and the render succeeds without it, so install it only if a
pseudocode block is added:

```sh
quarto add leovan/quarto-pseudocode
```

**Python, for the two model figures** (`export_fig_model_schematic`, `export_fig_model_cld`): a virtual environment `python/.venv` (not in git) from Python 3.14 with the pinned versions of `python/requirements.txt`: `py -3.14 -m venv python/.venv`, then `python/.venv/Scripts/python -m pip install -r python/requirements.txt` (Linux/macOS: `python3.14` and `python/.venv/bin/python`). Without it these two targets stop and print the same two commands.

## Run

```sh
Rscript run_targets.R                       # scope "paper", the default
SELCOR_SCOPE=all Rscript run_targets.R      # adds the checks on data outside the deposit
```

In PowerShell, set the scope with `$env:SELCOR_SCOPE = "all"` before calling `Rscript run_targets.R`.

**Scope.** `SELCOR_SCOPE=paper` (the default) builds every target whose data
are in the deposit (220 targets), among them every file the manuscript uses.
`SELCOR_SCOPE=all` adds 61 targets that read folders outside the deposit: the
bug check (`data/bugcheck/`, `data/bugcheck2/`), the cluster check
(`data/exploratory/exa80/`), the robustness batch (`data/robustness/`), R5
of the exploratory diagnostics for the earlier main design (`data/split/`,
merged into `data/simulation-summary-complete.csv`) and the paired batch
(`data/rerun/paired/`, not deposited). The manuscript uses none of their
values; the reports of the first four are committed in `reports/`
(`bugcheck*`, `cluster_check_exa80.*`, `robustness*`, `exploratory_r5_old.csv`).

The paired batch also enters targets it shares with the other batches: the
exclusion by alpha and the shading, the data checks, the burn-in change, the
precision, the run counts and the `\stat` and `\ppe` keys. In scope `paper`
these leave it out; in `all` they include it (its keys in the macro files, its
rows in the CSVs). The files committed in `reports/` are those of scope
`paper`. Switching the scope therefore rebuilds these shared targets, and with
the shading the figures that draw it and the report (about 20 min); the
targets of scope `all` alone stay up to date.

**Run time and memory.** The first run merges each design's shards into
merge caches beside its `split/` (`simulation-summary-*.csv`,
`round-summary-*.csv`). The round summaries take longest: on the first laptop main 1 h 10 min
(filtered) and 1 h 42 min (complete), w0 1 h 4 min, paired 1 h 2 min (scope
`all` only). In all, the first run took about 8 h in scope `paper` and 10 h in
scope `all` there, the sum of the targets' build times; on a second Windows laptop (Intel Core Ultra 7, 32 GB)
it took 3 h in scope `paper`. One R process needs about 18 GB of free memory at its peak (when the three
figures over time are saved). Later runs read
the merge caches and rebuild only outdated targets: 1–2 min when nothing
changed. After a full build, `tar_outdated()` still lists 68 targets: the four manifests that always
rerun (`cue = tar_cue(mode = "always")`) and the targets downstream of them.

**Tests.** After a build, `Rscript tests/test_<name>.R` from the repository
root, one file at a time (10–16 min for all of them), with the scope of
that build; most of them read the built targets. The sections on targets of
scope `all` skip, with a message, while their data folder is not unpacked.
Three more sections (in `test_hg.R`, `test_mechanism.R` and `test_model_figures.R`) compare against
reference files of the authors that are not in the repository; they skip with a message as well.

## Outputs

| what | where |
|---|---|
| macros: `\stat`, `\ppe`/`\ppv`/`\ppci`, `\batch`, exclusion, `\expl`, `\mech`, precision | `reports/stats_macros.tex`, `ame_pp_macros.tex`, `batch_macros.tex`, `exclusion_macros.tex`, `exploratory_macros.tex`, `mechanism_macros.tex`, `precision_macros.tex` |
| table rows and notes | `reports/descriptives_table.tex`, `regression_main_table.tex`, `regression_w0_table.tex`, `regression_notes.tex`, `s_by_alpha_table.tex`, `screen_s_table.tex`, `screen_structural_table.tex`, `exclusion_by_alpha_table.tex`, `precision_table.tex` |
| figures, vector PDF with the manuscript's labels | `plots/print/*.pdf`, `plots/print/appendix/*.pdf`; `reports/print_pdfs.csv` lists the 20 the paper and the supplement include (the two model figures, drawn in Python, besides) |
| where each `\stat` key comes from | `reports/stats_macros_map.csv` (key, value, target, expression, place in the manuscript) |
| further reports (checks, diagnostics, CSVs) | `reports/` |
| rendered report | `reports/01_analysis.html` |

The manuscript keeps copies of these files: each `.tex` file above beside its
main file (`preamble.tex` inputs the macro and notes files, the appendices the
tables), each figure PDF under `figures/` (`figures/appendix/` for
`plots/print/appendix/`). Copy a file over after a run that changed it.

## Gotchas

**Cached merges.** `read_ss_data()` and `read_rs_data()` short-circuit if the
design's merge cache already exists, so they will happily reuse an earlier
merge and ignore whatever you just copied into `split/`. `targets` cannot see
this — the cache sits outside its dependency graph. Delete the affected
design's caches (`data/rerun/<batch>/*-summary-*.csv`) whenever its input data
change.

**One N per run directory.** The merge reads network size by parsing `nb.N=`
from each run's `config.properties`. A directory holding the whole grid yields
`NA`, and every model variable then has zero complete cases. `run-batch.sh`
writes one level per shard; the parser is anchored and now stops with the
offending file rather than emitting NAs silently.

**`nb.d`, not `nb.d1`/`nb.d2`.** Commit `3ad9972` in the simulation repo replaced
the two weights with a single `nb.d`. Anything still referencing the old names
predates that and will not run against current output.

## Citation

If you use this code, please cite the paper:

Stellbrink, L., Nunner, H., and Calero Valdez, A. Flocking Under Threat: How
Selective Contact Behavior Shapes Network Composition and Disease Dynamics.
Submitted to *Social Networks*.

The release selcor-v1.0 of this repository is archived on Zenodo:
<https://doi.org/10.5281/zenodo.24685090>. The DOI
<https://doi.org/10.5281/zenodo.24685089> always points to the newest archived release.

## Licence

The code is under the MIT licence ([LICENSE](LICENSE)). `apa7.csl` keeps its
own licence (CC BY-SA 3.0, see its header). The simulation output in the data
deposit is under CC BY-SA 4.0.
