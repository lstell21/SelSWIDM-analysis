# SelSWIDM analysis

`targets` pipeline consuming simulation output from
[nidm-simulation-sel](https://github.com/lstell21/nidm-simulation-sel). It
produces every number, table and figure file the manuscript uses.

## Data

The simulation output is in the data deposit, [data DOI]: one archive per
batch. Unpack the archives into `data/` (gitignored), running from the repository root with
the archives in `<deposit>/`:

```sh
for b in main w0 paired tie1 tie2; do       # each archive unpacks into the current folder
  mkdir -p data/rerun/$b && tar -xzf <deposit>/$b.tgz -C data/rerun/$b
done
for a in EX-A EX-B EX-P; do                 # likewise
  mkdir -p data/exploratory/$a && tar -xzf <deposit>/$a.tgz -C data/exploratory/$a
done
tar -xzf <deposit>/recording-check.tgz -C data    # unpacks into data/recording-check/
```

| folder | batch | read by |
|---|---|---|
| `data/rerun/main/` | main design | design `main` (`R/00_data-wrangling.R`) |
| `data/rerun/w0/` | omega = 0 | design `w0` |
| `data/rerun/paired/` | paired: a frozen and an adapting arm from the same network | design `p3` (`R/04_phase3.R`) |
| `data/rerun/tie1/` | tie-level record, main design | design `m1` (`R/05_mechanism.R`) |
| `data/rerun/tie2/` | tie-level record, omega = 0 | design `m2` |
| `data/exploratory/EX-A/`, `EX-B/`, `EX-P/` | exploratory batch | `R/09_exploratory.R` |
| `data/recording-check/` | tie-level record on vs off | `R/17_recording_check.R` |

Each batch folder holds `split/<shard>/` (a shard's `config.properties` and
`data/nunnerbuskens/*.csv`) and `batch-info.txt`.

## Setup (once per machine)

**R packages.** `Rscript automate_renv_restore.R` — restores package by package
so one compilation failure does not block the rest, and records anything it had
to upgrade.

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
are in the deposit (214 targets), among them every file the manuscript uses.
`SELCOR_SCOPE=all` adds 42 targets that read folders outside the deposit: the
bug check (`data/bugcheck/`, `data/bugcheck2/`), the cluster check
(`data/exploratory/exa80/`), the robustness batch (`data/robustness/`) and R5
of the exploratory diagnostics for the earlier main design (`data/split/`,
merged into `data/simulation-summary-complete.csv`). The manuscript uses
none of their values; their reports are committed in `reports/` (`bugcheck*`,
`cluster_check_exa80.*`, `robustness*`, `exploratory_r5_old.csv`). Switching
the scope does not make any target of the other scope outdated.

**Run time** (on the laptop). The first run merges each design's shards into
merge caches beside its `split/` (`simulation-summary-*.csv`,
`round-summary-*.csv`). The round summaries take longest: main 1 h 10 min
(filtered) and 1 h 42 min (complete), w0 1 h 4 min, paired 1 h 2 min. In all,
the first run takes about 10 h, the sum of the targets' build times. Later runs read
the merge caches and rebuild only outdated targets: 1–2 min when nothing
changed.

**Tests.** After a build, `Rscript tests/test_<name>.R` from the repository
root, one file at a time (about 16 min for all of them); most of them read the
built targets. The sections on targets of scope `all` skip, with a message,
while their data folder is not unpacked.

## Outputs

| what | where |
|---|---|
| macros: `\stat`, `\ppe`/`\ppv`/`\ppci`, `\batch`, exclusion, `\expl`, `\mech`, precision | `reports/stats_macros.tex`, `ame_pp_macros.tex`, `batch_macros.tex`, `exclusion_macros.tex`, `exploratory_macros.tex`, `mechanism_macros.tex`, `precision_macros.tex` |
| table rows and notes | `reports/descriptives_table.tex`, `regression_main_table.tex`, `regression_w0_table.tex`, `regression_notes.tex`, `s_by_alpha_table.tex`, `screen_s_table.tex`, `screen_structural_table.tex`, `exclusion_by_alpha_table.tex`, `precision_table.tex` |
| figures, vector PDF with the manuscript's labels | `plots/print/*.pdf`, `plots/print/appendix/*.pdf`; `reports/print_pdfs.csv` lists the 18 the paper and the supplement include |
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
