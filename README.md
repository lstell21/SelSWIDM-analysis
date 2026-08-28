# SelSWIDM analysis

`targets` pipeline consuming simulation output from
[nidm-simulation-sel](https://github.com/lstell21/nidm-simulation-sel).

## Run

```sh
rm -f data/*.csv && rm -rf _targets     # see "cached merges" below
cp -r <batch-out>/split/* data/split/
Rscript run_targets.R
```

Produces 50 targets: figures into `plots/print/` (and `plots/print/appendix/`),
statistics as targets objects, and the rendered report at
`reports/01_analysis.html`.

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

## Gotchas

**Cached merges.** `read_ss_data()` short-circuits if
`data/simulation-summary-*.csv` already exists, so it will happily reuse a
previous batch's merge and ignore whatever you just copied into `data/split/`.
`targets` cannot see this — the cache sits outside its dependency graph. Delete
`data/*.csv` whenever the input data changes.

**One N per run directory.** The merge reads network size by parsing `nb.N=`
from each run's `config.properties`. A directory holding the whole grid yields
`NA`, and every model variable then has zero complete cases. `run-batch.sh`
writes one level per shard; the parser is anchored and now stops with the
offending file rather than emitting NAs silently.

**`nb.d`, not `nb.d1`/`nb.d2`.** Commit `3ad9972` in the simulation repo replaced
the two weights with a single `nb.d`. Anything still referencing the old names
predates that and will not run against current output.
