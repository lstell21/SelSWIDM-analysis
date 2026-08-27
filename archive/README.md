# Archive

## `SelSWIDM.qmd`

The original single-file analysis. This is the code that produced the results
reported in the preprint — the regression table, the marginal effect plots, and
the appendix descriptives — so it is kept for provenance rather than for use.

**Superseded by** the targets pipeline: `_targets.R`, `R/00_data-wrangling.R`,
`R/01_analysis.R`, and `reports/01_analysis.qmd`.

**Do not run it.** It is preserved as it was when it generated the published
numbers, and it has since gone stale in three ways:

1. **Dropped parameters.** It regresses on `nb.d1` and builds descriptives from
   `nb.d1` and `nb.d2`. Neither column exists after `3ad9972` in
   `nidm-simulation`, which replaced both with a single `nb.d`. Against current
   simulation output it fails outright.
2. **Double conversion of `nb.selective`.** `read_ss_data()` maps the raw
   `true`/`false` to `selective`/`random` at lines 260–264, and line 857 applies
   the same mapping again to the already-converted column. The second pass
   matches nothing, so the `Contact reduction` column collapses to a single
   level. This did not affect anything published: Table B.1 of the manuscript
   lists only numeric variables, and the 47,231 / 47,650 condition split quoted
   in the appendix prose came from elsewhere. The live pipeline no longer does
   this.
3. **Relative paths.** Its front matter points at `references.bib`, `apa7.csl`,
   and `styles.css`, which live in the repository root and no longer resolve
   from here.

If you need to re-derive a published figure, take the pipeline instead and note
that under the A1 decision (27 Aug 2026) both Phase 2 batches are regenerated at
constant phi, so the current results are not expected to reproduce the preprint's
numbers exactly.
