# The charts, and R

Picard draws its PDF charts by running an R script with `Rscript`. picard-rs does the same, with
the same arguments, so R stays the one thing that draws them. The scripts are rewrites of
Picard's on ggplot2, with cowplot for the multi-panel pages and one theme across them. They need
ggplot2 and cowplot and no other package. They live in `crates/picard-analysis/src/r/` and are
built into the binaries.

A missing ggplot2 or cowplot is installed by the script itself (`RPlotBootstrap.R`, shared with
gatk-rs), with what it needs, into the user's library (`R_LIBS_USER`, created if absent, never the
system library), from the Posit Package Manager snapshot of the date `R_PACKAGE_SNAPSHOT` names,
so every machine gets the same versions; on Linux it takes the distribution's binaries when the
manager has them. One line on stderr names the package, its version and the library.
`PICARD_RS_NO_R_INSTALL=1` turns the install off, for offline and locked-down hosts.

R is optional. The metrics are each tool's output and the chart sits beside them, so:

- without `Rscript` on the PATH, or with ggplot2 or cowplot still missing (the opt-out, no
  `R_LIBS_USER`, no network or no compiler), the tool writes its metrics, prints
  a `WARN` line that names what is missing and how to install it, and exits 0;
- where R runs and the script fails, the tool does what Picard does with the return code: it
  throws `PicardException` and exits 1, except for `CollectGcBiasMetrics` and
  `CollectRrbsMetrics`, which ignore it as Picard does.

```bash
Rscript -e 'install.packages(c("ggplot2", "cowplot"))'
```

On Debian or Ubuntu: `apt-get install r-base-core r-cran-ggplot2 r-cran-cowplot`. The Docker image
in `packaging/Dockerfile` has them.

Picard 3.5.0 refuses a chart argument at startup when R is missing (`checkRInstallation`). The
port skips the chart instead and keeps the refusal only inside the GATK Lite image
(`IN_GATKLITE_DOCKER`), as Picard does there.

## Which tools, which script

| Tool | Argument | Script | Arguments R receives |
|---|---|---|---|
| MeanQualityByCycle | `CHART_OUTPUT` | meanQualityByCycle.R | metrics, chart, input name, library |
| QualityScoreDistribution | `CHART_OUTPUT` | qualityScoreDistribution.R | metrics, chart, input name, library |
| CollectBaseDistributionByCycle | `CHART_OUTPUT` | baseDistributionByCycle.R | metrics, chart, input name, library |
| CollectInsertSizeMetrics | `HISTOGRAM_FILE` | insertSizeHistogram.R | metrics, chart, input name, width if any |
| CollectAlignmentSummaryMetrics | `HISTOGRAM_FILE` | readLengthDistribution.R | metrics, chart, input name |
| CollectGcBiasMetrics | `CHART_OUTPUT` | gcBias.R | detail, summary, chart, window size |
| CollectRnaSeqMetrics | `CHART_OUTPUT` | rnaSeqCoverage.R | metrics, chart, input name, library |
| CollectWgsMetricsWithNonZeroCoverage | `CHART_OUTPUT` | wgsHistogram.R | metrics, chart, input name, library |
| CollectRrbsMetrics | unless `DO_NOT_CREATE_PLOTS` | rrbsQc.R | detail, summary, chart |
| CollectMultipleMetrics | unless skipping plots | each program's own | as that program |

Paths are absolute and a `%` in the chart's path is doubled, as Picard passes them. The "library"
is the `LB` of the only read group, or empty. A tool with nothing to plot warns as Picard does
("No valid bases found in input file. No plot will be produced.") and does not call R.

`CollectInsertSizeMetrics` fails after writing its metrics when the histogram width trimmed every
histogram away, because Picard's script stops on a file with no histogram. The port gives that
failure without running R, so it is the same whether R is installed or not.

The script runs as one temporary file: the bootstrap (`RPlotBootstrap.R`: the package check, which
ends with status 64 and the install line when a package is missing, and the shared theme), the
shared helpers (`MetricsChartLibrary.R`), then the chart's script.

## How the charts are checked

No pixel is compared: the charts are rewrites, not copies. `tests/r_charts_end_to_end.rs` checks
the rest, for every tool above:

- with a fake `Rscript` on the PATH, the script each tool runs, its arguments, and that the file R
  reads is the metrics file the tool wrote;
- with that `Rscript` failing, the exit status Picard gives;
- with no R, exit 0, the warning, the metrics, and no PDF;
- with R, ggplot2 and cowplot installed, a PDF with pages for every chart, and the bootstrap's
  install decision with stand-ins for "installed" and "install": present, missing and installed,
  missing with the opt-out, and a failed install. No package is downloaded in CI.

The `charts-with-r` CI job installs R with the two packages and sets `PICARD_RS_REQUIRE_R`, so a
missing R fails it instead of skipping the last step. Picard's own scripts and the rewrites were
also run side by side on Picard's test data, with the same page counts.

The goldens record the reference's chart names and that they are not empty, never their bytes
(`CHART_BYTES_ARE_REPRODUCIBLE`): R does not write the same bytes twice.
