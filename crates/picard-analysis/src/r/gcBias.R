#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's gcBias.R on ggplot2: a page per level of the summary, with the normalized coverage at each
#GC% as points, the windows at each GC% as spikes and the mean base quality on a second axis.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
summary_metrics_file = args[2]
output_file = args[3]
window_size = args[4]

#The detail table starts past the first blank line and the "## METRICS CLASS" line.
first_blank_line = which(readLines(metrics_file) == "")[1] + 1
#The reference's scan of the summary file tests the detail file's counter, so it skips nothing:
#read.table's "#" comments drop the header lines instead, to the same table.
summary_metrics = read.table(summary_metrics_file, header=TRUE, sep="\t")

Y_AXIS_LIM = 2
MAX_QUALITY_SCORE = 40
colors = c("Normalized Coverage"="royalblue", "Windows at GC%"="#FFAAAA", "Base Quality at GC%"="palegreen3")

#Each page is drawn as it is made, so a level that stops the script leaves the pages before it,
#as the reference's do.
pdf(output_file)
num_plots = nrow(summary_metrics)
for (k in 1:num_plots) {
    #Each level is 101 rows, one per GC%; past the first, the reader skips the header and k-1 levels.
    if (k == 1) {
        metrics = read.table(metrics_file, header=TRUE, sep="\t", skip=first_blank_line, nrows=101)
        heads = colnames(metrics)
    } else {
        metrics = read.table(metrics_file, header=FALSE, sep="\t", skip=first_blank_line + (k - 1) * 101 + 1, nrows=101)
        colnames(metrics) = heads
    }

    acc_level = summary_metrics[k, "ACCUMULATION_LEVEL"]
    #The reference's else belongs to its Library test, so a Sample level is named by its READ_GROUP.
    dataset_name = if (acc_level == "All Reads") "All Reads" else if (acc_level == "Library") summary_metrics[k, "LIBRARY"] else summary_metrics[k, "READ_GROUP"]
    duplicates_marker = ifelse(summary_metrics[k, "READS_USED"] == "ALL", "", " (duplicates excluded) ")
    #cat prints the totals to stdout and returns NULL, so the reference's title never shows them.
    subtitle = cat("Total clusters: ", summary_metrics[k, "TOTAL_CLUSTERS"], ", Aligned reads: ", summary_metrics[k, "ALIGNED_READS"])

    coverage = data.frame(GC=metrics$GC, VALUE=metrics$NORMALIZED_COVERAGE, SERIES="Normalized Coverage")
    #The windows are scaled to reach half the coverage axis, and the quality to fill it.
    windows = data.frame(GC=metrics$GC, VALUE=metrics$WINDOWS * 0.5 / max(metrics$WINDOWS), SERIES="Windows at GC%")
    quality = data.frame(GC=metrics$GC, VALUE=metrics$MEAN_BASE_QUALITY * Y_AXIS_LIM / MAX_QUALITY_SCORE, SERIES="Base Quality at GC%")
    print(ggplot() +
        geom_point(data=coverage, aes(x=GC, y=VALUE, colour=SERIES), shape=1, na.rm=TRUE) +
        geom_hline(yintercept=1, colour="lightgrey") + geom_vline(xintercept=50, colour="lightgrey") +
        Spikes(windows, "GC", "VALUE", width=3 / .pt) +
        geom_line(data=quality, aes(x=GC, y=VALUE, colour=SERIES), na.rm=TRUE) +
        scale_colour_manual(values=colors, limits=names(colors)) +
        scale_y_continuous(sec.axis=sec_axis(~ . * MAX_QUALITY_SCORE / Y_AXIS_LIM, name="Mean base quality",
                                             breaks=MAX_QUALITY_SCORE / 4 * 0:4)) +
        coord_cartesian(xlim=c(0, 100), ylim=c(0, Y_AXIS_LIM)) +
        labs(title=paste(acc_level, "Level:", dataset_name, duplicates_marker, "GC Bias Plot", "\n", subtitle),
             x=paste(c("GC% of", window_size, "base windows"), sep=" ", collapse=" "),
             y="Fraction of normalized coverage") +
        GatkPlotTheme() + LegendAt(c(0, 1)))
}
invisible(dev.off())
