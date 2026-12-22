#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's wgsHistogram.R on ggplot2: the fraction of bases covered at least so deep, against that
#depth as a fraction of the mean, for the whole genome and for its non-zero regions.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_file = ifelse(length(args) < 3, NA, args[3])
subtitle = ifelse(length(args) < 4, "", args[4])

#The metrics table: past the first blank line and the "## METRICS CLASS" line, as the reference's
#scan for blank lines skips them.
ReadMetricsTable = function(metrics_file, nrows=-1) {
    blank = which(readLines(metrics_file) == "")
    return(read.table(metrics_file, header=TRUE, sep="\t", skip=blank[1] + 1, nrows=nrows))
}

metrics = ReadMetricsTable(metrics_file, nrows=2)
histogram = ReadMetricsHistogram(metrics_file)
labels = c("Whole Genome", "Non-Zero Regions")
colors = setNames(c("blue", "green"), labels)

#The rows of the metrics are the whole genome's and then the non-zero regions', as the columns are.
counts = list(histogram$count_WHOLE_GENOME, histogram$count_NON_ZERO_REGIONS)
curves = do.call(rbind, lapply(1:2, function(i) {
    keep = !is.na(counts[[i]])
    count = as.numeric(counts[[i]][keep])
    return(data.frame(FOLD=histogram$coverage[keep] / as.numeric(metrics$MEAN_COVERAGE[i]),
                      COVERED=rev(cumsum(rev(count))) / sum(count), SERIES=labels[i]))
}))
#The reference's ymin is min(0, a fraction), which is always nought.
ymin = 0
ymax = max(sapply(labels, function(label) min(100, max(curves$COVERED[curves$SERIES == label]))), na.rm=TRUE)

figure = ggplot(curves, aes(x=FOLD, y=COVERED, colour=SERIES)) + geom_line(linewidth=5 / .pt, na.rm=TRUE) +
    scale_colour_manual(values=colors, limits=labels) +
    #Only up to the mean is drawn, as the reference's xlim has it.
    coord_cartesian(xlim=c(0, 1.0), ylim=c(ymin, ymax)) +
    #The values are fractions though the label says "%": the reference's label.
    labs(title=paste("WGS Base Coverage Plot", ifelse(is.na(bam_file), "", paste("\nin file", bam_file)), " ",
                     ifelse(subtitle == "", "", paste("(", subtitle, ")", sep="")), sep=""),
         x="Fold Coverage of Mean", y="% of Bases Covered") +
    GatkPlotTheme() + LegendAt(c(1, 1))
WritePdf(output_file, list(figure))
