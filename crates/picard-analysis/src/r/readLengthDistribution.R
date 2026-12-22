#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's readLengthDistribution.R on ggplot2: the count of reads at each length, a line per
#histogram of the file (paired and unpaired, total and aligned).
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_file = args[3]
subtitle = ifelse(length(args) < 4, "", args[4])

histogram = ReadMetricsHistogram(metrics_file)

#Every length from nought to the longest is drawn, at nought where the file has no count, as the
#reference's merge with 0..max and its completion of the missing values do.
lengths = seq(0, max(histogram$READ_LENGTH))
frame = do.call(rbind, lapply(names(histogram)[-1], function(column) {
    count = histogram[[column]][match(lengths, histogram$READ_LENGTH)]
    return(data.frame(READ_LENGTH=lengths, VALUE=ifelse(is.na(count), 0, count), SERIES=gsub("_LENGTH_COUNT", "", column)))
}))
#rainbow() in the file's column order, as the reference colours them, rather than ggplot2's sorted one.
series = unique(frame$SERIES)
colors = setNames(rainbow(length(series)), series)

figure = ggplot(frame, aes(x=READ_LENGTH, y=VALUE, colour=SERIES)) + geom_line(linewidth=3 / .pt) +
    scale_colour_manual(values=colors, limits=series) +
    labs(title=ChartTitle("Read Length Distribution", bam_file, subtitle), x="Read-Length", y="Count") +
    GatkPlotTheme() + LegendAt(c(0, 1))
WritePdf(output_file, list(figure))
