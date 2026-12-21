#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's baseDistributionByCycle.R on ggplot2: the percentage of A, C, G, T and N at each cycle,
#a line each.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_file = args[3]
subtitle = ifelse(length(args) < 4, "", args[4])

#The metrics table: past the first blank line and the "## METRICS CLASS" line, as the reference's
#scan for blank lines skips them.
ReadMetricsTable = function(metrics_file, nrows=-1) {
    blank = which(readLines(metrics_file) == "")
    return(read.table(metrics_file, header=TRUE, sep="\t", skip=blank[1] + 1, nrows=nrows))
}

metrics = ReadMetricsTable(metrics_file)
colors = c("PCT_A"="red", "PCT_C"="orange", "PCT_G"="blue", "PCT_T"="purple", "PCT_N"="black")
#The reference draws columns 3 to 7 against the row number, not CYCLE, so a second read's cycles
#follow the first's.
bases = do.call(rbind, lapply(1:5, function(i) {
    data.frame(ROW=seq_len(nrow(metrics)), VALUE=metrics[, 2 + i], SERIES=names(colors)[i])
}))
figure = ggplot(bases, aes(x=ROW, y=VALUE, colour=SERIES)) + geom_line(na.rm=TRUE) +
    scale_colour_manual(values=colors, limits=names(colors)) +
    #The 20 cycles past the last are the reference's room for its legend.
    coord_cartesian(xlim=c(1, 20 + nrow(metrics)), ylim=c(0, max(metrics[, 3:7]))) +
    labs(title=ChartTitle("Base Distribution by Cycle", bam_file, subtitle), x="Cycle", y="Base Percentage") +
    GatkPlotTheme() + LegendAt(c(1, 0))
WritePdf(output_file, list(figure))
