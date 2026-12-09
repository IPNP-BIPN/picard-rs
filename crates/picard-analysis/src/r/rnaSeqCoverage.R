#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's rnaSeqCoverage.R on ggplot2: a page per level of the histogram, with the normalized
#coverage at each normalized position along the transcript as points joined by a line.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_name = args[3]
subtitle = ifelse(length(args) < 4, "", args[4])

histogram = ReadMetricsHistogram(metrics_file, check.names=FALSE)

#Each level has a "<level>.normalized_coverage" column beside the one normalized_position.
headers = sub(".normalized_coverage", "", names(histogram), fixed=TRUE)

#Two levels named alike cannot be told apart, so the reference skips the PDF rather than fail the
#run, with its message as it is, "insert size" and all.
if (any(duplicated(headers))) {
    print(paste("Not creating insert size PDF as there are duplicated header names:", headers[which(duplicated(headers))]))
} else {
    pages = lapply(unique(headers[-1]), function(level) {
        frame = data.frame(POSITION=histogram[["normalized_position"]],
                           COVERAGE=histogram[[paste(level, "normalized_coverage", sep=".")]])
        return(ggplot(frame, aes(x=POSITION, y=COVERAGE)) +
            geom_line(colour="royalblue", na.rm=TRUE) + geom_point(colour="royalblue", shape=1, na.rm=TRUE) +
            geom_hline(yintercept=1, colour="lightgrey") +
            coord_cartesian(xlim=c(0, 100), ylim=range(0, max(frame[["COVERAGE"]]))) +
            labs(title=paste("RNA-Seq Coverage vs. Transcript Position\n", level, " ",
                             ifelse(subtitle == "", "", paste("(", subtitle, ")", sep="")), "\nin file ", bam_name, sep=""),
                 x="Normalized Distance Along Transcript", y="Normalized Coverage") +
            GatkPlotTheme())
    })
    WritePdf(output_file, pages)
}
