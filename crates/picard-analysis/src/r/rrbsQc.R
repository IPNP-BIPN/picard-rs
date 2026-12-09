#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#Picard's rrbsQc.R on ggplot2: a page per row of the summary, four panels each: the conversion
#rates, the CpGs by conversion rate, the CpGs by coverage and the reads discarded.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
opt = list(details.fn=args[1], summary.fn=args[2], output.fn=args[3])

#Both files have a metrics table and no histogram, so the "#" lines are all there is to skip.
read_metrics_file = function(metrics.fn) {
    contents = read.delim(metrics.fn, comment.char="#", stringsAsFactors=FALSE)
    return(contents)
}

equals_or_is_na = function(x1, x2) {
    if (is.na(x1)) {
        return(is.na(x2))
    } else {
        return(x1 == x2)
    }
}

details = read_metrics_file(opt$details.fn)
summary = read_metrics_file(opt$summary.fn)

NoAxes = function() {
    return(theme(axis.line=element_blank(), axis.text=element_blank(), axis.ticks=element_blank(), axis.title=element_blank()))
}

#Each page is drawn as it is made, so a level that stops the script leaves the pages before it,
#as the reference's do.
pdf(opt$output.fn)
for (i in seq_len(nrow(summary))) {
    cur_summary = summary[i, ]
    cur_sample = cur_summary[1, "SAMPLE"]
    cur_library = cur_summary[1, "LIBRARY"]
    cur_read_group = cur_summary[1, "READ_GROUP"]
    cur_details = details[which((equals_or_is_na(cur_library, details[, "LIBRARY"]) &
        (equals_or_is_na(cur_sample, details[, "SAMPLE"])) &
        (equals_or_is_na(cur_read_group, details[, "READ_GROUP"])))), ]

    cpg.converted = sum(cur_details$CONVERTED_SITES)
    cpg.seen = sum(cur_details$TOTAL_SITES)
    cpg.conversion = cpg.converted / cpg.seen
    total.conversion = (cpg.converted + cur_summary$NON_CPG_CONVERTED_BASES) / (cpg.seen + cur_summary$NON_CPG_BASES)
    rates = c("non-CpG"=cur_summary$PCT_NON_CPG_BASES_CONVERTED, "Combined"=total.conversion, "CpG"=cpg.conversion)
    #The bars run from nought, so they are clipped to the reference's 0.95 to 1 rather than dropped.
    conversion = ggplot(data.frame(NAME=factor(names(rates), levels=names(rates)), VALUE=rates), aes(x=NAME, y=VALUE)) +
        geom_col(fill="blue", colour="black") + geom_hline(yintercept=0.995, colour="grey") +
        coord_cartesian(ylim=c(0.95, 1)) +
        labs(title="Bisulfite Conversion Rate", x="Distribution", y="% Conversion") + GatkPlotTheme()

    #hist() takes its 10 as a hint and picks pretty breaks; the same breaks give the same bins.
    breaks = hist(cur_details$PCT_CONVERTED, 10, plot=FALSE)$breaks
    rates_histogram = ggplot(data.frame(RATE=cur_details$PCT_CONVERTED), aes(x=RATE)) +
        geom_histogram(breaks=breaks, closed="right", fill="blue", colour="black") +
        labs(title="CpG Conversion Rate Distribution", x="Conversion Rate Of CpGs", y="# CpGs") + GatkPlotTheme()

    coverage_breaks = c(0, 1, 5, 10, 25, 50, 100, Inf)
    coverage_cut = cut(cur_details$TOTAL_SITES, coverage_breaks)
    cpg_coverage = split(cur_details$TOTAL_SITES, coverage_cut)
    #cut's bins are closed on the right, so ">=1" counts 2 to 5 sites and so on, and the reference's
    #[2:7] leaves out the CpGs seen once and those seen over 100 times.
    coverages = sapply(cpg_coverage, length)[2:7]
    names(coverages) = paste(">=", c(1, 5, 10, 25, 50, 100), sep="")
    #All nought would leave nothing to draw, so the reference draws one "No Coverage" slice instead.
    if (all(coverages == 0)) {
        coverages = c("No Coverage"=1)
    }
    color_ramp = colorRampPalette(c("white", "#538ED5", "blue"), bias=1, space="Lab")
    #pie() recycles the ramp less its white: the last slice repeats the first's colour, and the one
    #"No Coverage" slice gets NA, no fill.
    colors = rep_len(color_ramp(length(coverages))[2:length(coverages)], length(coverages))
    slices = data.frame(NAME=factor(names(coverages), levels=names(coverages)), COUNT=as.numeric(coverages))
    slices$MIDDLE = cumsum(slices$COUNT) - slices$COUNT / 2
    #Clockwise from twelve o'clock, as pie(clockwise=TRUE) draws, with each name outside its slice.
    pie = ggplot(slices, aes(x=0.5, y=COUNT, fill=NAME)) +
        geom_col(width=1, colour="black", position=position_stack(reverse=TRUE)) +
        geom_text(aes(x=1.2, y=MIDDLE, label=NAME), size=3) +
        scale_fill_manual(values=setNames(colors, names(coverages)), na.value=NA, guide="none") +
        coord_polar(theta="y") + xlim(0, 1.35) +
        labs(title="Distribution Of CpGs By Coverage") + GatkPlotTheme() + NoAxes()

    discards = log10(c("Mismatches"=cur_summary$READS_IGNORED_MISMATCHES, "Size"=cur_summary$READS_IGNORED_SHORT))
    #Protect against -Inf in the case where we had 0 discards.
    discards = ifelse(is.finite(discards), discards, 0)
    top = ceiling(max(discards))
    discarded = ggplot(data.frame(NAME=factor(names(discards), levels=names(discards)), VALUE=discards), aes(x=NAME, y=VALUE)) +
        geom_col(fill="blue", colour="black") +
        #barplot() widens the empty range of nothing discarded to -1 to 1.
        coord_cartesian(ylim=if (top == 0) c(-1, 1) else c(0, top)) +
        labs(title="Reads Discarded", x="Reason", y="Number Discarded (log10)") + GatkPlotTheme()

    header_txt = character()
    if (!is.na(cur_sample) && cur_sample != "") {
        header_txt = paste(header_txt, " SAMPLE=", cur_sample, sep="")
    }
    if (!is.na(cur_library) && cur_library != "") {
        header_txt = paste(header_txt, " LIBRARY=", cur_library, sep="")
    }
    if (!is.na(cur_read_group) && cur_read_group != "") {
        header_txt = paste(header_txt, " READ GROUP=", cur_read_group, sep="")
    }
    #The band above the panels is there with or without a header, as the reference's outer margin is.
    header = cowplot::ggdraw() + cowplot::draw_label(paste(header_txt, collapse=""), size=12)
    panels = cowplot::plot_grid(conversion, rates_histogram, pie, discarded, nrow=2, ncol=2)
    print(cowplot::plot_grid(header, panels, ncol=1, rel_heights=c(0.06, 1)))
}
invisible(dev.off())
