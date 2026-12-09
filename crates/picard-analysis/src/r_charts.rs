//! Picard's charts, drawn by R as Picard draws them, and R is optional.
//!
//! `RExecutor.executeFromClasspath` writes the script to a temporary file and runs
//! `Rscript <file> <arguments>`. The scripts here are picard-rs's rewrites of Picard's on ggplot2
//! and cowplot, under `src/r/`, and they load nothing else. Each runs with the same arguments as
//! Picard's. The bootstrap and the shared helpers come first in the one temporary file.
//!
//! The bootstrap installs a missing ggplot2 or cowplot into the user's library from a dated
//! snapshot, unless `PICARD_RS_NO_R_INSTALL` is set. The metrics are every chart tool's output and
//! the chart is beside them. So where `Rscript` is missing, or the bootstrap ends with
//! [`MISSING_PACKAGES`] because a package is still missing, the chart is skipped with a warning
//! that says what to install, and the run goes on. Any other status is what the tool does with
//! Picard's return code. `docs/plots.md` has the details.

/// The status `RPlotBootstrap.R` ends with when a package is missing; any other R error is 1.
pub const MISSING_PACKAGES: i32 = 64;

/// What the charts need, said wherever R cannot draw one.
pub const INSTALL_HINT: &str = "R is optional: the charts need Rscript with the ggplot2 and \
     cowplot packages, which a chart installs into R_LIBS_USER unless PICARD_RS_NO_R_INSTALL is \
     set (Rscript -e 'install.packages(c(\"ggplot2\", \"cowplot\"))').";

const BOOTSTRAP: &str = include_str!("r/RPlotBootstrap.R");
const LIBRARY: &str = include_str!("r/MetricsChartLibrary.R");

/// One of Picard's chart scripts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Script {
    MeanQualityByCycle,
    QualityScoreDistribution,
    BaseDistributionByCycle,
    GcBias,
    InsertSizeHistogram,
    ReadLengthDistribution,
    RnaSeqCoverage,
    RrbsQc,
    WgsHistogram,
}

impl Script {
    /// The resource's name, as Picard's messages give it.
    pub fn name(self) -> &'static str {
        match self {
            Script::MeanQualityByCycle => "meanQualityByCycle.R",
            Script::QualityScoreDistribution => "qualityScoreDistribution.R",
            Script::BaseDistributionByCycle => "baseDistributionByCycle.R",
            Script::GcBias => "gcBias.R",
            Script::InsertSizeHistogram => "insertSizeHistogram.R",
            Script::ReadLengthDistribution => "readLengthDistribution.R",
            Script::RnaSeqCoverage => "rnaSeqCoverage.R",
            Script::RrbsQc => "rrbsQc.R",
            Script::WgsHistogram => "wgsHistogram.R",
        }
    }

    fn text(self) -> &'static str {
        match self {
            Script::MeanQualityByCycle => include_str!("r/meanQualityByCycle.R"),
            Script::QualityScoreDistribution => include_str!("r/qualityScoreDistribution.R"),
            Script::BaseDistributionByCycle => include_str!("r/baseDistributionByCycle.R"),
            Script::GcBias => include_str!("r/gcBias.R"),
            Script::InsertSizeHistogram => include_str!("r/insertSizeHistogram.R"),
            Script::ReadLengthDistribution => include_str!("r/readLengthDistribution.R"),
            Script::RnaSeqCoverage => include_str!("r/rnaSeqCoverage.R"),
            Script::RrbsQc => include_str!("r/rrbsQc.R"),
            Script::WgsHistogram => include_str!("r/wgsHistogram.R"),
        }
    }
}

/// `file.getAbsolutePath()`, as the arguments carry every path.
pub fn absolute(path: &str) -> String {
    std::path::absolute(path).map_or_else(|_| path.to_string(), |p| p.display().to_string())
}

/// A chart's path: absolute, with each `%` doubled, since R's `pdf()` reads its name as a format.
pub fn chart_path(path: &str) -> String {
    absolute(path).replace('%', "%%")
}

/// `INPUT.getName()`: the last part of the path.
pub fn input_name(input: &str) -> String {
    std::path::Path::new(input).file_name().map_or_else(
        || input.to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// The plot's subtitle: the library of the only read group, or nothing.
pub fn plot_subtitle(header: &htsjdk_bam::header::SamHeader) -> String {
    match &header.read_groups[..] {
        [group] => group.attributes.get("LB").unwrap_or_default().to_string(),
        _ => String::new(),
    }
}

/// The arguments of a single-pass tool's chart: the metrics file, the chart, the input's name and
/// the plot subtitle.
pub fn chart_args(output: &str, chart: &str, input: &str, subtitle: &str) -> Vec<String> {
    vec![
        absolute(output),
        chart_path(chart),
        input_name(input),
        subtitle.to_string(),
    ]
}

/// [`draw`] with [`chart_args`].
pub fn chart(tool: &str, script: Script, output: &str, chart: &str, input: &str, subtitle: &str) {
    draw(tool, script, &chart_args(output, chart, input, subtitle));
}

/// Picard's warning where a tool has nothing to plot.
pub fn nothing_to_plot(tool: &str) {
    eprintln!("WARN\t{tool}\tNo valid bases found in input file. No plot will be produced.");
}

/// `RExecutor.executeFromClasspath`: `Some` of R's return code, or `None` where R cannot draw, after
/// the warning. R's lines are logged as `ProcessExecutor` logs them: stdout at INFO, stderr at ERROR.
pub fn execute(tool: &str, script: Script, args: &[String]) -> Option<i32> {
    let skip = |reason: &str| {
        eprintln!(
            "WARN\t{tool}\t{reason}\nThe chart is skipped; the metrics are written. {INSTALL_HINT}"
        );
        None
    };
    let directory = std::env::temp_dir().join(format!("picard-rs-r.{}", std::process::id()));
    let file = directory.join(format!("script.{}", script.name()));
    let written = std::fs::create_dir_all(&directory)
        .and_then(|()| std::fs::write(&file, format!("{BOOTSTRAP}\n{LIBRARY}\n{}", script.text())));
    if let Err(error) = written {
        return skip(&format!("Could not write the R script: {error}"));
    }
    let ran = std::process::Command::new("Rscript")
        .arg(&file)
        .args(args)
        .stdin(std::process::Stdio::null())
        .output();
    let _ = std::fs::remove_dir_all(&directory);
    let ran = match ran {
        Ok(ran) => ran,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            return skip("Rscript is not on the PATH.")
        }
        Err(error) => return skip(&format!("Could not run Rscript: {error}")),
    };
    if ran.status.code() == Some(MISSING_PACKAGES) {
        return skip(String::from_utf8_lossy(&ran.stderr).trim());
    }
    for (level, bytes) in [("INFO", &ran.stdout), ("ERROR", &ran.stderr)] {
        for line in String::from_utf8_lossy(bytes).lines() {
            eprintln!("{level}\tProcessExecutor\t{line}");
        }
    }
    // A signal has no code, and Java reads 128 plus the signal.
    Some(ran.status.code().unwrap_or_else(|| {
        128 + std::os::unix::process::ExitStatusExt::signal(&ran.status).unwrap_or(0)
    }))
}

/// The chart, and what the tool throws when R fails; never for gcBias.R and rrbsQc.R, whose
/// callers ignore the return code.
pub fn run(tool: &str, script: Script, args: &[String]) -> Result<(), String> {
    let code = match execute(tool, script, args) {
        Some(code) if code != 0 => code,
        _ => return Ok(()),
    };
    let message = match script {
        Script::GcBias | Script::RrbsQc => return Ok(()),
        Script::RnaSeqCoverage => "Problem invoking R to generate plot.".to_string(),
        // The tool names the script it ran by an older name.
        Script::BaseDistributionByCycle => {
            format!("R script nucleotideDistributionByCycle.R failed with return code {code}")
        }
        // These two name the classpath resource.
        Script::InsertSizeHistogram | Script::ReadLengthDistribution => format!(
            "R script picard/analysis/{} failed with return code {code}",
            script.name()
        ),
        _ => format!("R script {} failed with return code {code}", script.name()),
    };
    Err(format!("picard.PicardException: {message}"))
}

/// [`run`], ending the run with the exception where R fails.
pub fn draw(tool: &str, script: Script, args: &[String]) {
    if let Err(thrown) = run(tool, script, args) {
        crate::metrics_cli::thrown(&thrown);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paths_as_picard_passes_them() {
        assert_eq!(input_name("dir/sub/in.bam"), "in.bam");
        assert!(chart_path("a%b.pdf").ends_with("/a%%b.pdf"));
        assert!(absolute("x.txt").starts_with('/'));
    }

    #[test]
    fn every_script_loads_only_ggplot2_and_cowplot() {
        for script in [
            Script::MeanQualityByCycle,
            Script::QualityScoreDistribution,
            Script::BaseDistributionByCycle,
            Script::GcBias,
            Script::InsertSizeHistogram,
            Script::ReadLengthDistribution,
            Script::RnaSeqCoverage,
            Script::RrbsQc,
            Script::WgsHistogram,
        ] {
            let text = script.text();
            assert!(
                text.contains("RequirePackages(c(\"ggplot2\", \"cowplot\"))"),
                "{}",
                script.name()
            );
            for line in text
                .lines()
                .filter(|line| line.trim_start().starts_with("library("))
            {
                assert_eq!(line.trim(), "library(ggplot2)", "{}", script.name());
            }
        }
    }
}
