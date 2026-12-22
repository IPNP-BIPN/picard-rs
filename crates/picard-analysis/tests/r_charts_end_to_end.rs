//! The charts R draws: what each tool hands `Rscript`, what it does without R, and, where R with
//! ggplot2 and cowplot is installed, that every chart comes out as a PDF.
//!
//! A fake `Rscript` on the PATH records its arguments and a copy of the metrics file it is fed, so
//! the arguments and the table are checked against Picard's `RExecutor` calls without R. No pixel
//! is compared: the charts are ggplot2 rewrites of Picard's scripts (docs/plots.md).
//! `PICARD_RS_REQUIRE_R` makes a missing R a failure, for the CI job that installs it.

use std::path::{Path, PathBuf};
use std::process::Command;

const LENGTH: usize = 4000;
const READ: usize = 50;

/// A reference, its index and dictionary, a coordinate-sorted SAM of perfect FR pairs in one read
/// group of a sample and a library both named `lib1`, and a refFlat with one two-exon gene.
fn fixture(dir: &Path) {
    let mut state = 7u64;
    let reference: Vec<u8> = (0..LENGTH)
        .map(|i| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            // GC content that drifts along the contig, so the GC chart has more than one window.
            let gc = (state >> 33) % 100 < 30 + (i * 40 / LENGTH) as u64;
            let pick = (state >> 40).is_multiple_of(2);
            match (gc, pick) {
                (true, true) => b'G',
                (true, false) => b'C',
                (false, true) => b'A',
                (false, false) => b'T',
            }
        })
        .collect();
    let mut fasta = String::from(">chr1\n");
    for line in reference.chunks(60) {
        fasta.push_str(std::str::from_utf8(line).unwrap());
        fasta.push('\n');
    }
    std::fs::write(dir.join("ref.fasta"), fasta).unwrap();
    std::fs::write(
        dir.join("ref.fasta.fai"),
        format!("chr1\t{LENGTH}\t6\t60\t61\n"),
    )
    .unwrap();
    let sq = format!("@SQ\tSN:chr1\tLN:{LENGTH}\n");
    std::fs::write(
        dir.join("ref.dict"),
        format!("@HD\tVN:1.6\tSO:unsorted\n{sq}"),
    )
    .unwrap();

    let mut records = Vec::new();
    for (k, start) in (0..LENGTH - 260).step_by(7).enumerate() {
        let insert = 180 + (k % 40);
        let mate = start + insert - READ;
        let quality = |shift: usize| -> String {
            (0..READ)
                .map(|i| (b'#' + ((i + shift + k) % 38) as u8) as char)
                .collect()
        };
        let bases = |at: usize| {
            std::str::from_utf8(&reference[at..at + READ])
                .unwrap()
                .to_string()
        };
        let name = format!("pair{k}");
        records.push((
            start,
            format!(
            "{name}\t99\tchr1\t{}\t60\t{READ}M\t=\t{}\t{insert}\t{}\t{}\tRG:Z:rg1\tMC:Z:{READ}M",
            start + 1, mate + 1, bases(start), quality(0)
        ),
        ));
        records.push((
            mate,
            format!(
            "{name}\t147\tchr1\t{}\t60\t{READ}M\t=\t{}\t-{insert}\t{}\t{}\tRG:Z:rg1\tMC:Z:{READ}M",
            mate + 1, start + 1, bases(mate), quality(3)
        ),
        ));
    }
    records.sort_by_key(|(at, _)| *at);
    let mut sam =
        format!("@HD\tVN:1.6\tSO:coordinate\n{sq}@RG\tID:rg1\tSM:lib1\tLB:lib1\tPL:ILLUMINA\n");
    for (_, line) in records {
        sam.push_str(&line);
        sam.push('\n');
    }
    std::fs::write(dir.join("in.sam"), sam).unwrap();
    std::fs::write(
        dir.join("genes.refflat"),
        "GENE1\tTX1\tchr1\t+\t100\t3900\t100\t3900\t2\t100,2000,\t1900,3900,\n",
    )
    .unwrap();
}

/// One tool's run: its binary, its arguments (`{d}` is the run's directory), the charts it
/// names, and what Picard hands R for each, in order: the metrics file it is fed and the rest.
struct Case {
    tool: &'static str,
    binary: &'static str,
    args: &'static [&'static str],
    /// (script, fed file, arguments after the script) per call; `{d}` as above.
    calls: &'static [(&'static str, &'static str, &'static [&'static str])],
    /// Whether R's failure fails the run.
    fails_with_r: bool,
}

const CHART: &[&str] = &["{d}/out.txt", "{d}/chart.pdf", "in.sam", "lib1"];

const CASES: &[Case] = &[
    Case {
        tool: "MeanQualityByCycle",
        binary: env!("CARGO_BIN_EXE_MeanQualityByCycle"),
        args: &["I={d}/in.sam", "O={d}/out.txt", "CHART={d}/chart.pdf"],
        calls: &[("meanQualityByCycle.R", "out.txt", CHART)],
        fails_with_r: true,
    },
    Case {
        tool: "QualityScoreDistribution",
        binary: env!("CARGO_BIN_EXE_QualityScoreDistribution"),
        args: &["I={d}/in.sam", "O={d}/out.txt", "CHART={d}/chart.pdf"],
        calls: &[("qualityScoreDistribution.R", "out.txt", CHART)],
        fails_with_r: true,
    },
    Case {
        tool: "CollectBaseDistributionByCycle",
        binary: env!("CARGO_BIN_EXE_CollectBaseDistributionByCycle"),
        args: &["I={d}/in.sam", "O={d}/out.txt", "CHART={d}/chart.pdf"],
        calls: &[("baseDistributionByCycle.R", "out.txt", CHART)],
        fails_with_r: true,
    },
    Case {
        tool: "CollectInsertSizeMetrics",
        binary: env!("CARGO_BIN_EXE_CollectInsertSizeMetrics"),
        // Picard draws the two levels named alike as one page (CollectInsertSizeMetricsTest's
        // testWithChimera, insertSizeHistogram.R:43).
        args: &[
            "I={d}/in.sam",
            "O={d}/out.txt",
            "H={d}/chart.pdf",
            "W=300",
            "LEVEL=SAMPLE",
            "LEVEL=LIBRARY",
        ],
        calls: &[(
            "insertSizeHistogram.R",
            "out.txt",
            &["{d}/out.txt", "{d}/chart.pdf", "in.sam", "300"],
        )],
        fails_with_r: true,
    },
    Case {
        tool: "CollectAlignmentSummaryMetrics",
        binary: env!("CARGO_BIN_EXE_CollectAlignmentSummaryMetrics"),
        args: &[
            "I={d}/in.sam",
            "O={d}/out.txt",
            "R={d}/ref.fasta",
            "H={d}/chart.pdf",
        ],
        calls: &[(
            "readLengthDistribution.R",
            "out.txt",
            &["{d}/out.txt", "{d}/chart.pdf", "in.sam"],
        )],
        fails_with_r: true,
    },
    Case {
        tool: "CollectGcBiasMetrics",
        binary: env!("CARGO_BIN_EXE_CollectGcBiasMetrics"),
        args: &[
            "I={d}/in.sam",
            "O={d}/out.txt",
            "S={d}/summary.txt",
            "R={d}/ref.fasta",
            "CHART={d}/chart.pdf",
        ],
        calls: &[(
            "gcBias.R",
            "out.txt",
            &["{d}/out.txt", "{d}/summary.txt", "{d}/chart.pdf", "100"],
        )],
        fails_with_r: false,
    },
    Case {
        tool: "CollectRnaSeqMetrics",
        binary: env!("CARGO_BIN_EXE_CollectRnaSeqMetrics"),
        args: &[
            "I={d}/in.sam",
            "O={d}/out.txt",
            "REF_FLAT={d}/genes.refflat",
            "STRAND_SPECIFICITY=NONE",
            "CHART={d}/chart.pdf",
        ],
        calls: &[("rnaSeqCoverage.R", "out.txt", CHART)],
        fails_with_r: true,
    },
    Case {
        tool: "CollectWgsMetricsWithNonZeroCoverage",
        binary: env!("CARGO_BIN_EXE_CollectWgsMetricsWithNonZeroCoverage"),
        args: &[
            "I={d}/in.sam",
            "O={d}/out.txt",
            "R={d}/ref.fasta",
            "CHART={d}/chart.pdf",
        ],
        calls: &[("wgsHistogram.R", "out.txt", CHART)],
        fails_with_r: true,
    },
    Case {
        tool: "CollectRrbsMetrics",
        binary: env!("CARGO_BIN_EXE_CollectRrbsMetrics"),
        args: &["I={d}/in.sam", "M={d}/m", "R={d}/ref.fasta"],
        calls: &[(
            "rrbsQc.R",
            "m.rrbs_detail_metrics",
            &[
                "{d}/m.rrbs_detail_metrics",
                "{d}/m.rrbs_summary_metrics",
                "{d}/m.rrbs_qc.pdf",
            ],
        )],
        fails_with_r: false,
    },
    Case {
        tool: "CollectMultipleMetrics",
        binary: env!("CARGO_BIN_EXE_CollectMultipleMetrics"),
        args: &["I={d}/in.sam", "O={d}/m", "R={d}/ref.fasta"],
        // The five default programs, in program order.
        calls: &[
            (
                "readLengthDistribution.R",
                "m.alignment_summary_metrics",
                &[
                    "{d}/m.alignment_summary_metrics",
                    "{d}/m.read_length_histogram.pdf",
                    "in.sam",
                ],
            ),
            (
                "baseDistributionByCycle.R",
                "m.base_distribution_by_cycle_metrics",
                &[
                    "{d}/m.base_distribution_by_cycle_metrics",
                    "{d}/m.base_distribution_by_cycle.pdf",
                    "in.sam",
                    "lib1",
                ],
            ),
            (
                "insertSizeHistogram.R",
                "m.insert_size_metrics",
                &[
                    "{d}/m.insert_size_metrics",
                    "{d}/m.insert_size_histogram.pdf",
                    "in.sam",
                ],
            ),
            (
                "meanQualityByCycle.R",
                "m.quality_by_cycle_metrics",
                &[
                    "{d}/m.quality_by_cycle_metrics",
                    "{d}/m.quality_by_cycle.pdf",
                    "in.sam",
                    "lib1",
                ],
            ),
            (
                "qualityScoreDistribution.R",
                "m.quality_distribution_metrics",
                &[
                    "{d}/m.quality_distribution_metrics",
                    "{d}/m.quality_distribution.pdf",
                    "in.sam",
                    "lib1",
                ],
            ),
        ],
        fails_with_r: true,
    },
];

/// A fresh directory with the fixture, for one case.
fn case_dir(root: &Path, case: &Case, label: &str) -> PathBuf {
    let dir = root.join(format!("{}-{label}", case.tool));
    std::fs::create_dir_all(&dir).unwrap();
    fixture(&dir);
    dir
}

fn run(case: &Case, dir: &Path, path: &str, log: &Path, status: &str) -> std::process::Output {
    let d = dir.display().to_string();
    Command::new(case.binary)
        .args(case.args.iter().map(|a| a.replace("{d}", &d)))
        .current_dir(dir)
        .env("PATH", path)
        .env("FAKE_R_LOG", log)
        .env("FAKE_R_STATUS", status)
        .output()
        .unwrap()
}

/// A shell `Rscript` that keeps, per call, its arguments, the script it ran and the table it read.
fn fake_rscript(root: &Path) -> PathBuf {
    let bin = root.join("fake-bin");
    std::fs::create_dir_all(&bin).unwrap();
    let script = bin.join("Rscript");
    std::fs::write(
        &script,
        "#!/bin/sh\n\
         n=$(ls \"$FAKE_R_LOG\" | grep -c '\\.args$')\n\
         cp \"$1\" \"$FAKE_R_LOG/$n.R\"\n\
         basename \"$1\" > \"$FAKE_R_LOG/$n.name\"\n\
         cp \"$2\" \"$FAKE_R_LOG/$n.fed\"\n\
         shift\n\
         printf '%s\\n' \"$@\" > \"$FAKE_R_LOG/$n.args\"\n\
         exit \"$FAKE_R_STATUS\"\n",
    )
    .unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
    }
    bin
}

fn said(output: &std::process::Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    )
}

/// `/Type /Page` not followed by `s`: the pages of a PDF R wrote uncompressed.
fn pages(pdf: &[u8]) -> usize {
    let needle = b"/Type /Page";
    (0..pdf.len().saturating_sub(needle.len()))
        .filter(|&i| {
            &pdf[i..i + needle.len()] == needle && pdf.get(i + needle.len()) != Some(&b's')
        })
        .count()
}

/// The bootstrap's install decision, with stand-ins for "is it installed" and "install it": present,
/// missing and installed, missing with the opt-out, and an install that fails. No network.
const INSTALL_DECISION: &str = r#"
yes = function(p) TRUE; no = function(p) FALSE; never = function(p) stop("installed")
stopifnot(identical(MissingPackages(c("a", "b"), present=yes, install=never, allowed=TRUE), character(0)))
stopifnot(identical(MissingPackages(c("a", "b"), present=no, install=yes, allowed=TRUE), character(0)))
stopifnot(identical(MissingPackages(c("a", "b"), present=function(p) p == "a", install=never, allowed=FALSE), "b"))
stopifnot(identical(MissingPackages(c("a", "b"), present=no, install=function(p) p == "a", allowed=TRUE), "b"))
Sys.setenv(PICARD_RS_NO_R_INSTALL="1"); stopifnot(!RInstallAllowed())
Sys.setenv(PICARD_RS_NO_R_INSTALL="0"); stopifnot(RInstallAllowed())
Sys.setenv(R_LIBS_USER=""); stopifnot(!InstallFromSnapshot("ggplot2"))
"#;

#[test]
fn every_chart_is_fed_its_table_and_skipped_without_r() {
    let root = std::env::temp_dir().join(format!("picard-rs-r-charts-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    let fake = fake_rscript(&root);
    let system_path = std::env::var("PATH").unwrap_or_default();
    let fake_path = format!("{}:/usr/bin:/bin", fake.display());
    let mut failures = Vec::new();

    for case in CASES {
        // R is there: the calls, their arguments and the tables they read.
        let dir = case_dir(&root, case, "fake");
        let d = dir.display().to_string();
        let log = dir.join("log");
        std::fs::create_dir_all(&log).unwrap();
        let ran = run(case, &dir, &fake_path, &log, "0");
        if !ran.status.success() {
            failures.push(format!(
                "{}: exit {:?}\n{}",
                case.tool,
                ran.status.code(),
                said(&ran)
            ));
            continue;
        }
        let made = std::fs::read_dir(&log).unwrap().filter(|e| {
            e.as_ref()
                .unwrap()
                .path()
                .extension()
                .is_some_and(|x| x == "args")
        });
        if made.count() != case.calls.len() {
            failures.push(format!(
                "{}: R called a different number of times",
                case.tool
            ));
        }
        for (n, (script, fed, args)) in case.calls.iter().enumerate() {
            let expected: Vec<String> = args.iter().map(|a| a.replace("{d}", &d)).collect();
            let got = std::fs::read_to_string(log.join(format!("{n}.args"))).unwrap_or_default();
            if got.lines().collect::<Vec<_>>() != expected {
                failures.push(format!(
                    "{} call {n}: args {got:?}, expected {expected:?}",
                    case.tool
                ));
            }
            let text = std::fs::read_to_string(log.join(format!("{n}.R"))).unwrap_or_default();
            let name = std::fs::read_to_string(log.join(format!("{n}.name"))).unwrap_or_default();
            // The bootstrap and the library come first, then the script itself.
            if !name.trim_end().ends_with(script)
                || !(text.contains("MISSING_PACKAGES_STATUS")
                    && text.contains("ReadMetricsHistogram")
                    && text.contains("RequirePackages(c(\"ggplot2\", \"cowplot\"))"))
            {
                failures.push(format!(
                    "{} call {n}: not {script} after the bootstrap",
                    case.tool
                ));
            }
            let fed_text = std::fs::read(log.join(format!("{n}.fed"))).unwrap_or_default();
            if fed_text != std::fs::read(dir.join(fed)).unwrap_or_default() || fed_text.is_empty() {
                failures.push(format!("{} call {n}: R was not fed {fed}", case.tool));
            }
        }

        // R fails: the tools that throw on it end at one, the other two do not.
        let dir = case_dir(&root, case, "failing");
        let log = dir.join("log");
        std::fs::create_dir_all(&log).unwrap();
        let ran = run(case, &dir, &fake_path, &log, "1");
        if ran.status.success() == case.fails_with_r {
            failures.push(format!(
                "{}: R failing gave exit {:?}\n{}",
                case.tool,
                ran.status.code(),
                said(&ran)
            ));
        }
        if case.fails_with_r && !said(&ran).contains("picard.PicardException") {
            failures.push(format!("{}: no PicardException\n{}", case.tool, said(&ran)));
        }

        // No R: the metrics are written, the chart is skipped with what to install.
        let dir = case_dir(&root, case, "no-r");
        let ran = run(case, &dir, "/nonexistent", &dir, "0");
        let text = said(&ran);
        if !ran.status.success()
            || !text.contains("Rscript is not on the PATH")
            || !text.contains("install.packages(c(\"ggplot2\", \"cowplot\"))")
            || !dir.join(case.calls[0].1).exists()
            || std::fs::read_dir(&dir)
                .unwrap()
                .any(|e| e.unwrap().path().extension().is_some_and(|x| x == "pdf"))
        {
            failures.push(format!(
                "{} without R: exit {:?}\n{text}",
                case.tool,
                ran.status.code()
            ));
        }
    }

    // A real R with ggplot2 and cowplot: every chart is a PDF with pages.
    let has_r = Command::new("Rscript")
        .args(["-e", "library(ggplot2); library(cowplot)"])
        .output()
        .is_ok_and(|o| o.status.success());
    if !has_r && std::env::var_os("PICARD_RS_REQUIRE_R").is_some() {
        failures
            .push("PICARD_RS_REQUIRE_R is set and R with ggplot2 and cowplot is not".to_string());
    }
    if has_r {
        let bootstrap = Path::new(env!("CARGO_MANIFEST_DIR")).join("src/r/RPlotBootstrap.R");
        let ran = Command::new("Rscript")
            .arg("-e")
            .arg(format!(
                "source('{}');{INSTALL_DECISION}",
                bootstrap.display()
            ))
            .output()
            .unwrap();
        if !ran.status.success() {
            failures.push(format!("the install decision: {}", said(&ran)));
        }
        for case in CASES {
            let dir = case_dir(&root, case, "real");
            let d = dir.display().to_string();
            let ran = run(case, &dir, &system_path, &dir, "0");
            if !ran.status.success() {
                failures.push(format!(
                    "{} with R: exit {:?}\n{}",
                    case.tool,
                    ran.status.code(),
                    said(&ran)
                ));
                continue;
            }
            // gcBias.R and rrbsQc.R may fail on this fixture (no bisulfite conversion) without
            // failing the run, as in Picard; the run's success is what is checked for them.
            if !case.fails_with_r {
                continue;
            }
            for (_, _, args) in case.calls {
                let pdf = args
                    .iter()
                    .find(|a| a.ends_with(".pdf"))
                    .unwrap()
                    .replace("{d}", &d);
                let bytes = std::fs::read(&pdf).unwrap_or_default();
                if !bytes.starts_with(b"%PDF-") || pages(&bytes) == 0 {
                    failures.push(format!(
                        "{} with R: no chart at {pdf}\n{}",
                        case.tool,
                        said(&ran)
                    ));
                }
            }
        }
    }

    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
    let _ = std::fs::remove_dir_all(&root);
}
