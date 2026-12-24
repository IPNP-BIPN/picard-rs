//! Conformance for how the words of a command line are read, against Picard 3.5.0: which are
//! options and which are values, what each value may be, what a file named on the line adds, which
//! of two faults is reported, and the line the parser rebuilds from what it read.
//!
//! Golden from `tools/commandline-conformance/CommandLineWordsDump.java`: each line a real `java -jar
//! picard.jar` process, and the files they name. A line the parser takes and the tool then refuses is
//! given to the port's own binary, whose whole answer has to be Picard's.

use std::io::Read;
use std::path::Path;
use std::process::{Command, Stdio};

use picard_analysis::argument_check::{is_legacy_style, read, unescape, Answer};
use picard_analysis::command_line::{recorded, tool_options};

/// What the tool itself makes of a line its parser takes: its `customCommandLineValidation`.
fn run_tool(tool: &str, words: &[String]) -> Answer {
    let ran = Command::new(Path::new(env!("CARGO_BIN_EXE_CompareSAMs")).with_file_name(tool))
        .args(words)
        .stdin(Stdio::null())
        .output()
        .expect("the tool runs");
    Answer {
        exit: ran.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&ran.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&ran.stderr).into_owned(),
    }
}

/// The answer with the time of its log lines set to the golden's.
fn without_clock(mut answer: Answer) -> Answer {
    let time = regex::Regex::new(r"(?m)^(INFO|WARNING|ERROR)\t[-0-9]{10} [:0-9]{8}\t").unwrap();
    let time = time.replace_all(&answer.stderr, "$1\t1970-01-01 00:00:00\t");
    answer.stderr = time.into_owned();
    answer
}

/// One test only: it runs in a directory of its own, which holds the files the lines name.
#[test]
fn every_line_is_read_or_refused_as_picard_does() {
    let golden = Path::new(env!("CARGO_MANIFEST_DIR"));
    let golden = golden.join("tests/data/command_line_words.txt.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(golden).expect("golden"))
        .read_to_string(&mut text)
        .expect("golden is gzip");
    let directory = format!("picard-rs-words-{}", std::process::id());
    let directory = std::env::temp_dir().join(directory);
    std::fs::create_dir_all(&directory).unwrap();
    std::env::set_current_dir(&directory).unwrap();

    // The time zone the reference was asked in, which a date without one is read by.
    std::env::set_var("TZ", "UTC");
    let (mut run, mut refused, mut by_the_tool, mut failures) = (0, 0, 0, Vec::new());
    for row in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = row.split('\t').collect();
        if fields[0] == "file" {
            std::fs::write(fields[1], unescape(fields[2])).unwrap();
            continue;
        }
        let tool = fields[1];
        let words: Vec<String> = fields[2].split('|').map(str::to_string).collect();
        let line = format!("{tool} {}", fields[2]);
        let read = read(tool, &words, &mut String::new());
        let (port, picard) = if fields[0] == "runs" {
            run += 1;
            let port = read.map(|parsed| match tool_options(tool) {
                Some(options) => recorded(options, &parsed, !is_legacy_style(&words)),
                // A tool that writes no command line has no table to print one from.
                None => unescape(fields[3]),
            });
            (port, Ok(unescape(fields[3])))
        } else {
            refused += 1;
            let answer = Answer {
                exit: fields[3].parse().unwrap(),
                stdout: unescape(fields[4]),
                stderr: unescape(fields[5]),
            };
            let port = read.err().unwrap_or_else(|| {
                by_the_tool += 1;
                run_tool(tool, &words)
            });
            (Err(without_clock(port)), Err(answer))
        };
        if port != picard {
            failures.push(format!("{line}\n{}", difference(&port, &picard)));
        }
    }
    std::env::set_current_dir("/").unwrap();
    std::fs::remove_dir_all(&directory).unwrap();
    assert!(
        failures.is_empty(),
        "{} of {} differ:\n{}",
        failures.len(),
        run + refused,
        failures.join("\n")
    );
    assert_eq!(
        (run, refused, by_the_tool),
        (56, 208, 65),
        "lines run, refused, and refused by the tool"
    );
}

/// Where two answers part.
fn difference(port: &Result<String, Answer>, picard: &Result<String, Answer>) -> String {
    let shown = |answer: &Result<String, Answer>| match answer {
        Ok(line) => format!("runs {line}"),
        Err(a) => format!(
            "exit {} stdout {:?} stderr {:?}",
            a.exit, a.stdout, a.stderr
        ),
    };
    let (port, picard) = (shown(port), shown(picard));
    let same = port.chars().zip(picard.chars()).take_while(|(a, b)| a == b);
    let from = same.count().saturating_sub(60);
    let near = |text: &str| text.chars().skip(from).take(240).collect::<String>();
    format!("  port:   {}\n  picard: {}", near(&port), near(&picard))
}
