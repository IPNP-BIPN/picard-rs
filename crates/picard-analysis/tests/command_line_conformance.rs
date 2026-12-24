//! Conformance for what every binary does before its tool runs, against Picard 3.5.0: refuse an
//! argument the tool does not declare, and answer `-h`, `--help` and `--version`.
//!
//! Goldens from `tools/commandline-conformance/`: `CommandLineDump.java` records what each probe
//! command line printed on each stream and exited with, and `CommandLineDeclarationsDump.java` what
//! each of the two parsers declares. How the two read a line is `command_line_words_conformance`.
//!
//! The binaries print the probe golden's texts with the user's words put in, so the first test is
//! the one that matters: for every tool and every probe, the port's answer to the probe's own
//! command line is the reference's, byte for byte. The other two hold the ends that test cannot
//! see: that every binary asks for its own tool, and that no row of a covering array is refused.

use std::io::Read;
use std::path::Path;

use picard_analysis::argument_check::{probe_args, read, rows, unescape, Answer, Given, Parsed};
use picard_analysis::barclay::validate;

fn gunzip(name: &str) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    let file = std::fs::File::open(&path).expect("golden");
    let mut text = String::new();
    flate2::read::GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("golden is gzip");
    text
}

/// The text with the time of its log lines set to the golden's.
fn without_clock(log: &str) -> String {
    let time = regex::Regex::new(r"(?m)^(INFO|WARNING|ERROR)\t[-0-9]{10} [:0-9]{8}\t").unwrap();
    let log = time.replace_all(log, "$1\t1970-01-01 00:00:00\t");
    log.into_owned()
}

/// `CommandLineProgram.instanceMain` logs it before it parses the line, whether or not the tool then
/// runs (CommandLineProgram.java:189-207).
#[test]
fn a_line_in_the_old_syntax_is_noted_before_the_tool_runs() {
    let logged = |words: &[&str]| {
        let (words, mut log): (Vec<_>, _) =
            (words.iter().map(|w| w.to_string()).collect(), String::new());
        read("BamIndexStats", &words, &mut log).expect("the tool runs");
        without_clock(&log)
    };
    assert_eq!(
        logged(&["INPUT=a.bam", "QUIET=true"]),
        "INFO\t1970-01-01 00:00:00\tBamIndexStats\t\n\n\
         ********** NOTE: Picard's command line syntax is changing.\n\
         **********\n\
         ********** For more information, please see:\n\
         ********** \n\
         https://github.com/broadinstitute/picard/wiki/Command-Line-Syntax-Transition-For-Users-(Pre-Transition)\n\
         **********\n\
         ********** The command line looks like this in the new syntax:\n\
         **********\n\
         **********    BamIndexStats -INPUT a.bam -QUIET true\n\
         **********\n\n\n"
    );
    assert_eq!(logged(&["--INPUT", "a.bam"]), "");
}

#[test]
fn every_probe_is_answered_as_the_reference_answered_it() {
    let golden = gunzip("command_line.txt.gz");
    let mut compared = 0;
    for line in golden.lines().filter(|l| l.starts_with("run\t")) {
        let fields: Vec<&str> = line.split('\t').collect();
        let (tool, probe) = (fields[1], fields[2]);
        let expected = Answer {
            exit: fields[3].parse().unwrap(),
            stdout: unescape(fields[4]),
            stderr: unescape(fields[5]),
        };
        let words: Vec<String> = probe_args(probe).iter().map(|w| w.to_string()).collect();
        assert!(
            !words.is_empty(),
            "a probe this test does not know: {probe}"
        );
        let mut port = read(tool, &words, &mut String::new())
            .expect_err(&format!("{tool} {probe} is not refused"));
        port.stderr = without_clock(&port.stderr);
        assert_eq!(port.exit, expected.exit, "{tool} {probe}: exit");
        assert_eq!(port.stdout, expected.stdout, "{tool} {probe}: stdout");
        if port.stderr != expected.stderr {
            let at = port
                .stderr
                .chars()
                .zip(expected.stderr.chars())
                .take_while(|(a, b)| a == b)
                .count();
            let near = |t: &str| {
                t.chars()
                    .skip(at.saturating_sub(40))
                    .take(120)
                    .collect::<String>()
            };
            panic!(
                "{tool} {probe}: stderr differs at character {at}\n port:      {:?}\n reference: {:?}",
                near(&port.stderr),
                near(&expected.stderr)
            );
        }
        compared += 1;
    }
    // 121 tools, ten probes each, less the two bare-word probes of CompareSAMs, which takes
    // positional words and has one of its own, and the hidden help of the six tools that hide some.
    assert_eq!(compared, 121 * 10 - 2 + 1 + 6);
}

/// The binary each tool runs as, from the covering arrays' manifest.
fn ports() -> Vec<(String, String)> {
    let manifest = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tools/conformance/manifest.json"),
    )
    .unwrap();
    let pair = regex::Regex::new(r#""tool": "([^"]+)",\s*"port": "([^"]+)""#).unwrap();
    pair.captures_iter(&manifest)
        .map(|c| (c[1].to_string(), c[2].to_string()))
        .collect()
}

#[test]
fn every_binary_checks_its_command_line_as_its_own_tool() {
    let ports = ports();
    assert_eq!(ports.len(), 121);
    for (tool, port) in &ports {
        let source = std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("src/bin/{port}.rs")),
        )
        .unwrap();
        // `SetNmAndUqTags` is the deprecated name of `SetNmMdAndUqTags`, run by the same binary.
        let own = if tool == "SetNmAndUqTags" {
            "SetNmMdAndUqTags"
        } else {
            tool
        };
        let call = format!("picard_analysis::argument_check::check(\"{own}\");");
        let body = source.split_once("fn main()").expect("a main").1;
        let first = body.lines().nth(1).unwrap_or_default().trim();
        assert_eq!(
            first, call,
            "{port} must check its command line before anything else"
        );
        assert!(
            !rows("named", own).is_empty(),
            "{own} is in the declarations golden"
        );
    }
}

#[test]
fn no_covering_array_row_is_refused() {
    let label = regex::Regex::new(r#""(--[^"]+)": "#).unwrap();
    let held =
        regex::Regex::new(r#"\{[^{}]*?"argument": "(--[^"]+)"[^{}]*?"source": "fixture"[^{}]*?\}"#)
            .unwrap();
    for (tool, _) in ports() {
        let own = if tool == "SetNmAndUqTags" {
            "SetNmMdAndUqTags".to_string()
        } else {
            tool.clone()
        };
        let array = std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join(format!("../../tools/coverage/arrays/{tool}.t2.json")),
        )
        .unwrap();
        let mut names: Vec<String> = Vec::new();
        for labels in array.split("\"labels\": {").skip(1) {
            let block = labels.split('}').next().unwrap();
            names.extend(label.captures_iter(block).map(|c| c[1].to_string()));
        }
        names.extend(held.captures_iter(&array).map(|c| c[1].to_string()));
        names.sort();
        names.dedup();
        // Typed in the new syntax, as the arrays are; `x` stands for any value, which the option's
        // type may refuse. The positional pseudo-argument stands for bare words.
        let names: Vec<&String> = names.iter().filter(|n| !n.starts_with("--[NA")).collect();
        for name in &names {
            let words = [name.to_string(), "x".to_string()];
            let refused = read(&own, &words, &mut String::new()).err();
            assert!(
                refused.is_none_or(|a| !a.stderr.contains("is not a recognized option")),
                "{tool}: {name}"
            );
        }
        // Every argument the array names, given at once, leaves nothing Barclay requires unset.
        // Mutex partners given together are refused, which is not what this asks.
        let named = rows("named", &own);
        let given = |name: &&&String| {
            let option = named.iter().find(|f| f[5] == name.trim_start_matches('-'));
            let legacy = option.expect("a declared name")[6];
            let value = vec!["x".to_string()];
            (legacy, value)
        };
        let parsed = Parsed {
            given: names
                .iter()
                .map(|name| given(&name))
                .map(|(name, values)| Given {
                    name,
                    values,
                    typed: None,
                })
                .collect(),
            positional: vec!["a.bam".to_string(), "b.bam".to_string()],
            ..Parsed::default()
        };
        let refused = validate(&own, &parsed)
            .err()
            .map(|stop| format!("{stop:?}"));
        assert!(
            refused
                .as_ref()
                .is_none_or(|r| r.contains("in conjunction with")),
            "{tool}: {refused:?}"
        );
    }
}
