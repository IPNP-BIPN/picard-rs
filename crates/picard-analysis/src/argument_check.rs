//! What Picard does with a command line before the tool runs: read it with one of its two parsers,
//! refuse it with the tool's usage, or print the help or the version it asks for.
//!
//! Ported from Picard 3.5.0 (`CommandLineProgram.instanceMain`, `getCommandLineParserForArgs`,
//! `CommandLineSyntaxTranslater`) and Barclay 5.0.0, whose two parsers are [`crate::barclay`] and
//! [`crate::legacy`].
//!
//! Picard picks a parser per command line. A word with `=` that does not start with `-` makes it
//! legacy syntax, which `LegacyCommandLineArgumentParser` reads after htsjdk's `Log` prints a
//! banner saying the syntax is changing; any `-` word makes it Barclay syntax, with a warning when
//! both kinds are present, and so does a line of bare words or none.
//!
//! Nothing here is written from the documentation. What each parser declares is dumped from its own
//! tables (`tools/commandline-conformance/CommandLineDeclarationsDump.java`), and every text a
//! refusal or a help request prints is the reference's own output for a probe command line
//! (`CommandLineDump.java`), with only the user's words put in. Both goldens are embedded, so a
//! binary prints the bytes Picard 3.5.0 printed, and the second one is decompressed only when a
//! command line is refused.
//!
//! A line that is read reaches the tool as `NAME=value` words whatever it was typed as, each under
//! the option's full name and each value as its Java class prints it ([`crate::args`]).

use std::io::Read;
use std::sync::{Mutex, OnceLock};

use crate::args::Line;
use crate::command_line::{java_double, java_integer, normalize_file, recorded, tool_options};

static DECLARATIONS: &[u8] = include_bytes!("../tests/data/command_line_declarations.txt.gz");
static PROBES: &[u8] = include_bytes!("../tests/data/command_line.txt.gz");

const SYNTAX_TRANSITION_URL: &str =
    "https://github.com/broadinstitute/picard/wiki/Command-Line-Syntax-Transition-For-Users-(Pre-Transition)";

/// What a refused or answered command line prints, and the status the process exits with.
#[derive(Debug, PartialEq, Eq)]
pub struct Answer {
    pub exit: i32,
    pub stdout: String,
    pub stderr: String,
}

/// One option a command line set.
#[derive(Debug)]
pub struct Given {
    /// The legacy parser's full name of it, which is the one the binaries read.
    pub name: &'static str,
    /// Its values, each as its class prints it. A `null` stays where it was typed: it takes the
    /// value of a scalar away, and empties a collection.
    pub values: Vec<String>,
    /// The words as typed, when a list file stood among them: the recorded line shows those.
    pub typed: Option<Vec<String>>,
}

impl Given {
    pub(crate) fn new(name: &'static str) -> Self {
        Given {
            name,
            values: Vec::new(),
            typed: None,
        }
    }

    /// How many values a collection that starts with `start` of them holds once these are added.
    pub(crate) fn held(&self, start: usize) -> usize {
        match self.values.iter().rposition(|value| value == "null") {
            Some(at) => self.values.len() - at - 1,
            None => start + self.values.len(),
        }
    }
}

/// What a parser made of a command line it accepts.
#[derive(Debug, Default)]
pub struct Parsed {
    pub given: Vec<Given>,
    pub positional: Vec<String>,
    /// The positional words as typed, when a list file stood among them.
    pub positional_typed: Option<Vec<String>>,
    /// The legacy parser's options files, in the order it opened them.
    pub options_files: Vec<String>,
}

impl Parsed {
    pub fn get(&self, name: &str) -> Option<&Given> {
        self.given.iter().find(|given| given.name == name)
    }

    /// The options set, as `NAME=value` words.
    pub fn words(&self) -> Vec<String> {
        let words = |given: &Given| {
            let name = given.name;
            let word = |value: &String| format!("{name}={value}");
            given.values.iter().map(word).collect::<Vec<_>>()
        };
        self.given.iter().flat_map(words).collect()
    }
}

/// How a parser ends a command line the tool is not run on.
#[derive(Debug)]
pub enum Stop {
    /// An exception of Barclay's, by its class inside `org.broadinstitute.barclay.argparser`, and
    /// its message.
    Refused(&'static str, String),
    /// What the legacy parser printed as it refused the line.
    Printed(String),
    /// The usage was asked for, with or without the hidden arguments.
    Help {
        hidden: bool,
    },
    Version,
    /// An exception Picard does not catch, by its class and message.
    Thrown(String),
}

/// Reads the process's command line the way Picard would: refuses it, or prints the help it asked
/// for, and exits, or returns when the tool should run, its `TMP_DIR` made. Every binary calls this
/// first.
pub fn check(tool: &str) {
    if let Some(line) = crate::remote::handed_over() {
        crate::args::set(line);
        return;
    }
    // The words as typed: the banner prints them so, `i=x` and not `-INPUT x`.
    let words: Vec<String> = std::env::args().skip(1).collect();
    let mut log = String::new();
    let parsed = read(tool, &words, &mut log).unwrap_or_else(|answer| {
        print!("{}", answer.stdout);
        eprint!("{}", answer.stderr);
        std::process::exit(answer.exit);
    });
    eprint!("{log}");
    // `CommandLineProgram.parseArgs` makes each TMP_DIR that is not there, and goes on if it cannot.
    for dir in crate::args::collection(&parsed.words(), &["TMP_DIR="]) {
        let _ = std::fs::create_dir_all(dir);
    }
    // `CommandLineProgram.instanceMain` keeps the line it parsed as a metrics header, and
    // `StringHeader` takes no newline.
    if words.iter().any(|word| word.contains('\n')) {
        crate::metrics_cli::thrown(
            "java.lang.IllegalArgumentException: Supplied String contains illegal character '\n'.",
        );
    }
    let barclay = !is_legacy_style(&words);
    let mut words = parsed.words();
    words.extend(parsed.positional.iter().cloned());
    crate::args::set(crate::remote::staged(
        tool,
        Line {
            words,
            positional: parsed.positional.len(),
            barclay,
            recorded: tool_options(tool).map(|options| recorded(options, &parsed, barclay)),
        },
    ));
}

/// What Picard 3.5.0 makes of `words` for `tool`, or what it prints instead of running it. What
/// Barclay's parser logs on its way goes to `log`, and to a refusal's standard error.
pub fn read(tool: &str, words: &[String], log: &mut String) -> Result<Parsed, Answer> {
    let legacy = is_legacy_style(words);
    // `isLegacyPicardStyle` runs in `instanceMain` too, and warns each time.
    log.push_str(&mixed_warning(tool, words));
    let read = parse(tool, words, log).and_then(|parsed| {
        if legacy {
            crate::legacy::validate(tool, &parsed)?;
        } else {
            crate::barclay::validate(tool, &parsed)?;
        }
        Ok(parsed)
    });
    read.map_err(|stop| {
        let mut answer = stop.answer(tool, legacy);
        if legacy {
            log.push_str(&banner(tool, words));
        }
        answer.stderr.insert_str(0, log);
        answer
    })
}

/// What the parser Picard picks for `words` makes of them, without looking for what is missing.
/// `CollectMultipleMetrics` reads a program's extra arguments so: it has set the program's own.
pub fn parse(tool: &str, words: &[String], log: &mut String) -> Result<Parsed, Stop> {
    if is_legacy_style(words) {
        return crate::legacy::read(tool, words);
    }
    log.push_str(&mixed_warning(tool, words));
    crate::barclay::read(tool, words, log)
}

impl Stop {
    /// What `CommandLineProgram.parseArgs` leaves the user with.
    pub fn answer(self, tool: &str, legacy: bool) -> Answer {
        let recorded = |name: &str| probe(tool, name);
        let refused = |stderr: String| Answer {
            exit: 1,
            stdout: String::new(),
            stderr,
        };
        match self {
            Stop::Refused(_, message) => {
                let usage = if legacy {
                    crate::legacy::usage(tool)
                } else {
                    usage(tool)
                };
                refused(format!("{usage}\n{message}\n"))
            }
            Stop::Printed(text) => refused(text),
            Stop::Help { hidden } => hidden
                .then(|| recorded("help_hidden"))
                .flatten()
                .or_else(|| recorded("help_short"))
                .expect("every tool's probes are in the golden"),
            Stop::Version => recorded("version").expect("every tool's probes are in the golden"),
            Stop::Thrown(exception) => {
                refused(format!("Exception in thread \"main\" {exception}\n"))
            }
        }
    }
}

/// Whether some word is `NAME=value`.
fn has_legacy_word(words: &[String]) -> bool {
    words.iter().any(|w| !w.starts_with('-') && w.contains('='))
}

/// `CommandLineSyntaxTranslater.isLegacyPicardStyle`: a `NAME=value` word, and no `-` word. Any
/// other line, an empty one included, goes to Barclay's own parser.
pub fn is_legacy_style(words: &[String]) -> bool {
    has_legacy_word(words) && !words.iter().any(|w| w.starts_with('-'))
}

/// What `isLegacyPicardStyle` logs of a line that has both kinds of words.
fn mixed_warning(tool: &str, words: &[String]) -> String {
    if !has_legacy_word(words) || is_legacy_style(words) {
        return String::new();
    }
    let recorded = |name: &str| probe(tool, name).expect("every tool's probes are in the golden");
    let (mixed, help) = (recorded("mixed_help"), recorded("help_short"));
    let twice = mixed.stderr.strip_suffix(help.stderr.as_str());
    let twice = twice.expect("a mixed line's help is the help, after the warnings");
    twice[..twice.len() / 2].to_string()
}

/// An embedded golden, inflated once per process.
fn gunzip(bytes: &'static [u8]) -> &'static str {
    static INFLATED: OnceLock<Mutex<Vec<(usize, &'static str)>>> = OnceLock::new();
    let mut cache = INFLATED.get_or_init(Default::default).lock().unwrap();
    let key = bytes.as_ptr() as usize;
    if let Some((_, text)) = cache.iter().find(|(k, _)| *k == key) {
        return text;
    }
    let mut text = String::new();
    flate2::read::GzDecoder::new(bytes)
        .read_to_string(&mut text)
        .expect("an embedded golden is gzip");
    let text: &'static str = Box::leak(text.into_boxed_str());
    cache.push((key, text));
    text
}

/// The rows of `kind` that `CommandLineDeclarationsDump` recorded for `tool`, split into fields,
/// the kind and the tool first.
pub fn rows(kind: &str, tool: &str) -> Vec<Vec<&'static str>> {
    let start = format!("{kind}\t{tool}\t");
    gunzip(DECLARATIONS)
        .lines()
        .filter(|line| line.starts_with(&start))
        .map(|line| line.split('\t').collect())
        .collect()
}

/// The full name the legacy parser resolves `name` to for `tool`: a short name or the full name
/// itself, upper-cased as the parser upper-cases it before the lookup.
pub fn full_name(tool: &str, name: &str) -> Option<&'static str> {
    rows("legacy", tool)
        .iter()
        .find(|f| f[2] == name)
        .map(|f| f[3])
}

/// One probe `CommandLineDump` ran, as the reference answered it.
pub fn probe(tool: &str, name: &str) -> Option<Answer> {
    let start = format!("run\t{tool}\t{name}\t");
    let line = gunzip(PROBES).lines().find_map(|l| l.strip_prefix(&start));
    let fields: Vec<&str> = line?.split('\t').collect();
    Some(Answer {
        exit: fields[0].parse().expect("an exit status"),
        stdout: unescape(fields[1]),
        stderr: unescape(fields[2]),
    })
}

/// The usage `parseArgs` prints before a refusal of Barclay's own parser, a line break between the
/// two, and right before what a tool has to say of its arguments.
pub fn usage(tool: &str) -> String {
    let recorded = probe(tool, "barclay_unknown").expect("every tool's probes are in the golden");
    let message = "\nPICARD_RS_PROBE is not a recognized option\n";
    let usage = recorded.stderr.strip_suffix(message);
    usage.expect("the message comes last").to_string()
}

/// The dump's escaping undone: `\\`, `\n`, `\t` and `\r`.
pub fn unescape(field: &str) -> String {
    let mut text = String::with_capacity(field.len());
    let mut chars = field.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            text.push(c);
            continue;
        }
        match chars.next() {
            Some('n') => text.push('\n'),
            Some('t') => text.push('\t'),
            Some('r') => text.push('\r'),
            Some(other) => text.push(other),
            None => text.push('\\'),
        }
    }
    text
}

/// `constructFromString`, then `toString()`: `text` as the class that holds it prints it, or `None`
/// when the class refuses it. `class` is the simple name; `constants` are an enum's, which takes
/// one of them as it is spelled.
pub fn constructed(class: &str, constants: &str, text: &str) -> Option<String> {
    let integer = |low: i64, high: i64| {
        let value = java_integer(text).filter(|value| (low..=high).contains(value));
        value.map(|value| value.to_string())
    };
    if !constants.is_empty() {
        let known = constants.split(',').any(|constant| constant == text);
        return known.then(|| text.to_string());
    }
    match class {
        "Integer" => integer(i32::MIN.into(), i32::MAX.into()),
        "Long" => integer(i64::MIN, i64::MAX),
        "Double" => java_double(text).map(jmath::to_string::double_to_string),
        "Float" => java_double(text).map(|v| jmath::to_string::float_to_string(v as f32)),
        // `new Boolean(s)`: true for `true` in any case, false for anything else.
        "Boolean" => Some(text.eq_ignore_ascii_case("true").to_string()),
        // A `File` would fold the slashes of a URL, which this port opens and Picard does not.
        "File" if htsjdk_nio::is_remote(text) => Some(text.to_string()),
        "File" => Some(normalize_file(text)),
        "Iso8601Date" => crate::add_or_replace_read_groups::iso8601(text),
        "Date" => crate::command_line::parse_date(text).map(crate::command_line::java_date),
        "ReadStructure" => crate::illumina_files::parse_read_structure(text)
            .map(|segments| segments.iter().map(ToString::to_string).collect()),
        _ => Some(text.to_string()),
    }
}

/// The banner `instanceMain` logs before a legacy command line is parsed, the command line put in
/// the new syntax by `convertPicardStyleToPosixStyle`.
pub fn banner(tool: &str, words: &[String]) -> String {
    let syntax: Vec<String> = words
        .iter()
        .map(|word| match word.split_once('=') {
            None => word.clone(),
            Some(("EXTRA_ARGUMENT", value)) => {
                format!(
                    "-EXTRA_ARGUMENT {}",
                    value.replace("::", "::--").replace('=', " ")
                )
            }
            Some((name, value)) => format!("-{name} {value}"),
        })
        .collect();
    let message = [
        "",
        "",
        "********** NOTE: Picard's command line syntax is changing.",
        "**********",
        "********** For more information, please see:",
        "********** ",
        SYNTAX_TRANSITION_URL,
        "**********",
        "********** The command line looks like this in the new syntax:",
        "**********",
        &format!("**********    {tool} {}", syntax.join(" ")),
        "**********",
        "",
        "",
    ]
    .join("\n");
    format!("INFO\t1970-01-01 00:00:00\t{tool}\t{message}\n")
}

/// The words `CommandLineDump` put after the tool's name for each probe.
pub fn probe_args(name: &str) -> &'static [&'static str] {
    match name {
        "legacy_unknown" => &["PICARD_RS_PROBE=1"],
        "legacy_lowercase" => &["picard_rs_probe=1"],
        "legacy_word" => &["VERBOSITY=INFO", "picard_rs_probe"],
        "legacy_missing" => &["VERBOSITY=INFO"],
        "word" => &["picard_rs_probe"],
        "help_short" => &["-h"],
        "help_long" => &["--help"],
        "help_hidden" => &["-h", "--showHidden"],
        "version" => &["--version"],
        "barclay_unknown" => &["--PICARD_RS_PROBE", "1"],
        "barclay_embedded" => &["--PICARD_RS_PROBE=1"],
        "mixed_help" => &["PICARD_RS_PROBE=1", "-h"],
        _ => &[],
    }
}
