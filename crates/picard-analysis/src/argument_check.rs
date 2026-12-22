//! What Picard does with a command line before the tool runs: refuse an argument the tool does not
//! declare, and print the usage for `-h`, `--help` and `--version`.
//!
//! Ported from Picard 3.5.0 (`CommandLineProgram.instanceMain`, `getCommandLineParserForArgs`,
//! `CommandLineSyntaxTranslater`) and Barclay 5.0.0 (`LegacyCommandLineArgumentParser`,
//! `CommandLineArgumentParser`), as far as the refusals and the help go.
//!
//! Picard picks a parser per command line. A word with `=` that does not start with `-` makes it
//! legacy syntax, which `LegacyCommandLineArgumentParser` reads after htsjdk's `Log` prints a
//! banner saying the syntax is changing; any `-` word makes it Barclay syntax, with a warning when
//! both kinds are present. The legacy parser upper-cases a name before it looks it up, so
//! `input=x.bam` is `INPUT`, and refuses the first name it does not hold, or the first bare word
//! of a tool without positional arguments, with the tool's whole usage after the message.
//!
//! Nothing here is written from the documentation. The names each parser accepts are dumped from
//! the parsers' own tables (`tools/commandline-conformance/CommandLineDeclarationsDump.java`), and
//! every text a refusal or a help request prints is the reference's own output for a probe command
//! line (`CommandLineDump.java`), with only the user's words put in. Both goldens are embedded, so
//! a binary prints the bytes Picard 3.5.0 printed, and the second one is decompressed only when a
//! command line is refused.
//!
//! Both syntaxes run the tool: a Barclay-syntax argument the tool declares, `--INPUT x` or `-I x`,
//! reaches it as `INPUT=x` (`args::from_barclay`), and Barclay's required-argument checks answer
//! for it as they do for a `NAME=value` line.

use std::collections::HashSet;
use std::io::Read;
use std::sync::{Mutex, OnceLock};

use crate::java_hash_map::string_hash_code;
use crate::java_hash_table::order_of_puts;

static DECLARATIONS: &[u8] = include_bytes!("../tests/data/command_line_declarations.txt.gz");
static PROBES: &[u8] = include_bytes!("../tests/data/command_line.txt.gz");

/// Names the legacy parser refuses that the covering arrays pass in `NAME=value` form all the same.
/// The flow arguments of `CollectQualityYieldMetricsFlow` are in a collection only Barclay's parser
/// sees, and the runner strips the dashes off every argument it hands a port, so refusing them
/// would refuse rows the reference ran.
const ARRAY_ONLY: &[(&str, &str)] = &[
    (
        "CollectQualityYieldMetricsFlow",
        "FLOW-FILL-EMPTY-BINS-VALUE",
    ),
    ("CollectQualityYieldMetricsFlow", "FLOW-IGNORE-T0-TAG"),
];

/// `@Argument(minElements)`, which only the legacy parser counts: every option of Picard 3.5.0 that
/// has one, in each tool that declares or inherits it.
const MIN_ELEMENTS: &[(&str, &str, usize)] = &[
    ("AccumulateQualityYieldMetrics", "INPUT", 1),
    ("AccumulateVariantCallingMetrics", "INPUT", 1),
    ("CheckIlluminaDirectory", "LANES", 1),
    ("CollectHsMetrics", "BAIT_INTERVALS", 1),
    ("CollectHsMetrics", "TARGET_INTERVALS", 1),
    ("CollectTargetedPcrMetrics", "TARGET_INTERVALS", 1),
    ("CompareGtcFiles", "INPUT", 2),
    ("CompareMetrics", "INPUT", 2),
    ("CrosscheckFingerprints", "INPUT", 1),
    ("CrosscheckReadGroupFingerprints", "INPUT", 1),
    ("IntervalListTools", "INPUT", 1),
    ("MakeVcfSampleNameMap", "INPUT", 1),
    ("MergeSamFiles", "INPUT", 1),
    ("MergeVcfs", "INPUT", 1),
    ("SamToFastqWithTags", "SEQUENCE_TAG_GROUP", 1),
];

const SYNTAX_TRANSITION_URL: &str =
    "https://github.com/broadinstitute/picard/wiki/Command-Line-Syntax-Transition-For-Users-(Pre-Transition)";

/// What a refused or answered command line prints, and the status the process exits with.
#[derive(Debug, PartialEq, Eq)]
pub struct Answer {
    pub exit: i32,
    pub stdout: String,
    pub stderr: String,
}

/// The names one tool's two parsers accept.
pub struct Declared {
    /// The legacy parser's `optionMap` keys, upper-cased as it holds them.
    pub legacy: HashSet<String>,
    /// Barclay's full and short names.
    pub barclay: HashSet<String>,
    /// Whether the tool takes positional words.
    pub positional: bool,
}

/// Refuses the process's command line the way Picard would, or prints the help it asked for, and
/// exits; returns when the tool should run. Every binary calls this first.
pub fn check(tool: &str) {
    crate::remote::stage_and_rerun(tool);
    crate::args::set_tool(tool);
    // The words as typed: the banner prints them so, `i=x` and not `-INPUT x`.
    let args: Vec<String> = std::env::args().skip(1).collect();
    // The runner hands the port `NAME=value` for a command line the reference was given as
    // `--NAME value`, and says so: the two parsers disagree on what is required.
    let barclay_syntax =
        std::env::var_os("PICARD_RS_BARCLAY_SYNTAX").is_some() || !is_legacy_style(&args);
    let missing = if barclay_syntax {
        missing
    } else {
        legacy_missing
    };
    if let Some(answer) = answer(tool, &args).or_else(|| missing(tool, &args)) {
        print!("{}", answer.stdout);
        eprint!("{}", answer.stderr);
        std::process::exit(answer.exit);
    }
    // `CommandLineProgram.instanceMain` keeps the line it parsed as a metrics header, and
    // `StringHeader` takes no newline.
    if args.iter().any(|arg| arg.contains('\n')) {
        crate::metrics_cli::thrown(
            "java.lang.IllegalArgumentException: Supplied String contains illegal character '\n'.",
        );
    }
}

/// `CommandLineSyntaxTranslater.isLegacyPicardStyle`: a `NAME=value` word, and no `-` word. Any
/// other line, an empty one included, goes to Barclay's parser.
fn is_legacy_style(args: &[String]) -> bool {
    args.iter().any(|a| !a.starts_with('-') && a.contains('='))
        && !args.iter().any(|a| a.starts_with('-'))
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

/// What `CommandLineDeclarationsDump` recorded for `tool`, or `None` for a name Picard does not have.
pub fn declared(tool: &str) -> Option<Declared> {
    let mut declared = Declared {
        legacy: HashSet::new(),
        barclay: HashSet::new(),
        positional: false,
    };
    let mut found = false;
    for line in gunzip(DECLARATIONS).lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 || fields[1] != tool {
            continue;
        }
        found = true;
        match fields[0] {
            "legacy" => drop(declared.legacy.insert(fields[2].to_string())),
            "barclay" => drop(declared.barclay.insert(fields[2].to_string())),
            "positional" => declared.positional = true,
            _ => {}
        }
    }
    // The dump's `barclay` rows hold an empty full name wherever `@Argument` names none, which is
    // nearly everywhere: Barclay then takes the field's name, which is the legacy parser's full
    // name. So the full names are the legacy rows' fourth field.
    for line in gunzip(DECLARATIONS).lines() {
        let fields: Vec<&str> = line.splitn(4, '\t').collect();
        if fields.len() == 4 && fields[0] == "legacy" && fields[1] == tool {
            declared.barclay.insert(fields[3].to_string());
        }
    }
    declared.barclay.remove("");
    for (owner, name) in ARRAY_ONLY {
        if *owner == tool {
            declared.legacy.insert(name.to_string());
        }
    }
    found.then_some(declared)
}

/// The full name the legacy parser resolves `name` to for `tool`: a short name or the full name
/// itself, upper-cased as the parser upper-cases it before the lookup.
pub fn full_name(tool: &str, name: &str) -> Option<&'static str> {
    gunzip(DECLARATIONS).lines().find_map(|line| {
        let fields: Vec<&str> = line.splitn(4, '\t').collect();
        (fields.len() == 4 && fields[0] == "legacy" && fields[1] == tool && fields[2] == name)
            .then(|| fields[3])
    })
}

/// The class of `tool`'s option `full`, as the declarations dump names it.
pub fn option_class(tool: &str, full: &str) -> Option<&'static str> {
    checked(tool, full).map(|option| option.class)
}

/// Whether `tool`'s option `full` is a `Boolean`, which Barclay reads as a flag.
pub fn is_boolean(tool: &str, full: &str) -> bool {
    checked(tool, full).is_some_and(|option| option.class == "java.lang.Boolean")
}

/// One probe `CommandLineDump` ran, as the reference answered it.
pub fn probe(tool: &str, name: &str) -> Option<Answer> {
    gunzip(PROBES).lines().find_map(|line| {
        let fields: Vec<&str> = line.split('\t').collect();
        (fields.len() == 6 && fields[0] == "run" && fields[1] == tool && fields[2] == name).then(
            || Answer {
                exit: fields[3].parse().expect("an exit status"),
                stdout: unescape(fields[4]),
                stderr: unescape(fields[5]),
            },
        )
    })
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

/// `CommandLineSyntaxTranslater.isLegacyPicardStyle`, without its warning: some word is
/// `NAME=value` and none starts with `-`.
fn legacy_words(args: &[String]) -> bool {
    args.iter().any(|a| !a.starts_with('-') && a.contains('='))
}

/// The banner `instanceMain` logs before a legacy command line is parsed, the command line put in
/// the new syntax by `convertPicardStyleToPosixStyle`.
pub fn banner(tool: &str, args: &[String]) -> String {
    let syntax: Vec<String> = args
        .iter()
        .map(|arg| match arg.split_once('=') {
            None => arg.clone(),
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

/// A recorded legacy probe's answer for `args`: the banner rebuilt for them, the message replaced,
/// and everything else as the reference printed it. Between the banner and the message there can be
/// log4j's warnings from building the parser (`Hidden annotation is not honored for
/// --DROP_MISSING_CONTIGS`), which are kept.
fn reworded(tool: &str, name: &str, message: &str, args: &[String], replacement: &str) -> Answer {
    let recorded = probe(tool, name).expect("every tool's probes are in the golden");
    let (before, after) = recorded
        .stderr
        .split_once(message)
        .expect("the probe's message is in what the reference printed");
    let words: Vec<String> = probe_args(name).iter().map(|w| w.to_string()).collect();
    let between = before
        .strip_prefix(banner(tool, &words).as_str())
        .expect("the probe's banner is the one this module builds");
    Answer {
        exit: recorded.exit,
        stdout: recorded.stdout,
        stderr: format!("{}{between}{replacement}{after}", banner(tool, args)),
    }
}

/// The words `CommandLineDump` put after the tool's name for each probe.
pub fn probe_args(name: &str) -> &'static [&'static str] {
    match name {
        "legacy_unknown" => &["PICARD_RS_PROBE=1"],
        "legacy_lowercase" => &["picard_rs_probe=1"],
        "legacy_word" => &["VERBOSITY=INFO", "picard_rs_probe"],
        "word" => &["picard_rs_probe"],
        "help_short" => &["-h"],
        "help_long" => &["--help"],
        "version" => &["--version"],
        "barclay_unknown" => &["--PICARD_RS_PROBE", "1"],
        "barclay_embedded" => &["--PICARD_RS_PROBE=1"],
        "mixed_help" => &["PICARD_RS_PROBE=1", "-h"],
        _ => &[],
    }
}

/// What Picard 3.5.0 does with `args` for `tool` before the tool runs, or `None` when it goes on to
/// run the tool.
pub fn answer(tool: &str, args: &[String]) -> Option<Answer> {
    refused_word(tool, args).or_else(|| {
        args.iter()
            .any(|a| a.starts_with('-'))
            .then(|| validate(tool, &crate::args::from_barclay(tool, args)))?
    })
}

/// What the parser refuses in the words themselves, whatever else the line should have held.
pub fn refused_word(tool: &str, args: &[String]) -> Option<Answer> {
    let declared = declared(tool)?;
    let dashed = args.iter().any(|a| a.starts_with('-'));
    if legacy_words(args) && !dashed {
        return legacy(tool, &declared, args);
    }
    if !dashed {
        // No `-` word and no `NAME=value`: Barclay's parser, and only bare words are left for it to
        // refuse, joined as `Collectors.joining("{", ",", "}")` does, whose delimiter comes first.
        if args.is_empty() || declared.positional {
            return None;
        }
        let words = args.join("{");
        let recorded = probe(tool, "word")?;
        let message = "picard_rs_probe";
        let (before, after) = recorded.stderr.rsplit_once(message)?;
        return Some(Answer {
            exit: recorded.exit,
            stdout: recorded.stdout,
            stderr: format!("{before}{words}{after}"),
        });
    }
    barclay(tool, &declared, args)
}

/// What `LegacyCommandLineArgumentParser.parseOption` checks of one option's value, from the
/// option's `option` row.
struct Checked {
    collection: bool,
    /// The class `constructFromString` builds the value with.
    class: &'static str,
    /// An enum's constants, comma-separated; empty for any other class.
    constants: &'static str,
}

/// The `option` row of `tool`'s option `full`.
fn checked(tool: &str, full: &str) -> Option<Checked> {
    gunzip(DECLARATIONS).lines().find_map(|line| {
        let f: Vec<&'static str> = line.split('\t').collect();
        (f.len() == 7 && f[0] == "option" && f[1] == tool && f[2] == full).then(|| Checked {
            collection: f[3] == "true",
            class: f[5],
            constants: f[6],
        })
    })
}

/// The message `parseOption` prints for `key=value` when it refuses it, with `set` the options
/// already given. `key` is the name as typed, upper-cased.
fn refusal(key: &str, value: &str, option: &Checked, set: bool) -> Option<String> {
    if !option.collection && set {
        return Some(format!(
            "ERROR: Option '{key}' cannot be specified more than once."
        ));
    }
    // `null` for a required option is refused by the legacy parser but not by Barclay's, which
    // the covering arrays run the reference with, so it is left to the tool.
    if value == "null" {
        return None;
    }
    let simple = option
        .class
        .rsplit(['.', '$'])
        .next()
        .unwrap_or(option.class);
    if !option.constants.is_empty() {
        // `Enum.valueOf` takes the exact name.
        return (!option.constants.split(',').any(|c| c == value))
            .then(|| format!("ERROR: '{value}' is not a valid value for {simple}."));
    }
    let range = match option.class {
        "java.lang.Integer" => Some(i32::MIN as i64..=i32::MAX as i64),
        "java.lang.Long" => Some(i64::MIN..=i64::MAX),
        "java.lang.Short" => Some(i16::MIN as i64..=i16::MAX as i64),
        "java.lang.Byte" => Some(i8::MIN as i64..=i8::MAX as i64),
        _ => None,
    };
    // shortcut: only enums and numbers are checked; a value another class's `String`
    // constructor refuses (`ReadStructure`, `Iso8601Date`) is left to the tool.
    let refused = match (range, option.class) {
        (Some(range), _) => {
            !crate::command_line::java_integer(value).is_some_and(|v| range.contains(&v))
        }
        (None, "java.lang.Double" | "java.lang.Float") => {
            crate::command_line::java_double(value).is_none()
        }
        _ => false,
    };
    refused.then(|| format!("ERROR: Problem constructing {simple} from the string '{value}'."))
}

fn legacy(tool: &str, declared: &Declared, args: &[String]) -> Option<Answer> {
    let refuse = |message: String| {
        reworded(
            tool,
            "legacy_unknown",
            "ERROR: Unrecognized option: PICARD_RS_PROBE",
            args,
            &message,
        )
    };
    let mut set = HashSet::new();
    let mut i = 0;
    while i < args.len() {
        let arg = &args[i];
        i += 1;
        match arg.split_once('=') {
            Some((name, value)) => {
                // `arg.split("=", 2)`: a NAME= with nothing after it takes the next word.
                let value = if value.is_empty() && i < args.len() {
                    i += 1;
                    args[i - 1].as_str()
                } else {
                    value
                };
                let key = name.to_uppercase();
                // An options file is read by the parser itself, and the binary is left to it.
                if key == "OPTIONS_FILE" {
                    continue;
                }
                if !declared.legacy.contains(&key) {
                    return Some(refuse(format!("ERROR: Unrecognized option: {key}")));
                }
                let Some(full) = full_name(tool, &key) else {
                    continue;
                };
                let Some(option) = checked(tool, full) else {
                    continue;
                };
                if let Some(message) = refusal(&key, value, &option, set.contains(full)) {
                    return Some(refuse(message));
                }
                set.insert(full);
            }
            None if declared.positional => {}
            None => {
                let message = "ERROR: Invalid argument 'picard_rs_probe'.";
                return Some(reworded(
                    tool,
                    "legacy_word",
                    message,
                    args,
                    &format!("ERROR: Invalid argument '{arg}'."),
                ));
            }
        }
    }
    None
}

/// `LegacyCommandLineArgumentParser.checkNumArguments`: what a `NAME=value` line is held to once
/// every word of it has parsed. Per option, in the parser's order: a mutex partner given with it, a
/// collection short of its `minElements`, a scalar left without a value or a partner. A required
/// collection that names no minimum may stay empty, where Barclay refuses it.
///
/// shortcut: the `validate` rows have no row for an optional option that only its partner calls
/// exclusive, so that pair is refused at the partner; dump every option if a report shows it.
pub fn legacy_missing(tool: &str, args: &[String]) -> Option<Answer> {
    // The full names given, each with how many values it holds: `null` empties a collection.
    let mut given: Vec<(&'static str, usize)> = Vec::new();
    for (name, value) in args.iter().filter_map(|arg| arg.split_once('=')) {
        // An options file holds words this cannot see, so it does not count them.
        if name.eq_ignore_ascii_case("OPTIONS_FILE") {
            return None;
        }
        let Some(full) = full_name(tool, &name.to_uppercase()) else {
            continue;
        };
        let held = given.iter().find(|(n, _)| *n == full).map_or(0, |g| g.1);
        given.retain(|(n, _)| *n != full);
        given.push((full, if value == "null" { 0 } else { held + 1 }));
    }
    let values = |name: &str| given.iter().find(|(n, _)| *n == name).map(|g| g.1);
    let rows: Vec<Vec<&str>> = gunzip(DECLARATIONS)
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|f| f.len() == 7 && f[0] == "validate" && f[1] == tool)
        .collect();
    let refused = |(at, f): (usize, &Vec<&str>)| {
        let (name, starts_empty) = (f[2], f[5] == "true");
        // The annotation's names, then those of the options declared later that name this one, in
        // the order of the `HashSet` they are held in.
        let mut mutex: Vec<&str> = f[6].split(',').filter(|m| !m.is_empty()).collect();
        for later in &rows[at + 1..] {
            if later[6].split(',').any(|m| m == name) && !mutex.contains(&later[2]) {
                mutex.push(later[2]);
            }
        }
        let mutex = order_of_puts(mutex.into_iter().map(|m| (string_hash_code(m), m)), 16);
        let provided: Vec<&str> = mutex
            .iter()
            .copied()
            .filter(|m| values(m).is_some())
            .collect();
        if values(name).is_some() && !provided.is_empty() {
            let provided = provided.join(" ");
            return Some(format!(
                "Option '{name}' cannot be used in conjunction with option(s) {provided}"
            ));
        }
        if f[3] == "true" {
            let least = MIN_ELEMENTS.iter().find(|m| (m.0, m.1) == (tool, name))?.2;
            return (starts_empty && values(name).unwrap_or(0) < least)
                .then(|| format!("Option '{name}' must be specified at least {least} times."));
        }
        // The legacy parser calls an option optional when it has a default.
        if f[4] == "true" || !starts_empty || values(name).is_some() || !provided.is_empty() {
            return None;
        }
        Some(if mutex.is_empty() {
            format!("Option '{name}' is required.")
        } else {
            let mutex = mutex.join(", ");
            format!("Option '{name}' is required unless any of [{mutex}] are specified.")
        })
    };
    let words = args.iter().filter(|a| !a.contains('=')).count();
    let message = rows.iter().enumerate().find_map(refused).or_else(|| {
        let least = min_positional(tool).filter(|&least| words < least)?;
        Some(format!(
            "At least {least} positional arguments must be specified."
        ))
    })?;
    // The usage after it is the one that follows a refused word, which a tool that takes words has
    // no probe of.
    let (probe, recorded) = match min_positional(tool) {
        None => ("legacy_word", "ERROR: Invalid argument 'picard_rs_probe'."),
        Some(_) => (
            "legacy_unknown",
            "ERROR: Unrecognized option: PICARD_RS_PROBE",
        ),
    };
    Some(reworded(
        tool,
        probe,
        recorded,
        args,
        &format!("ERROR: {message}"),
    ))
}

/// How many positional words `tool` asks for, `None` when it takes none.
fn min_positional(tool: &str) -> Option<usize> {
    gunzip(DECLARATIONS).lines().find_map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        (f.len() >= 3 && f[0] == "positional" && f[1] == tool).then(|| f[2].parse().ok())?
    })
}

fn barclay(tool: &str, declared: &Declared, args: &[String]) -> Option<Answer> {
    // `isLegacyPicardStyle` runs twice on a mixed command line, in `instanceMain` and in
    // `getCommandLineParserForArgs`, and warns each time.
    let warning = if legacy_words(args) {
        let mixed = probe(tool, "mixed_help")?;
        let help = probe(tool, "help_short")?;
        mixed.stderr.strip_suffix(help.stderr.as_str())?.to_string()
    } else {
        String::new()
    };
    let mut help = None;
    let mut version = false;
    for arg in args.iter().filter(|a| a.starts_with('-')) {
        let word = arg.trim_start_matches('-');
        let name = word.split_once('=').map_or(word, |(name, _)| name);
        if !declared.barclay.contains(name) {
            let (probe_name, message, replacement) = if word.contains('=') {
                (
                    "barclay_embedded",
                    "Can't parse option name containing an embedded '=' (PICARD_RS_PROBE=1)",
                    format!("Can't parse option name containing an embedded '=' ({word})"),
                )
            } else {
                (
                    "barclay_unknown",
                    "PICARD_RS_PROBE is not a recognized option",
                    format!("{word} is not a recognized option"),
                )
            };
            let recorded = probe(tool, probe_name)?;
            let (before, after) = recorded.stderr.rsplit_once(message)?;
            return Some(Answer {
                exit: recorded.exit,
                stdout: recorded.stdout,
                stderr: format!("{warning}{before}{replacement}{after}"),
            });
        }
        match name {
            "h" if help.is_none() => help = Some("help_short"),
            "help" if help.is_none() => help = Some("help_long"),
            "version" => version = true,
            _ => {}
        }
    }
    let shown = help.or(version.then_some("version"))?;
    let recorded = probe(tool, shown)?;
    Some(Answer {
        exit: recorded.exit,
        stdout: recorded.stdout,
        stderr: format!("{warning}{}", recorded.stderr),
    })
}

/// `CommandLineArgumentParser.validateArguments`, from the `validate` rows: per definition in the
/// parser's order, an argument given together with a mutex partner, then a required one not given
/// (a collection: left empty) with none of its partners given. The covering arrays run the
/// reference in Barclay syntax, so this is Barclay's answer even to a `NAME=value` line.
fn validate(tool: &str, args: &[String]) -> Option<Answer> {
    // Each full name given, and for a collection whether `null` left it empty.
    let mut given: Vec<(&'static str, bool)> = Vec::new();
    for arg in args {
        let Some((name, value)) = arg.split_once('=') else {
            continue;
        };
        if let Some(full) = full_name(tool, &name.to_uppercase()) {
            given.retain(|(n, _)| *n != full);
            given.push((full, value == "null"));
        }
    }
    let set = |name: &str| given.iter().find(|(n, _)| *n == name);
    for line in gunzip(DECLARATIONS).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 7 || f[0] != "validate" || f[1] != tool {
            continue;
        }
        let (name, collection, optional, starts_empty) =
            (f[2], f[3] == "true", f[4] == "true", f[5] == "true");
        let mutex: Vec<&str> = f[6].split(',').filter(|m| !m.is_empty()).collect();
        let provided: Vec<&str> = mutex.iter().copied().filter(|m| set(m).is_some()).collect();
        let message = if set(name).is_some() && !provided.is_empty() {
            format!(
                "Argument '{name}' cannot be used in conjunction with argument(s) {}",
                provided.join(" ")
            )
        } else {
            let missing = match set(name) {
                // Barclay counts an unset required scalar missing even with a default (`ViewSam
                // --INPUT x` refuses ALIGNMENT_STATUS); a collection only while it starts empty.
                None => !collection || starts_empty,
                Some((_, emptied)) => collection && *emptied,
            };
            if optional || !missing || !provided.is_empty() {
                continue;
            }
            let why = if mutex.is_empty() {
                format!("Argument '{name}' is required")
            } else {
                format!(
                    "Argument '{name}' is required unless one of {{[{}]}} are provided",
                    mutex.join(", ")
                )
            };
            format!("Argument {name} was missing: {why}")
        };
        return Some(barclay_refusal(tool, &message));
    }
    None
}

/// Barclay's refusal of a command line, the tool's whole usage and then `message`, as it prints an
/// unknown argument; what `metrics_cli::refuse_validation` prints too.
fn barclay_refusal(tool: &str, message: &str) -> Answer {
    probe(tool, "barclay_unknown")
        .and_then(|recorded| {
            let (before, after) = recorded
                .stderr
                .rsplit_once("PICARD_RS_PROBE is not a recognized option")?;
            Some(Answer {
                exit: recorded.exit,
                stdout: recorded.stdout,
                stderr: format!("{before}{message}{after}"),
            })
        })
        .unwrap_or_else(|| Answer {
            exit: 1,
            stdout: String::new(),
            stderr: format!("USAGE: {tool} [arguments]\n\n{message}\n"),
        })
}

/// Barclay's refusal of a `NAME=value` line left short of what it requires, read as the
/// `--NAME value` line it stands for: `CommandLineArgumentParser`'s positional count, then
/// `validate`. The legacy parser Picard hands a `NAME=value` line runs `ViewSam INPUT=x`, which
/// Barclay refuses (ALIGNMENT_STATUS is required), so `check` asks this only when the runner says
/// (`PICARD_RS_BARCLAY_SYNTAX`) that the reference was given the line in Barclay's syntax.
pub fn missing(tool: &str, args: &[String]) -> Option<Answer> {
    // An options file holds words this cannot see, so it does not count them.
    if args.iter().any(|a| {
        a.split_once('=')
            .is_some_and(|(name, _)| name.eq_ignore_ascii_case("OPTIONS_FILE"))
    }) {
        return None;
    }
    let bare = args.iter().filter(|a| !a.contains('=')).count();
    min_positional(tool)
        .filter(|&min| bare < min)
        .map(|min| {
            barclay_refusal(
                tool,
                &format!(
                "Argument Positional Argument was missing: At least {min} positional arguments \
                 must be specified."
            ),
            )
        })
        .or_else(|| validate(tool, args))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn words(line: &[&str]) -> Vec<String> {
        line.iter().map(|w| w.to_string()).collect()
    }

    #[test]
    fn the_parser_picard_picks() {
        assert!(is_legacy_style(&words(&["I=x", "O=y"])));
        assert!(!is_legacy_style(&words(&[])));
        assert!(!is_legacy_style(&words(&["I=x", "--O", "y"])));
        assert!(!is_legacy_style(&words(&["--INPUT", "x"])));
    }

    /// CollectIlluminaBasecallingMetricsTest.testNonIndexedRunLane1, whose arguments come out of the
    /// extraction as four bare words: CommandLineArgumentParser.java:516 in Barclay 5.0.0.
    #[test]
    fn stray_words_are_joined_by_a_brace() {
        let answer = refused_word("CollectIlluminaBasecallingMetrics", &words(&["null"; 4]));
        assert!(answer.expect("refused").stderr.ends_with(
            "\nIllegal argument value: Positional arguments were provided \
             ',null{null{null{null}' but no positional argument is defined for this tool.\n"
        ));
    }

    #[test]
    fn a_required_argument_missing_from_a_name_value_line() {
        let answer = validate("RevertSam", &words(&["INPUT=in.bam"])).expect("refused");
        assert_eq!(answer.exit, 1);
        // The whole usage first, as Barclay prints it.
        assert!(answer
            .stderr
            .starts_with("USAGE: RevertSam [arguments]\n\n"));
        assert!(answer.stderr.ends_with(
            "\nArgument OUTPUT was missing: Argument 'OUTPUT' is required unless one of \
             {[OUTPUT_MAP]} are provided\n"
        ));
    }

    #[test]
    fn a_mutex_partner_given_answers_for_the_required_one() {
        assert!(validate("RevertSam", &words(&["INPUT=in.bam", "OUTPUT_MAP=m.tsv"])).is_none());
        let both = validate(
            "RevertSam",
            &words(&["INPUT=a", "OUTPUT=b", "OUTPUT_MAP=c"]),
        );
        assert!(both
            .expect("refused")
            .stderr
            .contains("cannot be used in conjunction with"));
    }

    #[test]
    fn a_required_argument_with_a_default_is_not_missing() {
        // ViewSam's ALIGNMENT_STATUS and PF_STATUS are required but default to All: Picard runs
        // the legacy line, which `validate` (Barclay's check) is no longer asked of.
        assert!(answer("ViewSam", &words(&["INPUT=in.bam"])).is_none());
        assert!(validate("ViewSam", &words(&["PF_STATUS=PF"])).is_some());
    }
}
