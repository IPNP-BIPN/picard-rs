//! Barclay's legacy parser (5.0.0), which reads a Picard command line made of `NAME=value` words:
//! what they set, or what the parser prints as it refuses them.
//!
//! Ported from `org.broadinstitute.barclay.argparser.LegacyCommandLineArgumentParser`.
//!
//! It takes a name in any case and never says what an unknown one was typed as, constructs a value
//! with its class's `String` constructor (so `CREATE_INDEX=T` is false), enforces no range, and
//! opens no list file. An options file's words are read where `OPTIONS_FILE=` stands, a word of the
//! line after it taking over the value a file gave.

use std::collections::HashSet;

use crate::argument_check::{
    banner, constructed, full_name, probe, probe_args, rows, Given, Parsed, Stop,
};
use crate::barclay::{java_lines, java_trim};

/// What the legacy parser printed for the probe `name`, on either side of its `message`: the lines
/// logged as the parser was built, and the usage.
fn printed(tool: &str, name: &str, message: &str) -> (String, String) {
    let recorded = probe(tool, name).expect("every tool's probes are in the golden");
    let words: Vec<String> = probe_args(name).iter().map(|w| w.to_string()).collect();
    let (_, rest) = recorded
        .stderr
        .split_once(&(banner(tool, &words) + "\n"))
        .expect("the probe's banner is the one this port builds");
    let (log, usage) = rest
        .split_once(&format!("ERROR: {message}\n\n"))
        .expect("the probe's message is in what Picard printed");
    (log.to_string(), usage.to_string())
}

/// The lines logged as the parser is built, and `usage(true, true)`.
fn whole(tool: &str) -> (String, String) {
    let message = "Unrecognized option: PICARD_RS_PROBE";
    printed(tool, "legacy_unknown", message)
}

/// `usage(false, true)`, the tool's options without the ones every tool has.
fn own(tool: &str) -> String {
    if rows("positional", tool).is_empty() {
        printed(tool, "legacy_word", "Invalid argument 'picard_rs_probe'.").1
    } else {
        let message = "At least 2 positional arguments must be specified.";
        printed(tool, "legacy_missing", message).1
    }
}

/// `stop` after which the parser prints a usage, a blank line in front.
fn then(stop: Stop, usage: impl FnOnce() -> String) -> Stop {
    match stop {
        Stop::Printed(text) => Stop::Printed(format!("{text}\n{}", usage())),
        stop => stop,
    }
}

/// `stop` with the lines logged as the parser is built in front.
fn logged(tool: &str, stop: Stop) -> Stop {
    match stop {
        Stop::Printed(text) => Stop::Printed(format!("{}{text}", whole(tool).0)),
        stop => stop,
    }
}

fn error<T>(message: String) -> Result<T, Stop> {
    Err(Stop::Printed(format!("ERROR: {message}\n")))
}

/// What the parser logs and prints when `CommandLineProgram.parseArgs` asks it for `usage(true,
/// false)`: for a line the tool itself refuses, or an options file that cannot be read.
pub fn usage(tool: &str) -> String {
    let (log, usage) = whole(tool);
    format!(
        "{log}00:00:00.000 WARN  LegacyCommandLineArgumentParser - Hidden arguments are always \
         printed in LegacyCommandLineArgumentParser\n{usage}"
    )
}

/// `parseArguments`, up to the checks [`validate`] makes.
pub fn read(tool: &str, words: &[String]) -> Result<Parsed, Stop> {
    let mut parser = Parser {
        tool,
        options: rows("option", tool),
        parsed: Parsed::default(),
        from_file: HashSet::new(),
    };
    match parser.words(words) {
        Ok(()) => Ok(parser.parsed),
        Err(stop) => Err(logged(tool, stop)),
    }
}

struct Parser<'a> {
    tool: &'a str,
    options: Vec<Vec<&'static str>>,
    parsed: Parsed,
    /// The options an options file set last, which another word may set again.
    from_file: HashSet<&'static str>,
}

impl Parser<'_> {
    fn words(&mut self, words: &[String]) -> Result<(), Stop> {
        let tool = self.tool;
        let mut words = words.iter();
        while let Some(word) = words.next() {
            if let Some((name, value)) = word.split_once('=') {
                // `NAME=` takes the next word, whatever it is.
                let next = if value.is_empty() { words.next() } else { None };
                let value = next.map_or(value, String::as_str);
                self.option(name, value, false)
                    .map_err(|stop| then(stop, || whole(tool).1))?;
            } else {
                self.positional(word)
                    .map_err(|stop| then(stop, || own(tool)))?;
            }
        }
        Ok(())
    }

    /// `parsePositionalArgument`. Only CompareSAMs takes any, and as a `File`.
    fn positional(&mut self, word: &str) -> Result<(), Stop> {
        let Some(most) = rows("positional", self.tool).first().map(|f| f[3]) else {
            return error(format!("Invalid argument '{word}'."));
        };
        if self.parsed.positional.len() >= most.parse().expect("a count") {
            return error(format!(
                "No more than {most} positional arguments may be specified on the command line."
            ));
        }
        let word = crate::command_line::normalize_file(word);
        self.parsed.positional.push(word);
        Ok(())
    }

    /// `parseOption`.
    fn option(&mut self, name: &str, value: &str, in_file: bool) -> Result<(), Stop> {
        let key = name.to_uppercase();
        if key == "OPTIONS_FILE" {
            self.parsed.options_files.push(value.to_string());
            return self.options_file(value);
        }
        let full = full_name(self.tool, &key);
        let Some(option) = self.options.iter().find(|o| Some(o[2]) == full) else {
            // An options file may name what the tool does not have.
            return if in_file {
                Ok(())
            } else {
                error(format!("Unrecognized option: {key}"))
            };
        };
        let (name, collection, optional) = (option[2], option[3] == "true", option[4] == "true");
        let (class, constants) = (simple(option[5]), option[6]);
        let count = |at: usize| option[at].parse::<usize>().expect("a count");
        let given = self.parsed.given.iter().position(|g| g.name == name);
        if !collection && given.is_some() && !self.from_file.contains(name) {
            return error(format!(
                "Option '{key}' cannot be specified more than once."
            ));
        }
        let made = match value {
            "null" if optional => "null".to_string(),
            "null" => return error(format!("non-null value must be provided for '{key}'.")),
            _ => match constructed(class, constants, value) {
                Some(made) => made,
                None if constants.is_empty() => {
                    return error(format!(
                        "Problem constructing {class} from the string '{value}'."
                    ))
                }
                None => return error(format!("'{value}' is not a valid value for {class}.")),
            },
        };
        let at = given.unwrap_or_else(|| {
            self.parsed.given.push(Given::new(name));
            self.parsed.given.len() - 1
        });
        let given = &mut self.parsed.given[at];
        if !collection {
            given.values.clear();
        } else if made != "null" && given.held(count(9)) >= count(8) {
            return error(format!(
                "Option '{key}' cannot be used more than {} times.",
                option[8]
            ));
        }
        given.values.push(made);
        if in_file {
            self.from_file.insert(name);
        } else {
            self.from_file.remove(name);
        }
        Ok(())
    }

    /// `parseOptionsFile`: a word a line, no name of it looked up twice.
    fn options_file(&mut self, path: &str) -> Result<(), Stop> {
        let tool = self.tool;
        let Ok(text) = std::fs::read(path) else {
            return Err(Stop::Refused(
                "CommandLineException",
                format!("I/O error loading OPTIONS_FILE={path}"),
            ));
        };
        for line in java_lines(&String::from_utf8_lossy(&text)) {
            if line.starts_with('#') || java_trim(line).is_empty() {
                continue;
            }
            let Some((name, value)) = line.split_once('=') else {
                return Err(Stop::Printed(format!(
                    "Strange line in OPTIONS_FILE {path}: {line}\n{}",
                    whole(tool).1
                )));
            };
            self.option(name, value, true)
                .map_err(|stop| then(stop, || whole(tool).1))?;
        }
        Ok(())
    }
}

/// A class by its simple name.
fn simple(class: &'static str) -> &'static str {
    class.rsplit(['.', '$']).next().unwrap_or(class)
}

/// `checkNumArguments`: what the line is held to once every word of it has parsed. Per option in
/// the parser's order, one given together with a mutex partner, a collection short of its
/// `minElements`, a scalar left without a value or a partner; then the count of positional words. A
/// required collection that names no minimum may stay empty, where Barclay's own parser refuses it.
pub fn validate(tool: &str, parsed: &Parsed) -> Result<(), Stop> {
    let options = rows("option", tool);
    let refused = options.iter().find_map(|f| {
        let (name, collection, optional) = (f[2], f[3] == "true", f[4] == "true");
        let count = |at: usize| f[at].parse::<usize>().expect("a count");
        let mutex: Vec<&str> = f[10].split(',').filter(|m| !m.is_empty()).collect();
        let provided: Vec<&str> = mutex
            .iter()
            .copied()
            .filter(|m| parsed.get(m).is_some())
            .collect();
        let given = parsed.get(name);
        if given.is_some() && !provided.is_empty() {
            let provided = provided.join(" ");
            return Some(format!(
                "Option '{name}' cannot be used in conjunction with option(s) {provided}"
            ));
        }
        if collection {
            let (least, start) = (count(7), count(9));
            let held = given.map_or(start, |g| g.held(start));
            return (held < least)
                .then(|| format!("Option '{name}' must be specified at least {least} times."));
        }
        if optional || given.is_some() || !provided.is_empty() {
            return None;
        }
        Some(if mutex.is_empty() {
            format!("Option '{name}' is required.")
        } else {
            let mutex = mutex.join(", ");
            format!("Option '{name}' is required unless any of [{mutex}] are specified.")
        })
    });
    let refused = refused.or_else(|| {
        let least = rows("positional", tool).first()?[2];
        let short = parsed.positional.len() < least.parse().expect("a count");
        short.then(|| format!("At least {least} positional arguments must be specified."))
    });
    match refused {
        None => Ok(()),
        Some(message) => error(message)
            .map_err(|stop| then(stop, || own(tool)))
            .map_err(|stop| logged(tool, stop)),
    }
}
