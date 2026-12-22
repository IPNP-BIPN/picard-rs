//! Barclay's own parser (`CommandLineArgumentParser` 5.0.0), which reads every Picard command line
//! but one made of `NAME=value` words alone: what the words set, or how the parser stops on them.
//!
//! Ported from `org.broadinstitute.barclay.argparser.CommandLineArgumentParser.parseArguments` and
//! what it calls (`TaggedArgumentParser`, `NamedArgumentDefinition`, `PositionalArgumentDefinition`),
//! and from `joptsimple`, which tells options from their values. What each tool declares is read
//! off the parser itself (`CommandLineDeclarationsDump`), and real Picard's answers to two hundred
//! lines are the golden this is held to (`CommandLineWordsDump`).

use std::collections::HashMap;

use crate::argument_check::{constructed, rows, unescape, Given, Parsed, Stop};
use crate::command_line::normalize_file;
use jmath::to_string::double_to_string;

/// One argument of a tool, from its `named` row.
struct Named {
    /// jopt-simple's name for it: its names, sorted, joined with a slash.
    option: &'static str,
    short: &'static str,
    annotated: &'static str,
    long: &'static str,
    /// The field's name, upper-cased: the legacy parser's name of it, which the binaries read.
    legacy: &'static str,
    flag: bool,
    collection: bool,
    primitive: bool,
    optional: bool,
    class: &'static str,
    /// An enum's constants, comma-separated; empty for any other class.
    constants: &'static str,
    min: f64,
    max: f64,
    /// `getOptionsAsDisplayString()`, escaped.
    allowed: &'static str,
}

type Tags = HashMap<String, (String, String)>;

fn plain(message: String) -> Stop {
    Stop::Refused("CommandLineException", message)
}

fn illegal(message: String) -> Stop {
    Stop::Refused(
        "CommandLineException$BadArgumentValue",
        format!("Illegal argument value: {message}"),
    )
}

/// `tool`'s arguments in the order the parser sets them, which is the order it refuses them in.
fn arguments(tool: &str) -> Vec<Named> {
    let number = |text: &str| text.parse().expect("a bound");
    let options = rows("option", tool);
    let constants = |name: &str| options.iter().find(|o| o[2] == name).map_or("", |o| o[6]);
    rows("named", tool)
        .into_iter()
        .map(|f| Named {
            option: f[2],
            short: f[3],
            annotated: f[4],
            long: f[5],
            legacy: f[6],
            flag: f[7] == "true",
            collection: f[8] == "true",
            primitive: f[9] == "true",
            optional: f[10] == "true",
            class: f[11],
            constants: constants(f[6]),
            min: number(f[12]),
            max: number(f[13]),
            allowed: f[14],
        })
        .collect()
}

/// `parseArguments`, up to the checks [`validate`] makes. What the parser logs on its way goes to
/// `log`, whether it stops or not.
pub fn read(tool: &str, words: &[String], log: &mut String) -> Result<Parsed, Stop> {
    let named = arguments(tool);
    let at = |legacy: &str| {
        let found = named.iter().position(|n| n.legacy == legacy);
        found.expect("every tool has Barclay's own arguments")
    };
    let [help, hidden, version, files] =
        ["HELP", "SHOW_HIDDEN", "VERSION", "ARGUMENTS_FILE"].map(at);
    let mut words = words.to_vec();
    let mut loaded: Vec<String> = Vec::new();
    // An arguments file's words go in front of the line, which is then read again.
    let (set, positional, tags) = loop {
        let mut tags = Tags::new();
        let (set, positional) = split(untag(&words, &mut tags)?, &named)?;
        // `isSpecialFlagSet`.
        let flag = |at: usize| match set[at].as_deref() {
            None => Ok(false),
            Some([]) => Ok(true),
            Some([value]) => Ok(value != "false"),
            Some(_) => Err(Stop::Thrown(format!(
                "joptsimple.MultipleArgumentsForOptionException: Found multiple arguments for \
                 option {}, but you asked for only one",
                named[at].option
            ))),
        };
        if flag(help)? {
            return Err(Stop::Help {
                hidden: flag(hidden)?,
            });
        }
        if flag(version)? {
            return Err(Stop::Version);
        }
        let mut found = Vec::new();
        for file in set[files].iter().flatten() {
            if !loaded.contains(file) {
                found.extend(arguments_file(file)?);
                loaded.push(file.clone());
            }
        }
        if found.is_empty() {
            break (set, positional, tags);
        }
        found.append(&mut words);
        words = found;
    };
    let mut parsed = Parsed::default();
    for (argument, typed) in named.iter().zip(set) {
        if let Some(typed) = typed {
            parsed.given.push(argument.set(typed, &tags, log)?);
        }
    }
    if positional.is_empty() {
        return Ok(parsed);
    }
    let Some(most) = rows("positional", tool).first().map(|f| f[3]) else {
        return Err(illegal(format!(
            "Positional arguments were provided ',{}}}' but no positional argument is defined for \
             this tool.",
            positional.join("{")
        )));
    };
    let mut values = Vec::new();
    for word in &positional {
        match list_file(word, log)? {
            Some(lines) => {
                values.extend(lines);
                parsed.positional_typed = Some(positional.clone());
            }
            None => values.push(word.clone()),
        }
    }
    // Only CompareSAMs takes any, and as a `File`.
    parsed.positional = values.iter().map(|v| normalize_file(v)).collect();
    if parsed.positional.len() > most.parse().expect("a count") {
        return Err(plain(format!(
            "No more than {most} positional arguments may be specified."
        )));
    }
    Ok(parsed)
}

/// Whether jopt-simple would take `word` for an option.
fn is_option(word: &str) -> bool {
    word.starts_with('-') && word != "-"
}

/// `TaggedArgumentParser.preprocessTaggedOptions`: `--NAME:tag value` becomes `--NAME key`, `key`
/// standing for the value and its tag. Every word is looked at, the ones after `--` too.
fn untag(words: &[String], tags: &mut Tags) -> Result<Vec<String>, Stop> {
    let mut out = Vec::with_capacity(words.len());
    let mut words = words.iter();
    while let Some(word) = words.next() {
        if !is_option(word) {
            out.push(word.clone());
            continue;
        }
        let (dashes, option) = word.split_at(1 + usize::from(word.starts_with("--")));
        let (name, tag) = match option.split_once(':') {
            Some((name, tag)) => (name, Some(tag)),
            None => (option, None),
        };
        if name.contains('=') {
            return Err(plain(format!(
                "Can't parse option name containing an embedded '=' ({name})"
            )));
        }
        let Some(tag) = tag else {
            out.push(word.clone());
            continue;
        };
        let refused = |why: &str| Err(plain(format!("{why} tagged argument: {option}")));
        let Some(value) = words.next() else {
            return refused("No argument value found for");
        };
        if name.is_empty() {
            return refused("Zero length argument name found in");
        }
        if tag.is_empty() {
            return refused("Zero length tag name found in");
        }
        if is_option(value) {
            return refused("No argument value found for");
        }
        let key = format!("{option}:{value}");
        let tagged = (tag.to_string(), value.clone());
        if tags.insert(key.clone(), tagged).is_some() {
            return Err(illegal(format!(
                "The argument value: \"{option} {value}\" was duplicated on the command line"
            )));
        }
        out.extend([format!("{dashes}{name}"), key]);
    }
    Ok(out)
}

/// `StrictBooleanConverter`.
fn strict_boolean(word: &str) -> Option<&'static str> {
    match word.to_ascii_lowercase().as_str() {
        "true" | "t" => Some("true"),
        "false" | "f" => Some("false"),
        _ => None,
    }
}

/// For each argument the words typed after it, `None` for one that was not named.
type Typed = Vec<Option<Vec<String>>>;

/// jopt-simple's `OptionParser.parse`: what was typed for each argument, and the words left over.
fn split(words: Vec<String>, named: &[Named]) -> Result<(Typed, Vec<String>), Stop> {
    let mut set: Typed = vec![None; named.len()];
    let mut positional = Vec::new();
    let mut words = words.into_iter().peekable();
    while let Some(word) = words.next() {
        if word == "--" {
            positional.extend(words);
            break;
        }
        if !is_option(&word) {
            positional.push(word);
            continue;
        }
        // Unknown, a long option is shown without its dashes and a short one as it was typed.
        let long = word.strip_prefix("--");
        let name = long.unwrap_or(&word[1..]);
        let found = |n: &Named| n.long == name || (!n.short.is_empty() && n.short == name);
        let Some(at) = named.iter().position(found) else {
            let shown = long.unwrap_or(&word);
            return Err(plain(format!("{shown} is not a recognized option")));
        };
        let values = set[at].get_or_insert_with(Vec::new);
        if named[at].flag {
            // A flag takes the next word only when it is a boolean.
            let next = words.next_if(|next| strict_boolean(next).is_some());
            values.extend(next.and_then(|w| strict_boolean(&w)).map(str::to_string));
        } else if let Some(next) = words.next() {
            values.push(next);
        } else {
            return Err(plain(format!(
                "Option {} requires an argument",
                named[at].option
            )));
        }
    }
    Ok((set, positional))
}

impl Named {
    /// `getArgumentAliasDisplayString`.
    fn shown(&self) -> String {
        match self.short {
            "" => self.long.to_string(),
            short => format!("{short}/{}", self.long),
        }
    }

    /// `setArgumentValues`: the values `typed` gives the argument.
    fn set(&self, typed: Vec<String>, tags: &Tags, log: &mut String) -> Result<Given, Stop> {
        let mut given = Given::new(self.legacy);
        let untagged = |word: &str| match tags.get(word) {
            Some((tag, value)) => (Some(tag.clone()), value.clone()),
            None => (None, word.to_string()),
        };
        if !self.collection {
            if typed.len() > 1 {
                return Err(illegal(format!(
                    "Argument '{}' cannot be specified more than once.",
                    self.shown()
                )));
            }
            given.values.push(match typed.first().map(String::as_str) {
                None => "true".to_string(),
                Some("null") if self.primitive => {
                    return Err(illegal(format!(
                        "Argument '{}' is not a nullable argument type.",
                        self.shown()
                    )));
                }
                Some("null") => self.in_range("null".to_string())?,
                Some(word) => {
                    let (tag, text) = untagged(word);
                    self.value(tag.as_deref(), &text)?
                }
            });
            return Ok(given);
        }
        for (at, word) in typed.iter().enumerate() {
            if word == "null" {
                if at > 0 {
                    log.push_str(&format!(
                        "00:00:00.000 WARN  NamedArgumentDefinition - A \"null\" value was \
                         detected for an option after values for that option were already set. \
                         Clobbering previously set values for this option: {}.\n",
                        self.shown()
                    ));
                }
                if !self.optional {
                    return Err(plain(format!(
                        "Non \"null\" value must be provided for '{}'",
                        self.shown()
                    )));
                }
                given.values.push(word.clone());
                continue;
            }
            let (tag, text) = untagged(word);
            // shortcut: a line `null` in a list file empties the collection here, where Barclay
            // makes a value of it; keep it apart from the word if a list ever holds one.
            let values = match list_file(&text, log)? {
                Some(lines) => {
                    given.typed = Some(typed.clone());
                    lines
                }
                None => vec![text],
            };
            for value in &values {
                given.values.push(self.value(tag.as_deref(), value)?);
            }
        }
        Ok(given)
    }

    /// `getValuePopulatedWithTags`, then `checkArgumentRange`: `text` as its class prints it.
    fn value(&self, tag: Option<&str>, text: &str) -> Result<String, Stop> {
        let Some(value) = constructed(self.class, self.constants, text) else {
            let why = if self.constants.is_empty() {
                format!(
                    "Failure constructing '{}' from the string '{text}'.",
                    self.class
                )
            } else {
                format!(
                    "'{text}' is not a valid value for {}. Allowed values are {}",
                    self.class,
                    unescape(self.allowed)
                )
            };
            return Err(Stop::Refused(
                "CommandLineException$BadArgumentValue",
                format!("Argument {} has a bad value: {text}. {why}", self.long),
            ));
        };
        match tag {
            Some(tag) => Err(plain(format!(
                "The argument: \"{}/{}\" does not accept tags: \"{tag}\"",
                self.short, self.annotated
            ))),
            None => self.in_range(value),
        }
    }

    /// `checkArgumentRange`: `null` is out of any range, and NaN out of none.
    fn in_range(&self, value: String) -> Result<String, Stop> {
        let (low, high) = (self.min, self.max);
        if low.is_infinite() && high.is_infinite() {
            return Ok(value);
        }
        if !value.parse::<f64>().map_or(true, |v| v < low || v > high) {
            return Ok(value);
        }
        let bound = |bound: f64| {
            if self.class == "Integer" && value != "null" {
                format!("{bound:.0}")
            } else {
                double_to_string(bound)
            }
        };
        let why = if high.is_infinite() {
            format!("minimum allowed value {}", bound(low))
        } else if low.is_infinite() {
            format!("maximum allowed value {}", bound(high))
        } else {
            format!("allowed range [{}, {}].", bound(low), bound(high))
        };
        Err(Stop::Refused(
            "CommandLineException$OutOfRangeArgumentValue",
            format!("Argument {} has a bad value: {value}. {why}", self.long),
        ))
    }
}

/// `expandFromExpansionFile`: the lines of a `.list` or `.args` file, `None` for any other word.
fn list_file(word: &str, log: &mut String) -> Result<Option<Vec<String>>, Stop> {
    if !word.ends_with(".list") && !word.ends_with(".args") {
        return Ok(None);
    }
    let Ok(text) = std::fs::read(word) else {
        return Err(plain(format!("I/O error loading list file:{word}")));
    };
    let lines: Vec<String> = java_lines(&String::from_utf8_lossy(&text))
        .into_iter()
        .map(java_trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(str::to_string)
        .collect();
    if let Some(line) = lines.iter().find(|line| line.starts_with('@')) {
        log.push_str(&format!(
            "WARNING: the file {word} has a file extension that causes it to be expanded by the \
             argument parser into multiple argument values , but contains lines with leading '@' \
             characters that may indicate this was unintentional ([{line}]).\n"
        ));
    }
    Ok(Some(lines))
}

/// `loadArgumentsFile`: the words of its lines, split on blanks; nothing quotes one.
fn arguments_file(path: &str) -> Result<Vec<String>, Stop> {
    let Ok(text) = std::fs::read(path) else {
        return Err(plain(format!("I/O error loading arguments file:{path}")));
    };
    // `Character.isWhitespace`: no space that forbids a break is one, and four controls are.
    let blank = |c: char| {
        matches!(c, '\u{1c}'..='\u{1f}')
            || (c.is_whitespace() && !matches!(c, '\u{85}' | '\u{a0}' | '\u{2007}' | '\u{202f}'))
    };
    Ok(java_lines(&String::from_utf8_lossy(&text))
        .into_iter()
        .filter(|line| !line.starts_with('#'))
        .flat_map(|line| line.split(blank).filter(|word| !word.is_empty()))
        .map(str::to_string)
        .collect())
}

/// The lines `BufferedReader.readLine` gives of a text: `\n`, `\r` and `\r\n` each end one.
pub fn java_lines(text: &str) -> Vec<&str> {
    let mut lines = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let end = rest.find(['\n', '\r']).unwrap_or(rest.len());
        lines.push(&rest[..end]);
        let ended = &rest[end..];
        let ending = if ended.starts_with("\r\n") { 2 } else { 1 };
        rest = ended.get(ending..).unwrap_or("");
    }
    lines
}

/// `String.trim()`: every character up to the space goes, at both ends.
pub(crate) fn java_trim(text: &str) -> &str {
    text.trim_matches(|c| c <= ' ')
}

/// `validateArgumentValues`: per argument in the parser's order, one given together with a mutex
/// partner, then a required one not given (a collection: left empty) with none of its partners
/// given; then the count of positional words.
pub fn validate(tool: &str, parsed: &Parsed) -> Result<(), Stop> {
    let missing = |name: &str, why: String| {
        Err(Stop::Refused(
            "CommandLineException$MissingArgument",
            format!("Argument {name} was missing: {why}"),
        ))
    };
    for f in rows("validate", tool) {
        let (name, collection, optional, starts_empty) =
            (f[2], f[3] == "true", f[4] == "true", f[5] == "true");
        let mutex: Vec<&str> = f[6].split(',').filter(|m| !m.is_empty()).collect();
        let provided: Vec<&str> = mutex
            .iter()
            .copied()
            .filter(|m| parsed.get(m).is_some())
            .collect();
        let given = parsed.get(name);
        if given.is_some() && !provided.is_empty() {
            return Err(plain(format!(
                "Argument '{name}' cannot be used in conjunction with argument(s) {}",
                provided.join(" ")
            )));
        }
        let is_missing = match given {
            // An unset required scalar is missing even with a default: `ViewSam --INPUT x`
            // refuses ALIGNMENT_STATUS.
            None => !collection || starts_empty,
            Some(given) => collection && given.held(usize::from(!starts_empty)) == 0,
        };
        if optional || !is_missing || !provided.is_empty() {
            continue;
        }
        return missing(
            name,
            if mutex.is_empty() {
                format!("Argument '{name}' is required")
            } else {
                format!(
                    "Argument '{name}' is required unless one of {{[{}]}} are provided",
                    mutex.join(", ")
                )
            },
        );
    }
    match rows("positional", tool).first().map(|f| f[2]) {
        Some(least) if parsed.positional.len() < least.parse().expect("a count") => missing(
            "Positional Argument",
            format!("At least {least} positional arguments must be specified."),
        ),
        _ => Ok(()),
    }
}
