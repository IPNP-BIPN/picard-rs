//! The words a tool reads of its command line, whichever syntax it was typed in.
//!
//! [`crate::argument_check::check`] reads the process's command line with the parser Picard would
//! give it to, and leaves here what the line sets: a `NAME=value` word for each value, under the
//! option's full name and as the value's Java class prints it. The helpers below are the ones every
//! binary reads those words with, so one rule holds for every tool.

use std::sync::OnceLock;

/// A command line, as the parser that read it leaves it.
pub struct Line {
    /// The options set, as `NAME=value`, then the positional words.
    pub words: Vec<String>,
    /// How many of the words are positional.
    pub positional: usize,
    /// Whether Barclay's own parser read the line, and not its legacy one.
    pub barclay: bool,
    /// The parser's `getCommandLine()`, for a tool that records it.
    pub recorded: Option<String>,
}

static LINE: OnceLock<Line> = OnceLock::new();

/// Keeps the process's command line, once.
pub fn set(line: Line) {
    let _ = LINE.set(line);
}

/// The process's command line, once [`crate::argument_check::check`] has read it.
pub fn line() -> Option<&'static Line> {
    LINE.get()
}

/// The program, then the words of its command line; as they were typed when nothing has read them.
pub fn process() -> Vec<String> {
    let mut words: Vec<String> = std::env::args().collect();
    if let Some(line) = line() {
        words.truncate(1);
        words.extend(line.words.iter().cloned());
    }
    words
}

/// The words that are no option's.
pub fn positional() -> Vec<String> {
    line().map_or(Vec::new(), |line| {
        line.words[line.words.len() - line.positional..].to_vec()
    })
}

/// The value of the first word that starts with `key`, which carries its `=` (`"INPUT="`).
/// `null` is no value, as Barclay sets the field to `null`.
pub fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter()
        .find_map(|a| a.strip_prefix(key))
        .filter(|v| *v != "null")
        .map(str::to_string)
}

/// A `Boolean` option's value as `new Boolean(value)` builds it, which is what the legacy parser's
/// `constructFromString` calls: `true` in any case is true, and every other word is false, without
/// an error. `CREATE_INDEX=TRUE` is an index, as it is in Picard.
pub fn is_true(value: &str) -> bool {
    value.eq_ignore_ascii_case("true")
}

/// Every value of a list option without a default, in command-line order, under its long and
/// short names (`"INPUT="` and `"I="`). `null` empties the list, as Barclay clears it.
pub fn all(args: &[String], long: &str, short: &str) -> Vec<String> {
    let mut values = Vec::new();
    for value in args
        .iter()
        .filter_map(|a| a.strip_prefix(long).or_else(|| a.strip_prefix(short)))
    {
        if value == "null" {
            values.clear();
        } else {
            values.push(value.to_string());
        }
    }
    values
}

/// The files a tool reads from `INPUT` (or `I`), a list in Picard, at least one of them.
pub fn inputs(args: &[String]) -> Result<Vec<String>, String> {
    let inputs = all(args, "INPUT=", "I=");
    if inputs.is_empty() {
        return Err("INPUT= is required".to_string());
    }
    Ok(inputs)
}

/// A `boolean` option: `default` when the word is absent or `null`, else [`is_true`] of it.
pub fn flag(args: &[String], key: &str, default: bool) -> bool {
    arg(args, key).map_or(default, |value| is_true(&value))
}

/// Every value of `key`, in command-line order, `null` included.
pub fn every(args: &[String], key: &str) -> Vec<String> {
    args.iter()
        .filter_map(|a| a.strip_prefix(key).map(str::to_string))
        .collect()
}

/// Every value of a list option under any of `keys`, in command-line order; `null` empties the
/// list, as Barclay clears it.
pub fn collection(args: &[String], keys: &[&str]) -> Vec<String> {
    let mut values = Vec::new();
    for a in args {
        if let Some(value) = keys.iter().find_map(|key| a.strip_prefix(key)) {
            if value == "null" {
                values.clear();
            } else {
                values.push(value.to_string());
            }
        }
    }
    values
}

#[cfg(test)]
mod tests {
    use super::*;

    fn words(line: &str) -> Vec<String> {
        line.split(' ').map(str::to_string).collect()
    }

    #[test]
    fn a_boolean_is_true_in_any_case_and_false_otherwise() {
        assert!(is_true("true"));
        assert!(is_true("TRUE"));
        assert!(is_true("True"));
        assert!(!is_true("false"));
        assert!(!is_true("T"));
        assert!(!is_true("yes"));
        assert!(!is_true(""));
    }

    #[test]
    fn the_first_word_wins() {
        let args = words("tool CREATE_INDEX=true CREATE_INDEX=false");
        assert_eq!(arg(&args, "CREATE_INDEX=").as_deref(), Some("true"));
        assert_eq!(arg(&args, "OUTPUT="), None);
    }

    #[test]
    fn null_is_no_value() {
        let args = words("tool R=null I=a.bam I=null I=b.bam");
        assert_eq!(arg(&args, "R="), None);
        assert_eq!(all(&args, "INPUT=", "I="), vec!["b.bam".to_string()]);
    }

    #[test]
    fn every_input_is_read_in_order() {
        assert_eq!(
            inputs(&words("tool I=a.bam")),
            Ok(vec!["a.bam".to_string()])
        );
        assert_eq!(
            inputs(&words("tool I=a.bam INPUT=b.bam")),
            Ok(vec!["a.bam".to_string(), "b.bam".to_string()])
        );
        assert!(inputs(&words("tool O=x.bam")).is_err());
    }
}
