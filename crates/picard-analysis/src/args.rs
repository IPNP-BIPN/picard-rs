//! The `NAME=value` words a tool reads, under the rules Picard's legacy parser applies to them.
//!
//! A command line written `NAME=value` goes through Barclay's `LegacyCommandLineArgumentParser`,
//! which builds each value with the option type's `String` constructor. One written in Picard's
//! new syntax, `--INPUT x` or `-I x`, goes through Barclay's own parser; [`raw`] rewrites its words
//! as `NAME=value`, so both syntaxes reach a tool as the same words. These helpers are the ones
//! every binary shares, so one rule holds for every tool.

static TOOL: std::sync::OnceLock<String> = std::sync::OnceLock::new();

/// The tool whose names [`process`] resolves, set by `argument_check::check`.
pub fn set_tool(tool: &str) {
    let _ = TOOL.set(tool.to_string());
}

/// The process's arguments as a binary reads them: each `NAME=value` word under the full name
/// Picard's legacy parser resolves NAME to, in any case and short or full, so a tool that asks for
/// `PROBABILITY=` reads `P=0.5`, and one that asks for `INPUT=` reads `input=x`. A word the tool
/// does not declare, or a Barclay `-` word, is left as it is. A `NAME=` with nothing after the `=`
/// takes the next word as its value, as the legacy parser does. The first word is the program.
pub fn process() -> Vec<String> {
    let Some(tool) = TOOL.get() else {
        return std::env::args().collect();
    };
    joined(raw())
        .into_iter()
        .enumerate()
        .map(|(i, word)| if i == 0 { word } else { canonical(tool, &word) })
        .collect()
}

/// The process's arguments, the first word the program, with any new-syntax words written as
/// `NAME=value` ([`from_barclay`]). A legacy command line is returned as it was typed.
pub fn raw() -> Vec<String> {
    let mut words: Vec<String> = std::env::args().collect();
    if let Some(tool) = TOOL.get() {
        let rest = from_barclay(tool, &words[1.min(words.len())..]);
        words.truncate(1);
        words.extend(rest);
    }
    words
}

/// Barclay's arguments are help, not options, and every tool has them.
const BARCLAY_COMMON: [&str; 5] = ["h", "help", "version", "showHidden", "arguments_file"];

/// `--NAME value`, `-SHORT value` and `--NAME=value` words as `NAME=value` and `SHORT=value`, for
/// the names `tool` declares. A `Boolean` option takes the next word only when it is one of
/// Barclay's `true`, `t`, `false` and `f`, in any case; alone it is true, as a flag is. A word that is not a declared
/// option (`-h`, a name the tool lacks) is left as it is, for `argument_check` to answer.
pub fn from_barclay(tool: &str, words: &[String]) -> Vec<String> {
    let mut out = Vec::with_capacity(words.len());
    let mut words = words.iter().peekable();
    while let Some(word) = words.next() {
        let (name, attached) = match word.trim_start_matches('-').split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (word.trim_start_matches('-'), None),
        };
        let name = crate::argument_check::legacy_name(tool, name);
        let full = (word.starts_with('-') && !name.is_empty())
            .then_some(name)
            .filter(|name| !BARCLAY_COMMON.contains(name))
            .and_then(|name| crate::argument_check::full_name(tool, &name.to_uppercase()));
        let Some(full) = full else {
            out.push(word.clone());
            continue;
        };
        // jopt-simple, under Barclay, reads `--NAME=value` as `--NAME value`.
        if let Some(value) = attached {
            out.push(format!("{name}={value}"));
            continue;
        }
        let value = if crate::argument_check::is_boolean(tool, full) {
            let typed = words.next_if(|next| strict_boolean(next).is_some());
            let value = typed.and_then(|word| strict_boolean(word)).unwrap_or(true);
            Some(value.to_string())
        } else {
            words.next().cloned()
        };
        match value {
            Some(value) => out.push(format!("{name}={value}")),
            None => out.push(word.clone()),
        }
    }
    out
}

/// Barclay's `StrictBooleanConverter`.
fn strict_boolean(word: &str) -> Option<bool> {
    match word.to_ascii_lowercase().as_str() {
        "true" | "t" => Some(true),
        "false" | "f" => Some(false),
        _ => None,
    }
}

/// Each `NAME=` word, after the program, joined with the word after it: `I= x.bam` is `I=x.bam`.
fn joined(raw: Vec<String>) -> Vec<String> {
    let mut words = Vec::with_capacity(raw.len());
    let mut raw = raw.into_iter();
    words.extend(raw.next());
    while let Some(word) = raw.next() {
        let open =
            !word.starts_with('-') && word.split_once('=').is_some_and(|(_, v)| v.is_empty());
        match if open { raw.next() } else { None } {
            Some(value) => words.push(word + &value),
            None => words.push(word),
        }
    }
    words
}

/// One word under its full name, when `tool` declares the name it starts with.
fn canonical(tool: &str, word: &str) -> String {
    if word.starts_with('-') {
        return word.to_string();
    }
    match word.split_once('=') {
        Some((name, value)) => match crate::argument_check::full_name(tool, &name.to_uppercase()) {
            Some(full) => format!("{full}={value}"),
            None => word.to_string(),
        },
        None => word.to_string(),
    }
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

    #[test]
    fn a_short_or_lower_case_name_reads_as_the_full_one() {
        assert_eq!(canonical("DownsampleSam", "P=0.5"), "PROBABILITY=0.5");
        assert_eq!(
            canonical("DownsampleSam", "probability=0.5"),
            "PROBABILITY=0.5"
        );
        assert_eq!(canonical("DownsampleSam", "I=a=b.bam"), "INPUT=a=b.bam");
        assert_eq!(
            canonical("DownsampleSam", "NOT_AN_OPTION=1"),
            "NOT_AN_OPTION=1"
        );
        assert_eq!(canonical("DownsampleSam", "--P"), "--P");
    }

    fn words(line: &str) -> Vec<String> {
        line.split(' ').map(str::to_string).collect()
    }

    #[test]
    fn the_new_syntax_reads_as_name_value() {
        assert_eq!(
            from_barclay(
                "SortSam",
                &words(
                    "--INPUT in.bam -O out.bam --SORT_ORDER coordinate --CREATE_INDEX -R ref.fa"
                )
            ),
            words("INPUT=in.bam O=out.bam SORT_ORDER=coordinate CREATE_INDEX=true R=ref.fa")
        );
        assert_eq!(
            from_barclay("SortSam", &words("--CREATE_INDEX false --QUIET TRUE -I x")),
            words("CREATE_INDEX=false QUIET=true I=x")
        );
        // Barclay's own names, read as the ones the binaries ask for.
        assert_eq!(
            from_barclay(
                "CollectQualityYieldMetricsFlow",
                &words("--flow-ignore-t0-tag T --flow-fill-empty-bins-value 0.5")
            ),
            words("IGNORET0TAG=true FILLINGVALUE=0.5")
        );
        assert_eq!(
            from_barclay("CollectInsertSizeMetrics", &words("--Histogram_FILE h.pdf")),
            words("HISTOGRAM_FILE=h.pdf")
        );
        // An attached value is read as a separate one is.
        assert_eq!(
            from_barclay(
                "SortSam",
                &words("--INPUT=x -SO=coordinate --CREATE_INDEX=false")
            ),
            words("INPUT=x SO=coordinate CREATE_INDEX=false")
        );
        // Help and an undeclared name are left for argument_check to answer.
        assert_eq!(
            from_barclay("SortSam", &words("-h --NOPE 1 --NOPE=2")),
            words("-h --NOPE 1 --NOPE=2")
        );
        // A legacy line is untouched.
        assert_eq!(
            from_barclay("SortSam", &words("I=in.bam O=out.bam")),
            words("I=in.bam O=out.bam")
        );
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
    fn an_empty_value_takes_the_next_word() {
        assert_eq!(
            joined(words("tool I= in.bam O=x.bam -X= y A=")),
            words("tool I=in.bam O=x.bam -X= y A=")
        );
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
