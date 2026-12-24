//! The lines a Picard tool writes about its own run: the command line, `Started on:`, and `@PG`.
//!
//! `CommandLineProgram.instanceMain` builds two default headers right after parsing,
//! `new StringHeader(commandLine)` and `new StringHeader("Started on: " + startDate)`, and
//! `getMetricsFile()` puts both at the head of every metrics file the tool writes. The tools that
//! stamp their provenance into a SAM header (`getPGRecord`, `getChainedPgIds`) put the same
//! command line in the record's `CL`.
//!
//! # Which command line
//!
//! `getCommandLine()` of the parser that read it ([`recorded`]). Both write the tool's simple name,
//! then every positional value, then every option that was SET, in declaration order rather than the
//! order typed and by its long name whatever name was typed, then every option left unset whose
//! default is not `null`, in the same order; an empty collection's default string is `null`, so an
//! empty list is left out. `LegacyCommandLineArgumentParser` writes ` NAME=<the field's value>`, a
//! collection as a Java list, `[a, b]`, and three spaces between the set and the unset. Barclay's own
//! parser writes `--NAME value`, a collection as one pair per element.
//!
//! The field's value is what the type's `String` constructor made of what was typed, printed with
//! `toString()`, so `0.250` comes back `0.25`, `+0042` comes back `42`, `TRUE` comes back `true`
//! and `dir//x/` comes back `dir/x`. A value of `null` empties a collection; and both parsers ADD
//! to the collection the field already holds, so a typed value lands after the default elements
//! rather than replacing them.
//!
//! What the parser declares, in which order and with which default, is data read off the parser
//! itself by `tools/headerlines-conformance/HeaderLinesDump.java`: see `tool_options`.

use crate::argument_check::{rows, Given, Parsed};
use crate::tool_options::{OptionDecl, Order, ToolOptions, TOOLS};

/// The jar's implementation version, which is what the legacy parser's `getVersion()` returns.
pub const PICARD_VERSION: &str = "3.5.0";

/// `CommandLineProgram.getVersion()`: Barclay's parser puts `Version:` before the jar's version.
pub fn version() -> String {
    let legacy = crate::args::line().is_some_and(|line| !line.barclay);
    let prefix = if legacy { "" } else { "Version:" };
    format!("{prefix}{PICARD_VERSION}")
}

/// The declarations of one tool, by its simple name.
pub fn tool_options(tool: &str) -> Option<&'static ToolOptions> {
    TOOLS.iter().find(|t| t.name == tool)
}

/// `java.io.UnixFileSystem.normalize`: repeated slashes collapse and a trailing one goes, except
/// for the root itself.
pub(crate) fn normalize_file(path: &str) -> String {
    let mut out = String::with_capacity(path.len());
    let mut previous_slash = false;
    for c in path.chars() {
        if c == '/' {
            if previous_slash {
                continue;
            }
            previous_slash = true;
        } else {
            previous_slash = false;
        }
        out.push(c);
    }
    if out.len() > 1 && out.ends_with('/') {
        out.pop();
    }
    out
}

/// `Integer.parseInt`'s grammar: an optional sign and decimal digits.
pub(crate) fn java_integer(text: &str) -> Option<i64> {
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.strip_prefix('+').unwrap_or(text).parse().ok()
}

/// `Double.valueOf`, close enough for the values a command line carries: Rust's grammar plus
/// Java's trailing type suffix and its spelling of the two specials.
pub(crate) fn java_double(text: &str) -> Option<f64> {
    let trimmed = text.trim();
    let body = trimmed
        .strip_suffix(['d', 'D', 'f', 'F'])
        .filter(|b| !b.is_empty() && !b.ends_with(|c: char| c.is_ascii_alphabetic()))
        .unwrap_or(trimmed);
    match body.strip_prefix(['+', '-']).unwrap_or(body) {
        "Infinity" | "NaN" => {
            let value = if body.ends_with("NaN") {
                f64::NAN
            } else {
                f64::INFINITY
            };
            Some(if body.starts_with('-') { -value } else { value })
        }
        rest if rest
            .chars()
            .any(|c| c.is_ascii_alphabetic() && c != 'e' && c != 'E') =>
        {
            None
        }
        _ => body.parse().ok(),
    }
}

/// A collection's elements in the order its class iterates them.
fn ordered(order: Order, constants: &[&str], list: &[String]) -> Vec<String> {
    match order {
        Order::Enum => {
            let mut sorted = list.to_vec();
            sorted.sort_by_key(|c| constants.iter().position(|k| k == c).unwrap_or(usize::MAX));
            sorted
        }
        Order::List | Order::Linked => list.to_vec(),
        Order::Tree => {
            let mut sorted = list.to_vec();
            sorted.sort();
            sorted
        }
        Order::Hash => {
            let keyed = list
                .iter()
                .map(|s| (crate::java_hash_map::string_hash_code(s), s.clone()))
                .collect();
            crate::barcode_extractor::hash_set_order(keyed, 16)
        }
    }
}

/// A non-empty collection's default string back into its elements: `AbstractCollection.toString`
/// is `[` + the elements joined with `, ` + `]`.
fn default_elements(default: &str) -> Vec<String> {
    match default.strip_prefix('[').and_then(|d| d.strip_suffix(']')) {
        Some("") => Vec::new(),
        Some(inner) => inner.split(", ").map(str::to_string).collect(),
        None => Vec::new(),
    }
}

/// What a set collection holds: what its field starts with, then what the line adds.
fn held(option: &OptionDecl, given: &Given) -> Vec<String> {
    let mut list = default_elements(option.default);
    for value in &given.values {
        if value == "null" {
            list.clear();
        } else if option.order == Order::List || !list.contains(value) {
            list.push(value.clone());
        }
    }
    ordered(option.order, option.constants, &list)
}

/// What an unset option holds, `None` for one the line leaves out.
fn default_value(options: &ToolOptions, option: &OptionDecl) -> Option<String> {
    let set = || jvm_default(options.name, option.name);
    (option.default != "null").then(|| set().unwrap_or_else(|| option.default.to_string()))
}

/// `getCommandLine()` of the parser that made `parsed` of a line: Barclay's own, or the legacy one.
pub fn recorded(options: &ToolOptions, parsed: &Parsed, barclay: bool) -> String {
    if barclay {
        barclay_line(options, parsed)
    } else {
        legacy_line(options, parsed)
    }
}

fn legacy_line(options: &ToolOptions, parsed: &Parsed) -> String {
    let mut line = String::from(options.name);
    // Each options file is noted as it is opened, before anything else is known.
    for file in &parsed.options_files {
        line.push_str(&format!(" OPTIONS_FILE={file}"));
    }
    for value in &parsed.positional {
        line.push_str(&format!(" {value}"));
    }
    for option in options.options {
        if let Some(given) = parsed.get(option.name) {
            let value = if option.collection {
                format!("[{}]", held(option, given).join(", "))
            } else {
                given.values.concat()
            };
            line.push_str(&format!(" {}={value}", option.name));
        }
    }
    line.push_str("   ");
    for option in options.options {
        if parsed.get(option.name).is_none() {
            if let Some(default) = default_value(options, option) {
                line.push_str(&format!(" {}={default}", option.name));
            }
        }
    }
    line
}

/// Barclay's own arguments, by their field's name and their own, in the order the parser declares
/// them: after `CommandLineProgram`'s, but for the flags that name the JDK.
const SPECIAL: [(&str, &str); 4] = [
    ("HELP", "help"),
    ("VERSION", "version"),
    ("ARGUMENTS_FILE", "arguments_file"),
    ("SHOW_HIDDEN", "showHidden"),
];

/// An option set to `null` prints nothing, and the join still puts a space for it.
fn barclay_line(options: &ToolOptions, parsed: &Parsed) -> String {
    let pairs = |name: &str, values: &[String]| {
        let pairs: Vec<String> = values.iter().map(|v| format!("--{name} {v}")).collect();
        pairs.join(" ")
    };
    let named = rows("named", options.name);
    let (mut set, mut unset) = (Vec::new(), Vec::new());
    for option in options.options {
        if option.name == "USE_JDK_DEFLATER" {
            for (field, name) in SPECIAL {
                match parsed.get(field) {
                    Some(given) => {
                        set.push(pairs(name, given.typed.as_ref().unwrap_or(&given.values)));
                    }
                    None if field == "ARGUMENTS_FILE" => {}
                    None => unset.push(format!("--{name} false")),
                }
            }
        }
        let name = named.iter().find(|f| f[6] == option.name);
        let name = name.map_or(option.name, |f| f[5]);
        match parsed.get(option.name) {
            Some(Given {
                typed: Some(typed), ..
            }) => set.push(pairs(name, typed)),
            Some(given) if option.collection => set.push(pairs(name, &held(option, given))),
            Some(given) if given.values == ["null"] => set.push(String::new()),
            Some(given) => set.push(pairs(name, &given.values)),
            None => {
                if let Some(default) = default_value(options, option) {
                    let elements = if option.collection {
                        default_elements(&default)
                    } else {
                        vec![default]
                    };
                    unset.push(pairs(name, &elements));
                }
            }
        }
    }
    let positional = parsed.positional_typed.as_ref();
    let positional = positional.unwrap_or(&parsed.positional).clone();
    [vec![options.name.to_string()], positional, set, unset]
        .iter()
        .map(|group| group.join(" "))
        .filter(|group| !group.is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}

/// `PairedReadSequence.getSizeInBytes()`: EstimateLibraryComplexity's guess at one pair's footprint,
/// `16 + 4 + 2*4 + 1 + 2*(24 + 8 + NUMBER_BASES_IN_READ) + 2 + 2*(24 + 8) + 8 + 4` with 150 bases.
const PAIRED_READ_SEQUENCE_BYTES: i64 = 471;

/// The `MAX_RECORDS_IN_RAM` default EstimateLibraryComplexity's constructor computes from the heap:
/// `Math.min((int) (maxMemory / sizeInBytes) / 2, Integer.MAX_VALUE - 32)`. The constructor runs
/// before any argument is parsed, so the barcode variant's size never applies.
pub fn library_complexity_records_in_ram(max_memory: i64) -> i64 {
    ((max_memory / PAIRED_READ_SEQUENCE_BYTES) as i32 as i64 / 2).min(i64::from(i32::MAX - 32))
}

/// A default no table can hold, because the reference computes it from its own JVM.
///
/// Every tool's `COMPRESSION_LEVEL` follows a property ([`crate::output::default_level`]).
/// EstimateLibraryComplexity's `MAX_RECORDS_IN_RAM` follows `Runtime.maxMemory()`, taken to be
/// [`default_heap`]; a Picard run with another heap prints another number.
fn jvm_default(tool: &str, option: &str) -> Option<String> {
    match (tool, option) {
        (_, "COMPRESSION_LEVEL") => Some(crate::output::default_level().to_string()),
        ("EstimateLibraryComplexity", "MAX_RECORDS_IN_RAM") => {
            Some(library_complexity_records_in_ram(default_max_memory()?).to_string())
        }
        _ => None,
    }
}

/// The heap HotSpot 17 gives itself without a `-Xmx`: a quarter of the memory, at most what compressed
/// pointers reach above the first 2 GiB, in whole G1 regions and no less than 2 MiB at a time.
fn default_heap(memory: i64) -> i64 {
    const MIB: i64 = 1 << 20;
    let heap = (memory / 4).min(30_688 * MIB);
    let region = ((heap / 2048) as u64).next_power_of_two() as i64;
    let unit = region.clamp(2 * MIB, 32 * MIB);
    (heap + unit - 1) / unit * unit
}

/// `Runtime.maxMemory()` without a `-Xmx`, from physical memory.
pub fn default_max_memory() -> Option<i64> {
    // SAFETY: `sysconf` only reads system configuration.
    let (pages, page_size) = unsafe {
        (
            libc::sysconf(libc::_SC_PHYS_PAGES),
            libc::sysconf(libc::_SC_PAGESIZE),
        )
    };
    if pages <= 0 || page_size <= 0 {
        return None;
    }
    // `c_long` is 64 bits on every target the release builds.
    Some(default_heap(pages * page_size))
}

/// [`default_max_memory`] as a container-aware JVM sees it: a quarter of the cgroup's memory
/// limit when that is lower than physical memory.
pub fn container_max_memory() -> Option<i64> {
    let limit = [
        "/sys/fs/cgroup/memory.max",
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
    ]
    .iter()
    .find_map(|path| {
        std::fs::read_to_string(path)
            .ok()?
            .trim()
            .parse::<i64>()
            .ok()
    });
    match (default_max_memory(), limit) {
        (Some(physical), Some(limit)) => Some(physical.min(limit / 4)),
        (physical, _) => physical,
    }
}

/// The command line of this process, as Picard would record it for `tool`; of an empty line where
/// [`crate::argument_check::check`] has read none.
///
/// A tool picard-rs has no declarations for is a bug in the generated table, and it is reported as
/// one rather than papered over.
pub fn command_line(tool: &str) -> String {
    let recorded = match crate::args::line() {
        Some(line) => line.recorded.clone(),
        None => tool_options(tool).map(|options| recorded(options, &Parsed::default(), true)),
    };
    recorded.unwrap_or_else(|| panic!("no option declarations for {tool} in tool_options"))
}

/// `java.util.Date.toString()`: `EEE MMM dd HH:mm:ss zzz yyyy`, in English whatever the locale, in
/// the default time zone, the zone written as its short name.
pub fn java_date(seconds_since_epoch: i64) -> String {
    const DAYS: [&str; 7] = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"];
    const MONTHS: [&str; 12] = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    let local = local_time(seconds_since_epoch);
    format!(
        "{} {} {:02} {:02}:{:02}:{:02} {} {}",
        DAYS[local.weekday as usize],
        MONTHS[local.month as usize],
        local.day,
        local.hour,
        local.minute,
        local.second,
        local.zone,
        local.year
    )
}

struct LocalTime {
    year: i64,
    month: u32,
    day: u32,
    hour: u32,
    minute: u32,
    second: u32,
    weekday: u32,
    zone: String,
}

/// The C library's `localtime_r`, which reads `TZ` and `/etc/localtime` the way the JVM picks its
/// default zone, and names the zone by its abbreviation (`UTC`, `CEST`, `EST`).
fn local_time(seconds: i64) -> LocalTime {
    // SAFETY: `localtime_r` writes only into the `tm` it is given, and `tm_zone` points at a
    // static string the C library owns, read before anything else can change the zone.
    unsafe {
        let time: libc::time_t = seconds as libc::time_t;
        let mut tm: libc::tm = std::mem::zeroed();
        if libc::localtime_r(&time, &mut tm).is_null() {
            return utc(seconds);
        }
        let zone = if tm.tm_zone.is_null() {
            "UTC".to_string()
        } else {
            std::ffi::CStr::from_ptr(tm.tm_zone)
                .to_string_lossy()
                .into_owned()
        };
        LocalTime {
            year: i64::from(tm.tm_year) + 1900,
            month: tm.tm_mon as u32,
            day: tm.tm_mday as u32,
            hour: tm.tm_hour as u32,
            minute: tm.tm_min as u32,
            second: tm.tm_sec as u32,
            weekday: tm.tm_wday as u32,
            zone,
        }
    }
}

/// `Iso8601Date.toString()`, `yyyy-MM-dd'T'HH:mm:ssZ` in the default zone: the local wall time
/// and its offset from UTC (`+0200`).
pub fn java_iso8601(seconds: i64) -> String {
    // SAFETY: `localtime_r` writes only into the `tm` it is given.
    let (tm, ok) = unsafe {
        let time: libc::time_t = seconds as libc::time_t;
        let mut tm: libc::tm = std::mem::zeroed();
        let ok = !libc::localtime_r(&time, &mut tm).is_null();
        (tm, ok)
    };
    let (local, offset) = if ok {
        (local_time(seconds), tm.tm_gmtoff)
    } else {
        (utc(seconds), 0)
    };
    let sign = if offset < 0 { '-' } else { '+' };
    let offset = offset.abs();
    format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}{sign}{:02}{:02}",
        local.year,
        local.month + 1,
        local.day,
        local.hour,
        local.minute,
        local.second,
        offset / 3600,
        offset % 3600 / 60
    )
}

/// The moment a wall time names in the default zone, as a `SimpleDateFormat` in that zone parses
/// it: `month` is 1-based. A time that a change of the clocks skips or repeats is read as standard
/// time.
pub fn local_epoch(year: i64, month: i64, day: i64, hour: i64, minute: i64, second: i64) -> i64 {
    let wall = ((days_from_civil(year, month, day) * 24 + hour) * 60 + minute) * 60 + second;
    // The moment `mktime` finds, and whether the clock shows the wall time then.
    let found = |daylight: libc::c_int| {
        // SAFETY: `mktime` reads and normalizes only the `tm` it is given.
        unsafe {
            let mut tm: libc::tm = std::mem::zeroed();
            tm.tm_year = (year - 1900) as libc::c_int;
            tm.tm_mon = (month - 1) as libc::c_int;
            tm.tm_mday = day as libc::c_int;
            tm.tm_hour = hour as libc::c_int;
            tm.tm_min = minute as libc::c_int;
            tm.tm_sec = second as libc::c_int;
            tm.tm_isdst = daylight;
            let at = libc::mktime(&mut tm) as i64;
            (at, at + tm.tm_gmtoff == wall)
        }
    };
    match (found(0), found(-1)) {
        ((_, false), (daylight, true)) => daylight,
        ((standard, _), _) => standard,
    }
}

/// Days from 1970-01-01 to a day in UTC. A month past the year's twelve, or a day past the month's,
/// carries, as in a lenient `Calendar`.
pub fn days_from_civil(year: i64, month: i64, day: i64) -> i64 {
    let (year, month) = (
        year + (month - 1).div_euclid(12),
        (month - 1).rem_euclid(12) + 1,
    );
    // Howard Hinnant's algorithm.
    let y = if month <= 2 { year - 1 } else { year };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (month + 9) % 12;
    let doy = (153 * mp + 2) / 5 + day - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// `new Date(String)`, in seconds since the epoch, from what `Date.parse` documents: numbers told
/// apart by what follows them and by what is known already, names of days, months and zones, and
/// anything in parentheses left aside. `None` where it throws.
/// shortcut: a year of two digits is put in the century it documents, from today's year rather than
/// from the year the JVM started in.
pub fn parse_date(text: &str) -> Option<i64> {
    const DAYS: [&str; 7] = [
        "sunday",
        "monday",
        "tuesday",
        "wednesday",
        "thursday",
        "friday",
        "saturday",
    ];
    const MONTHS: [&str; 12] = [
        "january",
        "february",
        "march",
        "april",
        "may",
        "june",
        "july",
        "august",
        "september",
        "october",
        "november",
        "december",
    ];
    // Minutes west of Greenwich.
    const ZONES: [(&str, i64); 11] = [
        ("gmt", 0),
        ("ut", 0),
        ("utc", 0),
        ("est", 300),
        ("edt", 240),
        ("cst", 360),
        ("cdt", 300),
        ("mst", 420),
        ("mdt", 360),
        ("pst", 480),
        ("pdt", 420),
    ];
    let blank = |c: char| c <= ' ' || c == ',';
    let (mut year, mut month, mut day) = (None, None, None);
    let (mut hour, mut minute, mut second) = (None, None, None);
    let mut west = None;
    // The slash, colon or sign just read.
    let mut mark = ' ';
    let mut rest = text;
    while let Some(first) = rest.chars().next() {
        if blank(first) {
            rest = &rest[first.len_utf8()..];
        } else if first == '(' {
            let mut depth = 0;
            let closes = |c: char| {
                depth += i32::from(c == '(') - i32::from(c == ')');
                depth == 0
            };
            rest = rest.split_once(closes).map_or("", |(_, after)| after);
        } else if "/:+-".contains(first) {
            mark = first;
            rest = &rest[1..];
        } else if first.is_ascii_digit() {
            let end = rest.find(|c: char| !c.is_ascii_digit());
            let (digits, after) = rest.split_at(end.unwrap_or(rest.len()));
            rest = after;
            let number: i64 = digits.parse().ok()?;
            let next = rest.chars().next().filter(|c| !blank(*c));
            let slot = if mark == '+' || (mark == '-' && year.is_some()) {
                let minutes = if number < 24 {
                    number * 60
                } else {
                    number / 100 * 60 + number % 100
                };
                if west.is_some_and(|zone| zone != 0) {
                    return None;
                }
                west = Some(if mark == '+' { -minutes } else { minutes });
                mark = ' ';
                continue;
            } else if number >= 70 {
                if !matches!(next, None | Some('/')) {
                    return None;
                }
                &mut year
            } else {
                match next {
                    Some(':') if hour.is_none() => &mut hour,
                    Some(':') => &mut minute,
                    // No month is the zeroth, and it stays to be read.
                    Some('/') if month.is_none() && number == 0 => {
                        mark = ' ';
                        continue;
                    }
                    Some('/') if month.is_none() => &mut month,
                    Some('/') => &mut day,
                    Some(c) if c != '-' => return None,
                    _ if hour.is_some() && minute.is_none() => &mut minute,
                    _ if minute.is_some() && second.is_none() => &mut second,
                    _ if day.is_none() => &mut day,
                    _ if month.is_some() => &mut year,
                    _ => return None,
                }
            };
            if slot.replace(number).is_some() {
                return None;
            }
            mark = ' ';
        } else {
            let end = rest.find(|c: char| !c.is_ascii_alphabetic());
            let (word, after) = rest.split_at(end.unwrap_or(rest.len()));
            rest = after;
            let word = word.to_ascii_lowercase();
            let starts = |name: &&str| word.len() > 1 && name.starts_with(&word);
            if starts(&"am") || starts(&"pm") {
                let twelve = hour.filter(|hour| (1..=12).contains(hour))?;
                hour = Some(twelve % 12 + if word == "pm" { 12 } else { 0 });
            } else if let Some(&(_, minutes)) = ZONES.iter().find(|zone| starts(&zone.0)) {
                west = Some(minutes);
            } else if let Some(at) = MONTHS.iter().rposition(&starts) {
                if month.replace(at as i64 + 1).is_some() {
                    return None;
                }
            } else if !DAYS.iter().any(starts) {
                return None;
            }
            mark = ' ';
        }
    }
    let (mut year, month, day) = (year?, month?, day?);
    if year < 100 {
        let first = local_time(now()).year - 80;
        year += first / 100 * 100;
        if year < first {
            year += 100;
        }
    }
    let [hour, minute, second] = [hour, minute, second].map(|field| field.unwrap_or(0));
    Some(match west {
        None => local_epoch(year, month, day, hour, minute, second),
        Some(west) => {
            let minutes = (days_from_civil(year, month, day) * 24 + hour) * 60 + minute + west;
            minutes * 60 + second
        }
    })
}

/// Seconds since the epoch.
fn now() -> i64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64)
}

/// The same fields in UTC, for when the C library cannot say.
fn utc(seconds: i64) -> LocalTime {
    let days = seconds.div_euclid(86_400);
    let rem = seconds.rem_euclid(86_400);
    // Howard Hinnant's civil_from_days.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let month = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    let year = yoe + era * 400 + i64::from(month <= 2);
    LocalTime {
        year,
        month: month - 1,
        day,
        hour: (rem / 3600) as u32,
        minute: (rem % 3600 / 60) as u32,
        second: (rem % 60) as u32,
        weekday: (days + 4).rem_euclid(7) as u32,
        zone: "UTC".to_string(),
    }
}

/// `new Date().toString()`: the moment it is asked, as a VCF's `##fileDate` or a report's
/// `Generated on:` writes it.
pub fn java_date_now() -> String {
    java_date(now())
}

/// The start of the run: `instanceMain`'s `startDate`, taken once, so every metrics file one run
/// writes says the same.
pub fn started_on() -> &'static str {
    static STARTED: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    STARTED.get_or_init(|| format!("Started on: {}", java_date(now())))
}

/// `getMetricsFile()`'s two headers for `tool`: the command line and the start of the run.
pub fn default_headers(tool: &str) -> [String; 2] {
    [command_line(tool), started_on().to_string()]
}

/// `CommandLineProgram.getMetricsFile()`: a metrics file opened with the default headers.
pub fn metrics_file(tool: &str) -> htsjdk_metrics::file::MetricsFile {
    let mut file = htsjdk_metrics::file::MetricsFile::new();
    for header in default_headers(tool) {
        file.add_header(&header);
    }
    file
}

/// `SAMFileHeader.PgIdGenerator`, one generator over a header's `@PG` ids.
///
/// The counter starts at the number of distinct ids already taken and moves on every id handed
/// out, a fresh one included, which is what spaces two collisions apart.
pub struct PgIdGenerator {
    taken: std::collections::HashSet<String>,
    counter: u32,
}

impl PgIdGenerator {
    pub fn new(header: &htsjdk_bam::header::SamHeader) -> Self {
        let taken: std::collections::HashSet<String> =
            header.programs.iter().map(|pg| pg.id.clone()).collect();
        let counter = taken.len() as u32;
        PgIdGenerator { taken, counter }
    }

    /// `getNonCollidingId`.
    pub fn non_colliding_id(&mut self, id: &str) -> String {
        if self.taken.insert(id.to_string()) {
            self.counter += 1;
            return id.to_string();
        }
        loop {
            let candidate = format!("{id}.{}", crate::merge_sam_files::base36(self.counter));
            self.counter += 1;
            if self.taken.insert(candidate.clone()) {
                return candidate;
            }
        }
    }
}

/// `CommandLineProgram.getPGRecord`: the tool's own `@PG`, id made unique against the header,
/// with `PN`, `CL` and `VN` in that order. The caller adds it to the header.
pub fn pg_record(
    header: &htsjdk_bam::header::SamHeader,
    tool: &str,
) -> htsjdk_bam::header::ProgramRecord {
    let id = PgIdGenerator::new(header).non_colliding_id(tool);
    let mut pg = htsjdk_bam::header::ProgramRecord::new(&id);
    pg.attributes.set("PN", tool);
    pg.attributes.set("CL", &command_line(tool));
    pg.attributes.set("VN", &version());
    pg
}

/// `java.util.HashSet` iteration order over program ids, `null` included (it hashes to bucket 0).
pub fn hash_set_order(ids: Vec<Option<String>>) -> Vec<Option<String>> {
    let keyed = ids
        .into_iter()
        .map(|id| {
            let hash = id
                .as_deref()
                .map_or(0, crate::java_hash_map::string_hash_code);
            (hash, id)
        })
        .collect();
    crate::barcode_extractor::hash_set_order(keyed, 16)
}

/// The `PROGRAM_*` arguments of `AbstractMarkDuplicatesCommandLineProgram`.
pub struct ProgramGroup {
    /// `PROGRAM_RECORD_ID`; `None` when set to `null`, which turns the whole chain off.
    pub record_id: Option<String>,
    /// `PROGRAM_GROUP_VERSION`, `getVersion()` when unset.
    pub version: Option<String>,
    /// `PROGRAM_GROUP_COMMAND_LINE`, `getCommandLine()` when unset.
    pub command_line: Option<String>,
    /// `PROGRAM_GROUP_NAME`, the tool's simple name when unset; `None` when set to `null`.
    pub name: Option<String>,
}

impl ProgramGroup {
    /// The four arguments as this process's command line sets them for `tool`.
    pub fn of(tool: &str) -> Self {
        let args = crate::args::process();
        let get = |name: &str, default: Option<&str>| match crate::args::every(&args, name).pop() {
            None => default.map(str::to_string),
            Some(value) => Some(value).filter(|value| value != "null"),
        };
        ProgramGroup {
            record_id: get("PROGRAM_RECORD_ID=", Some("MarkDuplicates")),
            version: get("PROGRAM_GROUP_VERSION=", None),
            command_line: get("PROGRAM_GROUP_COMMAND_LINE=", None),
            name: get("PROGRAM_GROUP_NAME=", Some(tool)),
        }
    }
}

/// `AbstractMarkDuplicatesCommandLineProgram.getChainedPgIds`: one new `@PG` per program id the
/// run saw, each chained to it by `PP`, appended to `header` in `seen`'s order (the order of the
/// `HashSet` Picard keeps them in, see `hash_set_order`). Returns the map from a read's old `PG`
/// (or none) to its new one, or `None` when `PROGRAM_RECORD_ID` is `null`.
pub fn chained_pg_ids(
    header: &mut htsjdk_bam::header::SamHeader,
    seen: &[Option<String>],
    group: &ProgramGroup,
    tool: &str,
) -> Option<Vec<(Option<String>, String)>> {
    let record_id = group.record_id.as_ref()?;
    let mut generator = PgIdGenerator::new(header);
    let version = group.version.clone().unwrap_or_else(version);
    let command_line = group
        .command_line
        .clone()
        .unwrap_or_else(|| command_line(tool));
    let mut chained = Vec::new();
    for existing in seen {
        let id = generator.non_colliding_id(record_id);
        let mut pg = htsjdk_bam::header::ProgramRecord::new(&id);
        pg.attributes.set("VN", &version);
        pg.attributes.set("CL", &command_line);
        if let Some(name) = &group.name {
            pg.attributes.set("PN", name);
        }
        if let Some(previous) = existing {
            pg.attributes.set("PP", previous);
        }
        header.programs.push(pg);
        chained.push((existing.clone(), id));
    }
    Some(chained)
}

/// The new id a read whose `PG` is `old` is given: `chainedPgIds.get(old)`, which is `null` for an
/// id the chain does not hold.
pub fn chained_id<'a>(
    chained: &'a [(Option<String>, String)],
    old: Option<&str>,
) -> Option<&'a str> {
    chained
        .iter()
        .find(|(from, _)| from.as_deref() == old)
        .map(|(_, to)| to.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_is_normalized_as_java_io_file_does() {
        assert_eq!(normalize_file("dir//x/"), "dir/x");
        assert_eq!(normalize_file("/abs//x/"), "/abs/x");
        assert_eq!(normalize_file("/"), "/");
        assert_eq!(normalize_file("./b"), "./b");
    }

    #[test]
    fn the_heap_default_is_what_a_two_gigabyte_heap_gives_picard() {
        // The header-lines dump runs with -Xmx2g, and EstimateLibraryComplexity's default there
        // is the number this has to reproduce for that heap.
        assert_eq!(
            library_complexity_records_in_ram(2 * 1024 * 1024 * 1024),
            2_279_706
        );
    }

    #[test]
    fn the_default_heap_is_the_one_the_jvm_prints() {
        // `java -XX:+PrintFlagsFinal`, OpenJDK 17.0.19, in containers of the first four's memory and
        // under `-XX:MaxRAM` for the last two.
        for (memory, heap) in [
            (3_221_225_472, 805_306_368),
            (16_765_681_664, 4_192_206_848),
            (22_021_144_576, 5_507_121_152),
            (34_606_153_728, 8_657_043_456),
            (119 << 30, 31_943_819_264),
            (256 << 30, 32_178_700_288),
        ] {
            assert_eq!(default_heap(memory), heap, "{memory}");
        }
    }

    #[test]
    fn a_date_reads_as_java_reads_it() {
        // `new Date(text).getTime() / 1000` on OpenJDK 17, `None` where it throws.
        for (text, java) in [
            ("Sat, 12 Aug 1995 13:30:00 GMT", Some(808_234_200)),
            ("Sat, 12 Aug 1995 13:30:00 GMT+0430", Some(808_218_000)),
            ("12 Aug 1995 1:30 pm pdt", Some(808_259_400)),
            ("1995/8/12 13:30 +4", Some(808_219_800)),
            ("Ma (or March) 3 2011 GMT", Some(1_304_380_800)),
            ("2/30/2011 12:05 am UT", Some(1_299_024_300)),
            ("yesterday", None),
            ("2011-04-23 GMT", None),
            ("0/0/2011 GMT", None),
            ("Apr 2011 GMT", None),
        ] {
            assert_eq!(parse_date(text), java, "{text}");
        }
        // Without a zone, in the default one, a year of two digits being one of the last eighty.
        let day = Some(local_epoch(2011, 4, 23, 0, 0, 0));
        assert_eq!([parse_date("2011/04/23"), parse_date("4/23/11")], [day; 2]);
    }

    #[test]
    fn the_epoch_is_a_thursday_in_utc() {
        let t = utc(0);
        assert_eq!((t.year, t.month, t.day, t.weekday), (1970, 0, 1, 4));
        let t = utc(1_792_168_424);
        assert_eq!((t.year, t.month, t.day, t.hour), (2026, 9, 16, 16));
    }

    #[test]
    fn a_header_collision_takes_the_counter_after_the_taken_ids() {
        let header =
            htsjdk_bam::sam_file::read_sam("@HD\tVN:1.6\n@PG\tID:bwa\n@PG\tID:MarkDuplicates\n")
                .unwrap()
                .0;
        let mut generator = PgIdGenerator::new(&header);
        assert_eq!(
            generator.non_colliding_id("MarkDuplicates"),
            "MarkDuplicates.2"
        );
        assert_eq!(
            generator.non_colliding_id("MarkDuplicates"),
            "MarkDuplicates.3"
        );
        assert_eq!(generator.non_colliding_id("Fresh"), "Fresh");
        assert_eq!(generator.non_colliding_id("Fresh"), "Fresh.5");
    }

    #[test]
    fn null_comes_first_in_a_hash_set() {
        let order = hash_set_order(vec![
            Some("bwa".to_string()),
            Some("samtools".to_string()),
            None,
        ]);
        assert_eq!(
            order,
            vec![None, Some("samtools".to_string()), Some("bwa".to_string())]
        );
    }
}
