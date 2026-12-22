//! `gs://`, `s3://` and `http(s)://` paths on a Picard command line, which Picard 3.5.0 reads and
//! writes through the NIO providers on its classpath (google-cloud-nio, htsjdk's http provider).
//!
//! Each tool here opens its files by local path, so a command line naming a remote path is staged
//! by [`htsjdk_nio::stage`] and the tool is run again on the local copies: an input is copied into
//! `TMP_DIR` with its index files, an output is written there and uploaded, with whatever the tool
//! wrote beside it, once the tool has succeeded.

use htsjdk_nio::stage::Role;

use crate::args::Line;

/// How a remote value is staged: an output when its option names a file the tool writes,
/// `METRICS_FILE` and every `*OUTPUT*` (`CHART_OUTPUT`, `SUMMARY_OUTPUT`, `OUTPUT_PREFIX`). `URI` is
/// a `String` CreateSequenceDictionary writes into `UR:` and never opens, so a URL there stays as
/// it is.
// shortcut: the String options are not told from the paths, so the one that takes a URL is named;
// add one here if another does.
fn role(name: Option<&str>) -> Role {
    match name {
        Some("URI") => Role::Remote,
        Some(name) if name.contains("OUTPUT") || name == "METRICS_FILE" => Role::Output,
        _ => Role::Unknown,
    }
}

fn holds_remote(word: &str) -> bool {
    htsjdk_nio::is_remote(word)
        || word
            .split_once('=')
            .is_some_and(|(_, value)| htsjdk_nio::is_remote(value))
}

/// What a run started on staged copies is told of the line the user typed, its own words naming the
/// copies: the parser, the number of positional words and the line to record.
const TYPED: &str = "PICARD_RS_TYPED_LINE";
const SEPARATOR: char = '\u{1f}';

fn told(line: &Line) -> String {
    let mut told = format!("{}{SEPARATOR}{}", line.barclay, line.positional);
    if let Some(recorded) = &line.recorded {
        told.extend([SEPARATOR]);
        told.push_str(recorded);
    }
    told
}

fn heard(told: &str, words: Vec<String>) -> Option<Line> {
    let mut fields = told.splitn(3, SEPARATOR);
    Some(Line {
        words,
        barclay: fields.next()? == "true",
        positional: fields.next()?.parse().ok()?,
        recorded: fields.next().map(str::to_string),
    })
}

/// The line of a run [`staged`] started, which has been read already.
pub fn handed_over() -> Option<Line> {
    let told = std::env::var(TYPED).ok()?;
    // A program this one starts reads a line of its own.
    std::env::remove_var(TYPED);
    heard(&told, std::env::args().skip(1).collect())
}

/// `line` with local paths only. Remote ones are staged, and this same binary runs on the copies;
/// it uploads the outputs if that run succeeded, and exits with its status.
pub fn staged(tool: &str, mut line: Line) -> Line {
    line.words = local_uris(tool, line.words);
    if !line.words.iter().any(|word| holds_remote(word)) {
        return line;
    }
    let tmp_dir = crate::args::collection(&line.words, &["TMP_DIR="]).pop();
    let tmp_dir = tmp_dir.map_or_else(std::env::temp_dir, std::path::PathBuf::from);
    let staged = htsjdk_nio::stage::stage(&line.words, &tmp_dir, |name, _| role(name));
    let staged = staged.unwrap_or_else(|error| {
        crate::metrics_cli::thrown(&format!("htsjdk.samtools.SAMException: {error}"))
    });
    if staged.args == line.words {
        let _ = staged.finish(false);
        return line;
    }
    // shortcut: the child's output streams through unchanged, so a message names the local copy
    // rather than the URL; capture and `Staged::rewrite` it if that matters to a caller.
    let status = std::env::current_exe().and_then(|program| {
        std::process::Command::new(program)
            .args(&staged.args)
            .env(TYPED, told(&line))
            .status()
    });
    let code = match status {
        Ok(status) => status.code().unwrap_or(1),
        Err(error) => {
            eprintln!("Exception in thread \"main\" java.io.IOException: {error}");
            1
        }
    };
    if let Err(error) = staged.finish(code == 0) {
        crate::metrics_cli::thrown(&format!(
            "java.io.IOException: the output could not be uploaded: {error}"
        ));
    }
    std::process::exit(code);
}

/// A `file:` URI given to a `PicardHtsPath` or `HtsPath` option as the local path it names, which
/// is what the reference opens (`toPath()`); a `File` option takes the words as a relative path, so
/// it is left as it is.
fn local_uris(tool: &str, words: Vec<String>) -> Vec<String> {
    if !words.iter().any(|word| word.contains("=file:")) {
        return words;
    }
    let options = crate::argument_check::rows("option", tool);
    let is_path = |name: &str| {
        let option = options.iter().find(|option| option[2] == name);
        option.is_some_and(|o| matches!(o[5], "picard.nio.PicardHtsPath" | "htsjdk.io.HtsPath"))
    };
    let local = |word: String| match word.split_once("=file:") {
        Some((name, path)) if is_path(name) => {
            format!("{name}={}", path.strip_prefix("//").unwrap_or(path))
        }
        _ => word,
    };
    words.into_iter().map(local).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn words(words: &[&str]) -> Vec<String> {
        words.iter().map(|word| word.to_string()).collect()
    }

    #[test]
    fn a_remote_value_is_staged_by_what_its_option_is_for() {
        assert_eq!(role(Some("URI")), Role::Remote);
        assert_eq!(role(Some("OUTPUT")), Role::Output);
        assert_eq!(role(Some("CHART_OUTPUT")), Role::Output);
        assert_eq!(role(Some("METRICS_FILE")), Role::Output);
        assert_eq!(role(Some("INPUT")), Role::Unknown);
        assert_eq!(role(Some("REFERENCE_SEQUENCE")), Role::Unknown);
        assert_eq!(role(None), Role::Unknown);
        assert!(holds_remote("INPUT=gs://b/x.bam") && holds_remote("s3://b/x.bam"));
        assert!(!holds_remote("INPUT=/scratch/x.bam"));
    }

    #[test]
    fn a_file_uri_is_its_path_for_an_hts_path_only() {
        let given = words(&[
            "INPUT=file:/a/x.bam",
            "OUTPUT=file:///b/y.bam",
            "PROBABILITY=0.5",
        ]);
        assert_eq!(
            local_uris("DownsampleSam", given),
            ["INPUT=/a/x.bam", "OUTPUT=/b/y.bam", "PROBABILITY=0.5"]
        );
        // MergeSamFiles takes INPUT as a `String`, not a path option: left as given.
        let given = words(&["INPUT=file:/a/x.bam"]);
        assert_eq!(local_uris("MergeSamFiles", given.clone()), given);
    }

    #[test]
    fn the_typed_line_reaches_the_staged_run() {
        for recorded in [
            None,
            Some("CompareSAMs  --INPUT gs://b/x y.sam".to_string()),
        ] {
            let line = Line {
                words: words(&["gs://b/x y.sam", "gs://b/z.sam"]),
                positional: 2,
                barclay: true,
                recorded,
            };
            let heard = heard(&told(&line), words(&["/tmp/x y.sam", "/tmp/z.sam"])).unwrap();
            assert_eq!(heard.words, ["/tmp/x y.sam", "/tmp/z.sam"]);
            assert_eq!((heard.positional, heard.barclay), (2, true));
            assert_eq!(heard.recorded, line.recorded);
        }
    }
}
