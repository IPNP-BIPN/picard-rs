//! `gs://`, `s3://` and `http(s)://` paths on a Picard command line, which Picard 3.5.0 reads and
//! writes through the NIO providers on its classpath (google-cloud-nio, htsjdk's http provider).
//!
//! Each tool here opens its files by local path, so a command line naming a remote path is staged
//! by [`htsjdk_nio::stage`] and the tool is run again on the local copies: an input is copied into
//! `TMP_DIR` with its index files, an output is written there and uploaded, with whatever the tool
//! wrote beside it, once the tool has succeeded.

use htsjdk_nio::stage::Role;

/// Whether an argument names a file the tool writes: `OUTPUT`, `O`, `METRICS_FILE`, `M` and
/// every `*OUTPUT*` (`CHART_OUTPUT`, `SUMMARY_OUTPUT`, `OUTPUT_PREFIX`).
fn is_output(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    name.contains("output") || matches!(name.as_str(), "o" | "m" | "metrics_file")
}

/// How a remote value is staged. `URI` is a `String` CreateSequenceDictionary writes into `UR:`
/// and never opens, so a URL there stays as it is.
// shortcut: `Kind::Text` covers String and PicardHtsPath alike, so the non-path options are named;
// add one here if another String option takes URLs.
fn role(name: Option<&str>) -> Role {
    match name {
        Some(name) if matches!(name.to_ascii_uppercase().as_str(), "URI" | "UR") => Role::Remote,
        Some(name) if is_output(name) => Role::Output,
        _ => Role::Unknown,
    }
}

fn holds_remote(word: &str) -> bool {
    htsjdk_nio::is_remote(word)
        || word
            .split_once('=')
            .is_some_and(|(_, value)| htsjdk_nio::is_remote(value))
}

/// `TMP_DIR`, in either syntax; the system's otherwise.
fn tmp_dir(args: &[String]) -> std::path::PathBuf {
    let mut found = None;
    for (index, word) in args.iter().enumerate() {
        let bare = word.trim_start_matches('-');
        if let Some((name, value)) = bare.split_once('=') {
            if name.eq_ignore_ascii_case("TMP_DIR") && !value.is_empty() {
                found = Some(value.to_string());
            }
        } else if bare.eq_ignore_ascii_case("TMP_DIR") {
            found = args.get(index + 1).cloned();
        }
    }
    found
        .map(std::path::PathBuf::from)
        .unwrap_or_else(std::env::temp_dir)
}

/// The words the user gave, for the staged run to record in `CL`: its own arguments name the copies.
const GIVEN_ARGS: &str = "PICARD_RS_GIVEN_ARGS";
const SEPARATOR: &str = "\u{1f}";

/// The command line as the user gave it, in a run [`stage_and_rerun`] started on staged copies.
pub fn given_args() -> Option<Vec<String>> {
    let given = std::env::var(GIVEN_ARGS).ok()?;
    Some(given.split(SEPARATOR).map(str::to_string).collect())
}

/// Returns when no argument is remote. Otherwise stages them, runs this same binary on the local
/// paths, uploads the outputs if it succeeded, and exits with its status.
pub fn stage_and_rerun() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if !args.iter().any(|word| holds_remote(word)) {
        return;
    }
    let staged = htsjdk_nio::stage::stage(&args, &tmp_dir(&args), |name, _| role(name));
    let staged = match staged {
        Ok(staged) => staged,
        Err(error) => {
            eprintln!("Exception in thread \"main\" htsjdk.samtools.SAMException: {error}");
            std::process::exit(1);
        }
    };
    if staged.args == args {
        let _ = staged.finish(false);
        return;
    }
    // shortcut: the child's output streams through unchanged, so a message names the local copy
    // rather than the URL; capture and `Staged::rewrite` it if that matters to a caller.
    let status = std::env::current_exe().and_then(|program| {
        std::process::Command::new(program)
            .args(&staged.args)
            .env(GIVEN_ARGS, args.join(SEPARATOR))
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
        eprintln!(
            "Exception in thread \"main\" java.io.IOException: the output could not be uploaded: {error}"
        );
        std::process::exit(1);
    }
    std::process::exit(code);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outputs_and_tmp_dir() {
        assert!(is_output("OUTPUT") && is_output("O") && is_output("METRICS_FILE"));
        assert!(is_output("CHART_OUTPUT") && !is_output("INPUT") && !is_output("I"));
        let args: Vec<String> = ["--TMP_DIR", "/scratch", "I=gs://b/x.bam"]
            .iter()
            .map(|word| word.to_string())
            .collect();
        assert_eq!(tmp_dir(&args), std::path::PathBuf::from("/scratch"));
        assert!(holds_remote(&args[2]) && !holds_remote(&args[1]));
    }

    #[test]
    fn a_uri_is_text_not_a_file() {
        assert_eq!(role(Some("URI")), Role::Remote);
        assert_eq!(role(Some("UR")), Role::Remote);
        assert_eq!(role(Some("OUTPUT")), Role::Output);
        assert_eq!(role(Some("REFERENCE_SEQUENCE")), Role::Unknown);
        assert_eq!(role(None), Role::Unknown);
    }

    #[test]
    fn the_given_words_reach_the_staged_run() {
        let given = ["--INPUT", "gs://b/x y.interval_list", "OUTPUT=s3://b/o"];
        // The only test that sets this variable, so no other test sees it change.
        std::env::set_var(GIVEN_ARGS, given.join(SEPARATOR));
        assert_eq!(given_args().unwrap(), given);
        std::env::remove_var(GIVEN_ARGS);
        assert_eq!(given_args(), None);
    }
}
