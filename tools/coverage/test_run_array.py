"""Checks of how run_array.py reads an answer, on texts the reference printed. Run directly."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import run_array  # noqa: E402

# CheckFingerprint returning EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND ran to completion: the
# answer is its log line, not the banners around it, which carry the clock.
RAN = """14:11:28.063 INFO  NativeLibraryLoader - Loading libgkl_compression.so from jar:file:/x
[Tue Nov 24 14:11:28 UTC 2026] CheckFingerprint --INPUT /work/fixtures/fp_a.bam
[Tue Nov  4 14:11:28 UTC 2026] Executing as root@3ace3351deec on Linux
WARNING\t2026-11-24 14:11:28\tCheckFingerprint\tSample sampleB where fingerprint was expected not found in x.vcf
[Tue Nov 24 14:11:28 UTC 2026] picard.fingerprint.CheckFingerprint done. Elapsed time: 0.01 minutes.
Runtime.totalMemory()=132120576
To get help, see http://broadinstitute.github.io/picard/index.html#GettingHelp
"""
assert run_array.first_error(RAN) == (
    "WARNING\tCheckFingerprint\tSample sampleB where fingerprint was expected not found in x.vcf"
), run_array.first_error(RAN)

# A refusal that prints only its message is untouched.
assert run_array.first_error("INPUT= is required\n") == "INPUT= is required"
# The data types IlluminaDataProviderFactory has no file for are a HashSet's, compared as a set.
assert run_array.outcome(1, "", "picard.PicardException: Could not find a format with available "
                         "files for the following data types: QualityScores, PF, BaseCalls") == (
    "EXIT=1 picard.PicardException: Could not find a format with available files for the "
    "following data types: BaseCalls, PF, QualityScores")
# So are the accumulation levels of a metrics header, and one more or one less still shows.
levels = [run_array.outcome(0, f"# CollectInsertSizeMetrics --INPUT x{given} --MINIMUM_PCT 0.05\nA\n", "")
          for given in (" --METRIC_ACCUMULATION_LEVEL SAMPLE --METRIC_ACCUMULATION_LEVEL ALL_READS",
                        " --METRIC_ACCUMULATION_LEVEL ALL_READS --METRIC_ACCUMULATION_LEVEL SAMPLE",
                        " --METRIC_ACCUMULATION_LEVEL ALL_READS")]
assert levels[0] == levels[1] == (
    "# CollectInsertSizeMetrics --INPUT x --METRIC_ACCUMULATION_LEVEL ALL_READS "
    "--METRIC_ACCUMULATION_LEVEL SAMPLE --MINIMUM_PCT 0.05\\nA\\n"), levels[0]
assert levels[1] != levels[2]
assert run_array.outcome(0, "# T METRIC_ACCUMULATION_LEVEL=[SAMPLE, ALL_READS] A=[b, a]\n", "") == (
    "# T METRIC_ACCUMULATION_LEVEL=[ALL_READS, SAMPLE] A=[b, a]\\n")
# And the lines CheckIlluminaDirectory logs for the types it fakes.
faked = ["INFO\tCheckIlluminaDirectory\tFaking files for Position\n", "INFO\tCheckIlluminaDirectory\tFaking files for Barcodes\n"]
assert run_array.outcome(1, "a\n" + "".join(faked) + "b\n", "", True) == run_array.outcome(1, "a\n" + "".join(faked[::-1]) + "b\n", "", True)
assert run_array.outcome(1, faked[0], "", True) != run_array.outcome(1, faked[1], "", True)

# Every rewrite is declared, and the ones the texts above went through were noted.
import re  # noqa: E402
source = "".join((Path(__file__).parent / name).read_text() for name in ("run_array.py", "picard_tests.py"))
used = set(re.findall(r'note(?:d)?\("([a-z-]+)"', source)) | {"start-time", "line-prefixes", "fdlibm-math"}
assert used == set(run_array.NORMALISATIONS), used ^ set(run_array.NORMALISATIONS)
assert {"run-frame", "error-log-time", "hashset-order"} <= run_array.FIRED, run_array.FIRED
try:
    run_array.note("not-a-rule")
    raise AssertionError("an undeclared rule was accepted")
except KeyError:
    pass
run_array.FIRED.clear()
assert run_array.canonical("# T --INPUT x\n# Started on: now\nA\n") == "# T --INPUT x\\nA\\n"
assert run_array.FIRED == {"start-time"}, run_array.FIRED
run_array.FIRED.clear()
run_array.canonical("A\n")
assert run_array.FIRED == set(), run_array.FIRED

# A BAM's header is compared with the paths the runner rewrote mapped back, and nothing else moved.
bam = b"BAM\x01" + (15).to_bytes(4, "little") + b"@PG\tCL:/host/x\n" + b"records"
assert run_array.with_header(bam, lambda text: text.replace("/host", "/w")) == (
    b"BAM\x01" + (12).to_bytes(4, "little") + b"@PG\tCL:/w/x\n" + b"records")
print("run_array answers read as expected")
