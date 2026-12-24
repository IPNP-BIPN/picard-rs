#!/usr/bin/env python3
"""Measure, on the machine it runs on, that Picard does not reproduce what run_array.py's masks take off.

For every mask that fires on a covering array, the pinned reference runs one row twice. Read with
every mask but that one the two answers must differ, so Picard does not reproduce itself there; read
with all of them they must be equal, so nothing outside the mask moves. The limits of gatk-rs's
tools/reports/limits.json that name these masks rest on this run.

    python3 tools/coverage/prove_masks.py [--fixtures-dir DIR]
"""
import argparse
import json
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fuzz"))
import run_fuzz  # noqa: E402
from run_fuzz import run_array  # noqa: E402

# mask: a row of a t=2 array it fires on, and the JVM options of the second run. The clock moves by
# itself between them, once they are a second apart. The order of a HashSet of enums is that of their
# identity hashes, and HotSpot seeds its generator alike in every JVM: two runs on one x86-64 host drew
# the same (CI run 51478382210), with 1 and with 4 CPUs. So the second gives every object the same hash
# (hashCode=2), which leaves the order the levels were added in: what moves is what the hashes decide.
# The generators that draw at random (0) can draw the first run's order again (CI run 51480126040).
SAME_HASHES = "-XX:+UnlockExperimentalVMOptions -XX:hashCode=2 "
WITNESSES = {
    "start-time": ("CollectQualityYieldMetrics", 0, ""),
    "line-prefixes": ("ExtractFingerprint", 0, ""),
    "error-log-time": ("CompareGtcFiles", 1, ""),
    "stderr-frame": ("CheckTerminatorBlock", 0, ""),
    "hashset-order": ("CollectInsertSizeMetrics", 1, SAME_HASHES),
}


def answers(rule, masked, workdir, fixtures):
    """The witness of `rule` run twice: both answers, read with the mask or with every other one."""
    tool, number, second = WITNESSES[rule]
    array = json.loads((run_array.ARRAYS / f"{tool}.t2.json").read_text())
    row = next(r for r in array["array"] if r["row"] == number)
    args = run_array.row_arguments(row, array["excluded"])
    run, noted = run_array.run_captured, run_array.noted
    taken_off = {} if masked else {"noted": lambda r, before, after: before if r == rule else noted(r, before, after)}
    if not masked and rule == "stderr-frame":
        taken_off["STDERR_FRAME"] = re.compile(r"(?!)")
    told = []
    for java_options in ("", second):
        time.sleep(1)  # `##fileDate=` counts seconds, and a run can take less than one
        def on(argv, *rest, **options):
            return run([*argv[:-1], argv[-1].replace("java -jar", f"java {java_options}-jar", 1)], *rest, **options)

        with mock.patch.multiple(run_array, run_captured=on, **taken_off):
            told.append(run_fuzz.both_sides(tool, args, None, workdir, fixtures, run_fuzz.coverage_entry(tool))[0])
    return told


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fixtures-dir", type=Path, help="a corpus run_array.py --build-fixtures wrote")
    options = ap.parse_args(argv)
    measured = json.loads((run_array.REPO / "tools" / "coverage" / "measured.json").read_text())
    fired = {rule for entry in measured["tools"].values() for rule in entry.get("normalised", [])}
    masks = {rule for rule, (kind, _) in run_array.NORMALISATIONS.items() if kind == "mask"}
    wrong = [f"{rule} fires on an array and has no witness" for rule in sorted(fired & masks - set(WITNESSES))]
    # Not a TemporaryDirectory: what the container wrote is root's, and its cleanup raises on them.
    workdir = Path(tempfile.mkdtemp(prefix="picard-rs-masks-"))
    try:
        fixtures = options.fixtures_dir / "fixtures" if options.fixtures_dir else run_array.build_fixtures(workdir)
        for rule, (tool, number, _) in WITNESSES.items():
            bare = answers(rule, False, workdir, fixtures)
            run_array.FIRED.clear()
            read = answers(rule, True, workdir, fixtures)
            noted = rule in run_array.FIRED
            print(f"{rule}: {tool} row {number}, two runs {'differ' if bare[0] != bare[1] else 'agree'} without it, "
                  f"{'agree' if read[0] == read[1] else 'differ'} with it{'' if noted else ', and it did not fire'}", flush=True)
            if bare[0] == bare[1] or read[0] != read[1] or not noted:
                wrong.append(f"{rule} is not proven here:\n" + "\n".join(text[:600] for text in bare + read))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    if wrong:
        raise SystemExit("\n".join(wrong))


if __name__ == "__main__":
    main(sys.argv[1:])
