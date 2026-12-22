#!/usr/bin/env python3
"""Replay Picard 3.5.0's own tests on both sides: the `tests` criterion of the Picard tools.

`picard_tests/picard.json` is gatk-rs's extraction (`tools/coverage/picard_tests.py extract` of its
commit 6a8139183, with the corrections of its branch validation/picard-tests-static-imports that
the commit lacks): every tool run Picard's `src/test/java` makes, read statically where the sources
can be followed and taken from a capture of Picard's own Gradle test run where a test
builds its input in Java (`SamFileTester`, `SAMRecordSetBuilder`). gatk-rs replays the 17 Picard
tools it carries under `gatk <Tool>`; this replays every tool picard-rs's manifest names, against
`java -jar picard.jar <Tool>` in the oracle image and against the port, both in a container at
`/work/fixtures` (the pinned checkout, read-only) + `/work/out`, so no path differs.

What the extraction lost of a test's set-up (an argument set on a Java field, a file made by a
helper, a directory copied before the class's tests, an environment variable, what the test expects)
is put back by `picard_tests/set-up.json`, read by hand from the tests, each entry with its line.
`MakeInputs.java` is the Java of four test classes that build their input.

Each run is replayed on its own. What the test made before the tool ran is made once, then
copied to both sides, so a date or a hash order in it is not compared: the directories and empty
files it created, the inputs it built in Java (`copy`, from the captured blobs) and the earlier
tool runs it chained (`before`, by the reference jar). A row whose reference does not do what the
test expects of it (`expected_exit`, `unexpected_exit`, `expects_exception`; zero against non-zero)
did not run what the test ran, and is `unreproduced`, never matched.

Every file a run writes is compared as `run_array.read_output` reads it, a BAM's `@PG` lines
included (both sides are given the same words at the same paths), but for three kinds. A BAM index
is compared by what it answers: its virtual offsets are resolved in the BAM beside it, whose
blocks the two sides deflate with other libraries (htsjdk-rs decision 0056). A PDF is compared by
its pages, since the port draws them with scripts of its own (docs/plots.md). A Tribble index's
time stamp is masked. Where the answer is what the tool prints on standard error, the notice Picard
logs before every `NAME=value` run is left out, since the port logs it only before a refusal. A row
that differs is run once more by the reference with HotSpot's `Math` intrinsics off, which is Java's
fdlibm on every other platform and the port's on all of them (htsjdk-rs decision 0052): one that
matches then is counted, and counted again as `fdlibm`. All five are declared in
`run_array.NORMALISATIONS`, and `normalised` lists the rules a row or a tool went through.

    # the captured blobs, by content digest (two release assets; see the workflow's job)
    python3 tools/coverage/picard_tests.py run --picard picard-src --inputs picard-inputs \
        --port-dir target/release --shard 0/16
    python3 tools/coverage/picard_tests.py merge shard-*.json      # -> picard_tests/measured.json
    python3 tools/coverage/picard_tests.py compare committed.json picard_tests/measured.json shard-*.json
    python3 tools/coverage/picard_tests.py check                   # no oracle: counts vs. picard.json
"""

import argparse
import concurrent.futures
import contextlib
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402

DATA = HERE / "picard_tests"
INVOCATIONS = DATA / "picard.json"
SET_UP = DATA / "set-up.json"
INAPPLICABLE = DATA / "picard-inapplicable.json"
MEASURED = DATA / "measured.json"
MANIFEST = HERE.parent / "conformance" / "manifest.json"

# Where the checkout and a row's output directory are, on both sides.
ROOT = "/work/fixtures"
OUT = "/work/out"
CAPTURED = f"{ROOT}/replay-inputs/"

EXPECTATIONS = ("expected_exit", "unexpected_exit", "expects_exception")
FDLIBM = "-XX:+UnlockDiagnosticVMOptions -XX:DisableIntrinsic=_dlog,_dlog10,_dexp,_dpow"


def coverage_entries():
    """The tools whose port lives here, with how `run_array.py` compares each one's answer."""
    return {e["tool"]: e for e in json.loads(MANIFEST.read_text())["coverage"]["tools"]}


def carried():
    return set(coverage_entries())


def reproduced(row, exit_code):
    """Whether the reference did what the test expects of it. Only zero against non-zero is
    compared: a test that asserts a return of 1 accepts any refusal."""
    if row.get("expects_exception"):
        return exit_code != 0
    if "expected_exit" in row:
        return (exit_code == 0) == (row["expected_exit"] == 0)
    if "unexpected_exit" in row:
        return (exit_code == 0) != (row["unexpected_exit"] == 0)
    return exit_code == 0


def amended(row, entry, found, earlier):
    """One run with what one entry of `set-up.json` puts back (its `keys` say what each does)."""
    args = entry.get("args", row["args"])
    for old, new in entry.get("move", {}).items():
        args = [a.replace(old, new) for a in args]
    for name, value in entry.get("set", {}).items():
        args = [a for a in args if not a.startswith(f"{name}=")]
        args += [f"{name}={v}" for v in (value if isinstance(value, list) else [value])]
    named = dict(a.split("=", 1) for a in args if "=" in a)
    entry = json.loads(re.sub(r"\$(\w+)", lambda m: named[m[1]], json.dumps(entry)))
    row = {**row, "args": args}
    if any(key in entry for key in EXPECTATIONS):
        row = {key: value for key, value in row.items() if key not in EXPECTATIONS}
    replaced = ("touch", "env", "cwd", "write", "delete", "read_only", "descriptor_9", *EXPECTATIONS)
    row.update({key: entry[key] for key in replaced if key in entry})
    for key in ("mkdir", "copy"):
        row[key] = row.get(key, []) + entry.get(key, [])
    row["before"] = entry.get("before", []) + row.get("before", [])
    if "after" in entry:
        # What the earlier run leaves is what the test found, not the capture's copy of it.
        row.update(after=earlier[found.expand(entry["after"])], copy=[])
    return row


def invocations():
    """picard.json's runs with `set-up.json` applied. An overloaded test method gives two runs one
    id: the second is `<id>~2`."""
    entries = [(re.compile(entry["id"]), entry) for entry in json.loads(SET_UP.read_text())["rows"]]
    runs = {}
    for row in json.loads(INVOCATIONS.read_text())["invocations"]:
        name = row["id"]
        while name in runs:
            name += "~2"
        row = {"mkdir": [], "touch": [], "copy": [], "before": [], **row, "id": name}
        for pattern, entry in entries:
            found = pattern.fullmatch(name)
            if found:
                row = amended(row, entry, found, runs)
        runs[name] = row
    return list(runs.values())


def inapplicable(missed):
    if missed["reason"].startswith(("disabled (", "reads a bucket (")):
        return missed["reason"]
    return json.loads(INAPPLICABLE.read_text())["tests"].get(missed["id"])


def exclusions():
    return json.loads(INAPPLICABLE.read_text()).get("excluded", {})


def chosen(options):
    tools, excluded = carried(), exclusions()
    picked = [i for i in invocations() if i["tool"] in tools and i["id"] not in excluded
              and (not options.tool or i["tool"] in options.tool)
              and (not options.id or i["id"] in options.id)]
    index, count = (int(x) for x in options.shard.split("/"))
    return picked[index::count]


def below(path):
    """A path of one of the two mounts, relative to it."""
    return path[len(OUT if path.startswith(f"{OUT}/") else ROOT) + 1:]


def blob(inputs, source):
    """A captured input, named in picard.json under the mount (`/work/fixtures/replay-inputs/<digest>`)."""
    return Path(inputs) / source[len(CAPTURED):]


def fasta_index(raw):
    """The `.fai` that htsjdk's FastaReferenceWriter leaves beside the reference it writes."""
    contigs, at = [], 0
    for line in raw.splitlines(keepends=True):
        at += len(line)
        if line.startswith(b">"):
            contigs.append([line[1:].split()[0].decode(), 0, at, 0, 0])
            continue
        bases = len(line.rstrip(b"\r\n"))
        contigs[-1][1] += bases
        if not contigs[-1][3]:
            contigs[-1][3:] = bases, len(line)
    return "".join("\t".join(map(str, contig)) + "\n" for contig in contigs)


def place(source, made, picard, inputs):
    """A writable copy of a captured input or of a file of the checkout."""
    captured = source.startswith(CAPTURED)
    source = blob(inputs, source) if captured else Path(picard) / below(source)
    made.parent.mkdir(parents=True, exist_ok=True)
    if source.is_dir():
        shutil.copytree(source, made, dirs_exist_ok=True)
        for path in (made, *made.rglob("*")):
            path.chmod(0o755 if path.is_dir() else 0o644)
    else:
        shutil.copyfile(source, made)
    if captured and made.suffix == ".fasta":
        # The capture holds the reference a test wrote, and not the index written beside it.
        Path(f"{made}.fai").write_text(fasta_index(made.read_bytes()))
    if captured and made.suffix == ".tsv":
        # An index map holds absolute paths: the capture's checkout is the mount here.
        made.write_text(re.sub(r"[^\t\n]*/picard-capture/", f"{ROOT}/", made.read_text()))


def writable(row, picard, base):
    """The run with a private copy of each input the tool asks to write before it reads it
    (`$writable`, as the arrays do): Picard's tests own their checkout, the replay's is read-only."""
    names = {n.lstrip("-") for n in run_array.tool_extras(row["tool"])[0]}
    args = []
    for token in row["args"]:
        name, sep, value = token.partition("=")
        if sep and name in names and value.startswith(f"{ROOT}/"):
            (base / "inputs").mkdir(exist_ok=True)
            copy = base / "inputs" / Path(value).name
            shutil.copyfile(Path(picard) / below(value), copy)
            copy.chmod(0o644)
            token = f"{name}={OUT}/inputs/{copy.name}"
        args.append(token)
    return {**row, "args": args}


def words(row):
    """The run's arguments as a shell reads them, with the file it is given open on descriptor 9."""
    line = " ".join(shlex.quote(a) for a in row["args"])
    return line + (f" 9<{shlex.quote(row['descriptor_9'])}" if "descriptor_9" in row else "")


def in_container(command, row, picard, out_dir, side="reference", image=run_array.IMAGE,
                 platform=run_array.PLATFORM, mounts=()):
    """One shell command at the replay's mounts, in the working directory and the environment of the row."""
    name = f"picard-rs-{side}-{os.getpid()}-{os.urandom(4).hex()}"
    options = ["-v", f"{picard}:{ROOT}:ro", "-v", f"{out_dir}:{OUT}", "-w", row.get("cwd", ROOT)]
    options += [word for mount in mounts for word in ("-v", f"{mount}:ro")]
    options += [word for pair in row.get("env", {}).items() for word in ("-e", "=".join(pair))]
    if side == "before" or row.get("read_only"):
        # Not as root: the harness goes on with an earlier run's files, and to root no file is read-only.
        options += ["--user", f"{os.getuid()}:{os.getgid()}"]
    return run_array.run_captured(
        ["docker", "run", "--rm", "--name", name, "--platform", platform, *options,
         "--entrypoint", "/bin/sh", image, "-c", command], side=side, container=name)


def run_before(row, steps, picard, base):
    """The test's earlier steps, in one container: a tool of the reference jar, whose words are not
    this row's answer and whose failure leaves what the test's own run found, or an input that
    `MakeInputs.java` builds, which must not fail."""
    line = ""
    for step in steps:
        if "make" in step:
            line += f"java -cp $PICARD_JAR /work/harness/MakeInputs.java {' '.join(map(shlex.quote, step['make']))} || exit 1; "
        else:
            line += f"java -jar $PICARD_JAR {shlex.quote(step['tool'])} {words(step)} >/dev/null 2>&1; "
    result = in_container(line + "true", row, picard, base, side="before", mounts=[f"{DATA}:/work/harness"])
    if result.returncode:
        raise RuntimeError(f"{row['id']}: its input was not made: {result.stderr[-2000:]}")


def set_up(row, picard, inputs, base):
    """What the test had made before the tool ran, in `base`, once for both sides."""
    if "after" in row:
        set_up(row["after"], picard, inputs, base)
        run_before(row["after"], [row["after"]], picard, base)
    # A path the extraction left relative (a class fixture's file) is under no mount and is not made.
    for path in (p for p in row["mkdir"] if p.startswith(f"{OUT}/")):
        (base / below(path)).mkdir(parents=True, exist_ok=True)
    for path in (p for p in row["touch"] if p.startswith(f"{OUT}/")):
        made = base / below(path)
        made.parent.mkdir(parents=True, exist_ok=True)
        if not made.exists():
            made.touch()
    for source, target in row["copy"]:
        place(source, base / below(target), picard, inputs)
    if row["before"]:
        run_before(row, row["before"], picard, base)
    for pattern in row.get("delete", []):
        for path in base.glob(below(pattern)):
            path.unlink()
    for path, text in row.get("write", {}).items():
        made = base / below(path)
        made.parent.mkdir(parents=True, exist_ok=True)
        made.write_text("0" * text if isinstance(text, int) else text)
    for path in row.get("read_only", []):
        (base / below(path)).chmod(0o444)


def kept(row, options):
    """Where `--keep` holds a run: by its id and what it ran, which another `picard.json` or set-up may change."""
    if not options.keep:
        return None
    ran = {k: v for k, v in row.items() if k not in ("source", "captured", *EXPECTATIONS)}
    digest = hashlib.sha256(json.dumps(ran, sort_keys=True).encode()).hexdigest()[:8]
    return Path(options.keep) / f"{row['id'].replace('/', '_')}-{digest}"


def reference(row, picard, out_dir, options, math=None):
    """The reference's run or, with `--keep`, the one an earlier replay of this row kept there. With
    `math`, the same with `Math`'s logarithms and exponentials as fdlibm gives them."""
    store, kind = kept(row, options), math or "reference"
    if store and (store / f"{kind}.json").exists():
        for link in (p for p in (store / kind).rglob("*") if p.is_symlink()):
            # A link the run made again: `copytree` writes over a file, not over a link.
            (out_dir / link.relative_to(store / kind)).unlink(missing_ok=True)
        shutil.copytree(store / kind, out_dir, symlinks=True, dirs_exist_ok=True)
        return subprocess.CompletedProcess([], **json.loads((store / f"{kind}.json").read_text()))
    before = snapshot(out_dir)
    java = f"java {FDLIBM}" if math else "java"
    result = in_container(f"{java} -jar $PICARD_JAR {shlex.quote(row['tool'])} {words(row)}", row, picard, out_dir)
    if store:
        # Only what the run wrote: a copy of what its set-up made would look written the next time.
        same = {p for p, stamp in snapshot(out_dir).items() if before.get(p) == stamp}
        shutil.copytree(out_dir, store / kind, symlinks=True,
                        ignore=lambda d, names: [n for n in names if Path(d) / n in same])
        (store / f"{kind}.json").write_text(
            json.dumps({k: getattr(result, k) for k in ("returncode", "stdout", "stderr")}))
    return result


def port(row, picard, out_dir, entry, options):
    """The port in a container at the reference's mounts, with the reference's words and working
    directory: every path it prints or writes, a BAM's `@PG CL` inside BGZF blocks included, is the
    one the reference printed or wrote, so nothing is mapped back."""
    return in_container(f"/work/bin/{shlex.quote(entry['port'])} {words(row)}", row, picard, out_dir, side="port",
                        image=options.port_image, platform=options.port_platform,
                        mounts=[f"{Path(options.port_dir).resolve()}:/work/bin"])


def snapshot(directory):
    """Each file's and each link's stamp; a link the container made points nowhere on this side."""
    return {p: (p.lstat().st_size, p.lstat().st_mtime_ns) for p in directory.rglob("*") if p.is_symlink() or p.is_file()}


def written(directory, before):
    """Every file the run wrote or rewrote, by its path under the output directory; a test's outputs
    have the names it chose, so none is named in advance."""
    names = sorted(str(p.relative_to(directory)) for p, stamp in snapshot(directory).items() if before.get(p) != stamp)
    return "".join(f"== {name}\n{content(directory, name)}\n" for name in names)


def content(directory, name):
    """One file as `run_array.read_output` reads it, but for the kinds the module's text names."""
    path = directory / name
    if path.is_symlink():
        return f"-> {os.readlink(path)}"
    raw = path.read_bytes()
    if raw[:4] == b"TIDX":
        return tribble_index(raw)
    if raw[:4] == b"BAI\1":
        # Without the BAM beside it, it indexes an input: the same offsets on both sides.
        bam = next((b for b in (path.with_suffix(""), path.with_suffix(".bam")) if b.is_file()), None)
        if bam:
            return bam_index(raw, block_starts(bam.read_bytes()))
    if raw[:5] == b"%PDF-":
        return pdf_pages(raw)
    return run_array.read_output(directory, output_name=name)


def tribble_index(raw):
    """A tribble `.idx`, digested with its header's timestamp masked: the indexed file's
    modification time, which no two runs share, so the reference itself has no stable byte there
    (htsjdk-rs's index suite masks the same eight bytes)."""
    run_array.note("tribble-time")
    end = raw.index(b"\0", 12)
    masked = raw[:end + 9] + bytes(8) + raw[end + 17:]
    return f"TRIBBLE-INDEX(timestamp masked) sha256={hashlib.sha256(masked).hexdigest()} bytes={len(masked)}"


def block_starts(bam):
    """Each BGZF block's address, with the position of its first byte in the inflated text."""
    starts, at, position = {}, 0, 0
    while at < len(bam):
        starts[at] = position
        size = int.from_bytes(bam[at + 16:at + 18], "little") + 1
        position += int.from_bytes(bam[at + size - 4:at + size], "little")
        at += size
    return {**starts, at: position}


def bam_index(raw, starts):
    """A `.bai` with each virtual offset as a position in the inflated BAM. An offset in no block is
    UNRESOLVED and differs. A bin's place in the file is its writer's; the bins are sorted."""
    run_array.note("bam-index-content")
    at = 4

    def take(size):
        nonlocal at
        at += size
        return int.from_bytes(raw[at - size:at], "little")

    def offset():
        pointer = take(8)
        start = starts.get(pointer >> 16)
        return f"UNRESOLVED:{pointer}" if start is None else str(start + (pointer & 0xFFFF))

    lines = []
    for reference_index in range(take(4)):
        bins = []
        for _ in range(take(4)):
            number, chunks = take(4), take(4)
            if number == 37450:  # the metadata: where the reference's reads are, then two counts
                bins.append(f"metadata {offset()} {offset()} {take(8)} {take(8)}")
            else:
                bins.append(f"bin {number} " + " ".join(f"{offset()}-{offset()}" for _ in range(chunks)))
        linear = " ".join(offset() for _ in range(take(4)))
        lines += [f"reference {reference_index}", *sorted(bins), f"linear {linear}"]
    text = "\n".join([*lines, f"unplaced {raw[at:].hex()}"])
    return f"BAM-INDEX(offsets resolved) sha256={hashlib.sha256(text.encode()).hexdigest()} lines={len(lines) + 1}"


def pdf_pages(raw):
    run_array.note("pdf-pages")
    sizes = [b" ".join(box.split()).decode("latin-1") for box in re.findall(rb"/MediaBox\s*\[([^\]]*)\]", raw)]
    return f"PDF pages={len(re.findall(rb'/Type */Page[^s]', raw))} sizes={sorted(set(sizes))}"


ANSWER = threading.Lock()

LEGACY_NOTICE = re.compile(r"(?m)^INFO\t[^\n]*\t\n(\n|\*{10}[^\n]*\n|https://[^\n]*\n)+")


def side_answer(start, out_dir, entry):
    """(exit code, the answer compared, the declared rules it went through), read as `run_array.py`
    reads a row's."""
    before = snapshot(out_dir)
    try:
        result = start()
    except run_array.RowTimeout as hung:
        return None, f"TIMEOUT: the {hung} ran past {run_array.ROW_TIMEOUT} s", set()
    with ANSWER:  # the prefixes to strip and the rules that fired are module-wide
        run_array.EXTRA_PREFIXES[:] = entry.get("strip_line_prefixes", [])
        run_array.FIRED.clear()
        if entry.get("output") == "stdout":
            text = result.stdout
        else:
            text = written(out_dir, before)
            if entry.get("output") == "stderr":
                result.stderr = run_array.noted("legacy-notice", result.stderr, LEGACY_NOTICE.sub("", result.stderr))
                text = run_array.stream_answer(result, "stderr") + text
            elif result.stdout:  # a tool given no output file prints its answer (ValidateSamFile's report)
                text += f"== <stdout>\n{result.stdout}\n"
        answer = run_array.outcome(result.returncode, text, result.stderr or result.stdout,
                                   bool(entry.get("exit_code_is_a_result")))
        return result.returncode, answer, set(run_array.FIRED)


@contextlib.contextmanager
def scratch_dir(prefix):
    """mkdtemp rather than TemporaryDirectory, as run_fuzz.py does: the container writes as root,
    and TemporaryDirectory's cleanup raises PermissionError on those files even with
    ignore_cleanup_errors (CI run 46708142006, after IntervalListToolsTest)."""
    path = tempfile.mkdtemp(prefix=prefix)
    try:
        yield path
    finally:
        shutil.rmtree(path, ignore_errors=True)


def first_difference(reference_answer, port_answer):
    """Where two answers part, since a head kept to 4000 characters may not reach it."""
    # `canonical` escapes a metrics file's newlines.
    left, right = (text.replace("\\n", "\n").split("\n") for text in (reference_answer, port_answer))
    for line, (a, b) in enumerate(zip(left, right)):
        if a != b:
            return {"line": line, "reference": a[:2000], "port": b[:2000]}
    return {"line": min(len(left), len(right)), "reference": f"{len(left)} lines", "port": f"{len(right)} lines"}


def replay(row, options, entry):
    picard, inputs = Path(options.picard).resolve(), Path(options.inputs).resolve()
    with scratch_dir("picard-tests-") as tmp:
        base = Path(tmp) / "base"
        base.mkdir()
        set_up(row, picard, inputs, base)
        row = writable(row, picard, base)

        def side(name, start):
            out = Path(tmp) / name
            shutil.copytree(base, out, symlinks=True)
            return side_answer(lambda: start(out), out, entry)

        code, theirs, rules = side("reference", lambda out: reference(row, picard, out, options))
        port_code, ours, also = side("port", lambda out: port(row, picard, out, entry, options))
        result = {"id": row["id"], "tool": row["tool"], "reference_exit": code, "port_exit": port_code,
                  "matched": ours == theirs, "reproduced": reproduced(row, code), "normalised": sorted(rules | also),
                  "reference": theirs[:4000], "port": ours[:4000]}
        if ours != theirs:
            result["first_difference"] = first_difference(theirs, ours)
            if side("fdlibm", lambda out: reference(row, picard, out, options, "fdlibm"))[:2] == (port_code, ours):
                result.update(matched=True, normalised=sorted({*result["normalised"], "fdlibm-math"}))
        if options.keep:
            shutil.rmtree(kept(row, options) / "port", ignore_errors=True)
            shutil.copytree(Path(tmp) / "port", kept(row, options) / "port", symlinks=True)
    return result


def run(options):
    entries, picked = coverage_entries(), chosen(options)
    missing = sorted({s for i in picked for s, _ in i["copy"]
                      if s.startswith(CAPTURED) and not blob(options.inputs, s).exists()})
    if missing:
        print(f"{len(missing)} captured inputs are not in {options.inputs}, first {missing[0]}")
        return 1
    results = []
    with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        for result in pool.map(lambda i: replay(i, options, entries[i["tool"]]), picked):
            state = "match" if result["matched"] else "DIFFERS"
            if "fdlibm-math" in result.get("normalised", []):
                state += " with fdlibm's Math"
            if not result["reproduced"]:
                state += ", NOT REPRODUCED"
            print(f"{result['id']}: {state} (reference exit {result['reference_exit']}, port {result['port_exit']})", flush=True)
            results.append(result)
    Path(options.out).write_text(json.dumps({"shard": options.shard, "results": results}, indent=1) + "\n")
    print(f"replayed={len(results)} matched={sum(r['matched'] and r['reproduced'] for r in results)}")
    # A divergence is a finding; a side that never started is a broken shard.
    broken = (None, 125, 126, 127)
    return 1 if results and (all(r["reference_exit"] in broken for r in results)
                             or all(r["port_exit"] in broken for r in results)) else 0


def fold(results, tools):
    """Per tool: what Picard's tests ran, what was replayed, matched, and why the rest was not. A
    row the reference did not reproduce is `unreproduced`, never matched; `fdlibm` counts the matched
    ones whose reference ran with fdlibm's Math, and `normalised` lists the declared rules the tool's
    answers went through. A tool no test runs from its command line is `{}`."""
    data = json.loads(INVOCATIONS.read_text())
    excluded = exclusions()
    folded, unattributed = {}, []

    def entry(tool):
        return folded.setdefault(tool, {"extracted": 0, "replayed": 0, "matched": 0, "excluded": 0, "unextracted": 0,
                                        "inapplicable": 0, "diverged": [], "unreproduced": [], "normalised": []})

    for row in invocations():
        if row["tool"] in tools:
            entry(row["tool"])["extracted"] += 1
            entry(row["tool"])["excluded"] += row["id"] in excluded
    for missed in data["unextracted"]:
        tool = data["classes"].get(missed["id"].split("#")[0])
        if tool in tools:
            entry(tool)["inapplicable" if inapplicable(missed) else "unextracted"] += 1
        elif tool is None:
            unattributed.append(missed["id"])
    for result in results:
        found = entry(result["tool"])
        found["replayed"] += 1
        found["normalised"] = sorted({*found["normalised"], *result.get("normalised", [])})
        if not result.get("reproduced", True):
            found["unreproduced"].append(result["id"])
        elif result["matched"]:
            found["matched"] += 1
            if "fdlibm-math" in result.get("normalised", []):
                found["fdlibm"] = found.get("fdlibm", 0) + 1
        else:
            found["diverged"].append(result["id"])
    for found in folded.values():
        found["diverged"].sort()
        found["unreproduced"].sort()
    # No test class, or test classes that only call the tool's Java methods (ViewSamTest's
    # writeSamText, GtcToVcfTest's helpers): no command line to replay.
    for tool in sorted((set(data.get("untested", [])) | set(data["classes"].values())) & tools):
        folded.setdefault(tool, {})
    return {"source": data["source"], "tools": dict(sorted(folded.items())), "unattributed": sorted(unattributed)}


def merge(options):
    results = [r for path in options.shards for r in json.loads(Path(path).read_text())["results"]]
    MEASURED.write_text(json.dumps(fold(results, carried()), indent=1) + "\n")
    print(f"replayed={len(results)} matched={sum(r['matched'] and r.get('reproduced', True) for r in results)}")
    return 0


def compare(options):
    """Hold a CI replay to the committed measurement: a tool that matches fewer rows, or diverges on
    one it matched, fails with where the outputs part; one that does better asks for a re-freeze."""
    committed = json.loads(Path(options.committed).read_text()).get("tools", {})
    candidate = json.loads(Path(options.candidate).read_text()).get("tools", {})
    parts = {r["id"]: r.get("first_difference") for path in options.shards
             for r in json.loads(Path(path).read_text())["results"]}
    failures, gains = [], []
    for tool in sorted(set(committed) | set(candidate)):
        old, new = committed.get(tool, {}), candidate.get(tool, {})
        lost = sorted(set(new.get("diverged", []) + new.get("unreproduced", []))
                      - set(old.get("diverged", []) + old.get("unreproduced", [])))
        if new.get("matched", 0) < old.get("matched", 0) or lost:
            failures.append(f"{tool}: matched {old.get('matched', 0)} -> {new.get('matched', 0)}")
            failures += [f"  {i}: {json.dumps(parts.get(i))[:300]}" for i in lost]
        elif new != old:
            gains.append(f"{tool}: {json.dumps(old)} -> {json.dumps(new)}")
    for line in gains:
        print(f"re-freeze measured.json: {line}")
    for line in failures:
        print(line)
    return 1 if failures else 0


def check(options):
    """Without the oracle: the committed measurement is this extraction's, and every listed
    exclusion or inapplicable test names something the extraction holds."""
    committed = json.loads(MEASURED.read_text())
    data = json.loads(INVOCATIONS.read_text())
    ids, missed = {i["id"] for i in invocations()}, {m["id"] for m in data["unextracted"]}
    listed = json.loads(INAPPLICABLE.read_text())
    problems = [f"set-up.json: {e['id']} is no run's id" for e in json.loads(SET_UP.read_text())["rows"]
                if not any(re.fullmatch(e["id"], i) for i in ids)]
    problems += [f"picard-inapplicable.json: {i} is not an unextracted test" for i in listed["tests"] if i not in missed]
    problems += [f"picard-inapplicable.json: {i} is not an invocation" for i in listed["excluded"] if i not in ids]
    tools = carried()
    replayed = [{"id": i, "tool": tool, "matched": False, "reproduced": key == "diverged"}
                for tool, v in committed["tools"].items() for key in ("diverged", "unreproduced") for i in v.get(key, [])]
    expected = fold(replayed, tools)
    if committed.get("source") != expected["source"]:
        problems.append("measured.json was measured on another extraction than picard.json")
    for tool in sorted(set(committed["tools"]) | set(expected["tools"])):
        old, new = committed["tools"].get(tool), expected["tools"].get(tool)
        if old is None or new is None or bool(old) != bool(new):
            problems.append(f"{tool}: not the same in picard.json and measured.json")
            continue
        if not old:
            continue
        for key in ("extracted", "excluded", "unextracted", "inapplicable"):
            if old[key] != new[key]:
                problems.append(f"{tool}: {key} {old[key]} committed, {new[key]} from the sources")
        if old["replayed"] + old["excluded"] != old["extracted"]:
            problems.append(f"{tool}: {old['replayed']} replayed + {old['excluded']} excluded != {old['extracted']} extracted")
        if old["matched"] + len(old["diverged"]) + len(old["unreproduced"]) != old["replayed"]:
            problems.append(f"{tool}: matched + diverged + unreproduced != replayed")
    for line in problems:
        print(line)
    print(f"{len(committed['tools'])} tools, {len(problems)} problems")
    return 1 if problems else 0


def self_check():
    assert reproduced({}, 0) and not reproduced({}, 1) and reproduced({"expects_exception": True}, 1)
    assert not reproduced({"expects_exception": True, "expected_exit": 0}, 0)
    assert reproduced({"expected_exit": 1}, 2) and not reproduced({"expected_exit": 0}, 1)
    assert not reproduced({"unexpected_exit": 0}, 0) and reproduced({"unexpected_exit": 0}, 1)
    assert blob("/b", f"{CAPTURED}abc") == Path("/b/abc") and below(f"{OUT}/a/b") == below(f"{ROOT}/a/b") == "a/b"
    first = {"id": "T#t[0].0", "args": ["I=/a", "O=/b"], "expects_exception": True, "copy": [["x", "y"]], "mkdir": []}
    entry = {"set": {"O": "/c", "L": ["1", "2"]}, "move": {"/a": "/d"}, "delete": ["$O"], "expected_exit": 1, "after": r"T#t[\1].0"}
    second = amended(first, entry, re.fullmatch(r"T#t\[(\d)\]\.0", first["id"]), {first["id"]: first})
    assert second["args"] == ["I=/d", "O=/c", "L=1", "L=2"] and second["delete"] == ["/c"] and second["copy"] == []
    assert second["after"] is first and second["expected_exit"] == 1 and "expects_exception" not in second
    assert kept(first, argparse.Namespace(keep="/k")) != kept(second, argparse.Namespace(keep="/k"))
    with tempfile.TemporaryDirectory() as tmp:
        options = argparse.Namespace(keep=tmp)
        (kept(first, options) / "reference").mkdir(parents=True)
        (kept(first, options) / "reference.json").write_text('{"returncode": 0, "stdout": "", "stderr": ""}')
        for place_of in (kept(first, options) / "reference", Path(tmp)):
            (place_of / "l").symlink_to("/work/out/f")
        assert reference(first, None, Path(tmp), options).returncode == 0
    assert fasta_index(b">a x\nACGT\nAC\n>b\nA\n") == "a\t6\t5\t4\t5\nb\t1\t16\t1\t2\n"
    # One record of 40 bytes at 10, in blocks of 100 inflated bytes that two libraries deflated to 30 and to 28.
    index = [b"BAI\1", (1).to_bytes(4, "little"), (1).to_bytes(4, "little"), (4681).to_bytes(4, "little"), (1).to_bytes(4, "little")]
    two = [b"".join([*index, *(((at << 16) + 10).to_bytes(8, "little") for at in ends), bytes(4)]) for ends in ((30, 60), (28, 56))]
    ends = [bam_index(raw, {0: 0, size: 100, 2 * size: 200}) for raw, size in zip(two, (30, 28))]
    assert ends[0] == ends[1] != bam_index(two[0], {0: 0, 28: 100, 56: 200})
    notice = "INFO\t2026-01-01 00:00:00\tT\t\n\n********** NOTE: x\n********** \nhttps://y\n**********\n\n\nINFO\t2026-01-01 00:00:00\tT\tz\n"
    assert LEGACY_NOTICE.sub("", notice) == "INFO\t2026-01-01 00:00:00\tT\tz\n"
    assert pdf_pages(b"%PDF-1.4 /Type /Pages /MediaBox [0 0 504 504] /Type /Page\n/Type /Page\n") == "PDF pages=2 sizes=['0 0 504 504']"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    two = commands.add_parser("run")
    two.add_argument("--picard", required=True, help="the pinned Picard checkout, mounted read-only")
    two.add_argument("--inputs", required=True, help="the captured inputs, one file or directory per digest")
    two.add_argument("--port-dir", required=True, help="where every tool's port binary is, as the manifest names it")
    two.add_argument("--port-image", default=run_array.IMAGE, help="the image the port runs in, at the oracle's mounts")
    two.add_argument("--port-platform", default=run_array.PLATFORM)
    two.add_argument("--shard", default="0/1")
    two.add_argument("--jobs", type=int, default=2)
    two.add_argument("--tool", action="append")
    two.add_argument("--id", action="append")
    two.add_argument("--keep", help="a directory that keeps each row's outputs, and whose reference runs are not run again")
    two.add_argument("--out", default="picard-tests-shard.json")
    three = commands.add_parser("merge")
    three.add_argument("shards", nargs="+")
    compared = commands.add_parser("compare")
    compared.add_argument("committed")
    compared.add_argument("candidate")
    compared.add_argument("shards", nargs="*")
    commands.add_parser("check")
    options = parser.parse_args(argv)
    self_check()
    return {"run": run, "merge": merge, "compare": compare, "check": check}[options.command](options)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
