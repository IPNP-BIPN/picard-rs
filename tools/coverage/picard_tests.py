#!/usr/bin/env python3
"""Replay Picard 3.5.0's own tests on both sides: the `tests` criterion of the Picard tools.

`picard_tests/picard.json` is gatk-rs's extraction (`tools/coverage/picard_tests.py extract` on
its branch), vendored as is: every tool run Picard's `src/test/java` makes, read statically where
the sources can be followed and taken from a capture of Picard's own Gradle test run where a test
builds its input in Java (`SamFileTester`, `SAMRecordSetBuilder`). gatk-rs replays the 17 Picard
tools it carries under `gatk <Tool>`; this replays every tool picard-rs's manifest names, against
`java -jar picard.jar <Tool>` in the oracle image and against the port, with `test_resources.py`'s
runners for the reference (`java -jar picard.jar` in the oracle image at `/work/fixtures` + `/work/out`)
and the port run in a container at the same mounts and working directory, so no path differs.

Each invocation is replayed on its own. What the test made before the tool ran is made once, then
copied to both sides, so a date or a hash order in it is not compared: the directories and empty
files it created, the inputs it built in Java (`copy`, from the captured blobs) and the earlier
tool runs it chained (`before`, by the reference jar). A row whose reference does not do what the
test expects of it (`expected_exit`, `unexpected_exit`, `expects_exception`; zero against non-zero)
did not run what the test ran, and is `unreproduced`, never matched.

    # the captured blobs, by content digest (a release asset; see the workflow's job)
    python3 tools/coverage/picard_tests.py run --picard picard-src --inputs picard-inputs \
        --port-dir target/release --shard 0/16
    python3 tools/coverage/picard_tests.py merge shard-*.json      # -> picard_tests/measured.json
    python3 tools/coverage/picard_tests.py compare committed.json picard_tests/measured.json shard-*.json
    python3 tools/coverage/picard_tests.py check                   # no oracle: counts vs. picard.json
"""

import argparse
import concurrent.futures
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_array  # noqa: E402
import test_resources as tr  # noqa: E402

DATA = HERE / "picard_tests"
INVOCATIONS = DATA / "picard.json"
INAPPLICABLE = DATA / "picard-inapplicable.json"
MEASURED = DATA / "measured.json"


def reproduced(invocation, exit_code):
    """Whether the reference did what the test expects of it. Only zero against non-zero is
    compared: a test that asserts a return of 1 accepts any refusal."""
    if invocation.get("expects_exception"):
        return exit_code != 0
    if "expected_exit" in invocation:
        return (exit_code == 0) == (invocation["expected_exit"] == 0)
    if "unexpected_exit" in invocation:
        return (exit_code == 0) != (invocation["unexpected_exit"] == 0)
    return exit_code == 0


def inapplicable(missed):
    if missed["reason"].startswith(("disabled (", "reads a bucket (")):
        return missed["reason"]
    return json.loads(INAPPLICABLE.read_text())["tests"].get(missed["id"])


def exclusions():
    return json.loads(INAPPLICABLE.read_text()).get("excluded", {})


def carried():
    return set(tr.coverage_entries())


def chosen(options):
    data = json.loads(INVOCATIONS.read_text())
    tools, excluded = carried(), exclusions()
    picked = [i for i in data["invocations"] if i["tool"] in tools and i["id"] not in excluded
              and (not options.tool or i["tool"] in options.tool)
              and (not options.id or i["id"] in options.id)]
    index, count = (int(x) for x in options.shard.split("/"))
    return picked[index::count]


def blob(inputs, source):
    """A captured input, named in picard.json under the mount (`/work/fixtures/replay-inputs/<digest>`)."""
    return Path(inputs) / source.rsplit("/", 1)[1]


def writable(invocation, picard, base):
    """The invocation with a private copy of each input the tool asks to write before it reads it
    (`$writable`, as the arrays do): Picard's tests own their checkout, the replay's is read-only."""
    names = {n.lstrip("-") for n in run_array.tool_extras(invocation["tool"])[0]}
    args = []
    for token in invocation["args"]:
        name, sep, value = token.partition("=")
        if sep and name in names and value.startswith(f"{tr.ROOT}/"):
            (base / "inputs").mkdir(exist_ok=True)
            copy = base / "inputs" / Path(value).name
            shutil.copyfile(Path(picard) / value[len(tr.ROOT) + 1:], copy)
            copy.chmod(0o644)
            token = f"{name}={tr.OUT}/inputs/{copy.name}"
        args.append(token)
    return {**invocation, "args": args}


def set_up(invocation, picard, inputs, base):
    """What the test had made before the tool ran, in `base`, once for both sides."""
    # shortcut: a path the extraction left relative (a class fixture's file) is not made; the row
    # comes out unreproduced, which is what it is until the extraction places it.
    tr.prepare({k: [p for p in invocation[k] if p.startswith(f"{tr.OUT}/")] for k in ("mkdir", "touch")}, base)
    for source, target in invocation.get("copy", []):
        made = base / target[len(tr.OUT) + 1:]
        made.parent.mkdir(parents=True, exist_ok=True)
        if blob(inputs, source).is_dir():
            shutil.copytree(blob(inputs, source), made, dirs_exist_ok=True)
        else:
            shutil.copyfile(blob(inputs, source), made)
    if invocation.get("before"):
        # The test's earlier runs, by the reference jar in one container; what they print is not
        # this row's answer, and one that fails leaves what the test's own run would have found.
        earlier = "".join(f"java -jar $PICARD_JAR {shlex.quote(step['tool'])} "
                          f"{' '.join(shlex.quote(a) for a in step['args'])} >/dev/null 2>&1; "
                          for step in invocation["before"])
        container = f"picard-rs-before-{os.getpid()}-{os.urandom(4).hex()}"
        run_array.run_captured([
            "docker", "run", "--rm", "--name", container, "--platform", run_array.PLATFORM,
            "-v", f"{picard}:{tr.ROOT}:ro", "-v", f"{base}:{tr.OUT}", "-w", tr.ROOT, run_array.IMAGE,
            earlier + "true"], side="reference", container=container)


def kept(invocation, options):
    return Path(options.keep) / invocation["id"].replace("/", "_") if options.keep else None


def reference(invocation, picard, out_dir, entry, options):
    """The reference's run or, with `--keep`, the one an earlier replay of this row kept there."""
    store = kept(invocation, options)
    if store and (store / "run.json").exists():
        shutil.copytree(store / "reference", out_dir, symlinks=True, dirs_exist_ok=True)
        return subprocess.CompletedProcess([], **json.loads((store / "run.json").read_text())), lambda text: text
    result, back = tr.oracle(invocation, picard, out_dir, entry)
    if store:
        shutil.copytree(out_dir, store / "reference", symlinks=True)
        (store / "run.json").write_text(json.dumps({k: getattr(result, k) for k in ("returncode", "stdout", "stderr")}))
    return result, back


def port(invocation, picard, out_dir, entry, options):
    """The port in a container at the reference's mounts, with the reference's working directory:
    every path it prints or writes, a BAM's `@PG CL` inside BGZF blocks included, is the one the
    reference printed or wrote, so nothing is mapped back."""
    cli = " ".join(shlex.quote(t) for t in invocation["args"])
    container = f"picard-rs-port-{os.getpid()}-{os.urandom(4).hex()}"
    result = run_array.run_captured([
        "docker", "run", "--rm", "--name", container, "--platform", options.port_platform,
        "-v", f"{picard}:{tr.ROOT}:ro", "-v", f"{out_dir}:{tr.OUT}",
        "-v", f"{Path(options.port_dir).resolve()}:/work/bin:ro", "-w", tr.ROOT,
        "--entrypoint", "/bin/sh", options.port_image, "-c", f"/work/bin/{shlex.quote(entry['port'])} {cli}",
    ], container=container)
    return result, lambda text: text


def replay(invocation, options, entry):
    picard, inputs = Path(options.picard).resolve(), Path(options.inputs).resolve()
    with tr.scratch_dir("picard-tests-") as tmp:
        base, theirs, ours = Path(tmp) / "base", Path(tmp) / "reference", Path(tmp) / "port"
        base.mkdir()
        set_up(invocation, picard, inputs, base)
        invocation = writable(invocation, picard, base)
        shutil.copytree(base, theirs, symlinks=True)
        shutil.copytree(base, ours, symlinks=True)
        code, reference_answer = tr.side_answer(
            lambda: reference(invocation, picard, theirs, entry, options), invocation, theirs, entry)
        port_code, answer = tr.side_answer(lambda: port(invocation, picard, ours, entry, options), invocation, ours, entry)
        if options.keep:
            shutil.rmtree(kept(invocation, options) / "port", ignore_errors=True)
            shutil.copytree(ours, kept(invocation, options) / "port", symlinks=True)
    result = {"id": invocation["id"], "tool": invocation["tool"], "reference_exit": code, "port_exit": port_code,
              "matched": answer == reference_answer, "reproduced": reproduced(invocation, code),
              "reference": reference_answer[:4000], "port": answer[:4000]}
    if answer != reference_answer:
        # `canonical` escapes a metrics file's newlines: part the answers on both.
        result["first_difference"] = tr.first_difference(reference_answer.replace("\\n", "\n"), answer.replace("\\n", "\n"))
    return result


def run(options):
    entries, picked = tr.coverage_entries(), chosen(options)
    missing = sorted({s for i in picked for s, _ in i.get("copy", []) if not blob(options.inputs, s).exists()})
    if missing:
        print(f"{len(missing)} captured inputs are not in {options.inputs}, first {missing[0]}")
        return 1
    results = []
    with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
        for result in pool.map(lambda i: replay(i, options, entries[i["tool"]]), picked):
            state = "match" if result["matched"] else "DIFFERS"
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
    row the reference did not reproduce is `unreproduced`, never matched. A tool no test runs from
    its command line is `{}`."""
    data = json.loads(INVOCATIONS.read_text())
    excluded = exclusions()
    folded, unattributed = {}, []

    def entry(tool):
        return folded.setdefault(tool, {"extracted": 0, "replayed": 0, "matched": 0, "excluded": 0, "unextracted": 0,
                                        "inapplicable": 0, "diverged": [], "unreproduced": []})

    for invocation in data["invocations"]:
        if invocation["tool"] in tools:
            entry(invocation["tool"])["extracted"] += 1
            entry(invocation["tool"])["excluded"] += invocation["id"] in excluded
    for missed in data["unextracted"]:
        tool = data["classes"].get(missed["id"].split("#")[0])
        if tool in tools:
            entry(tool)["inapplicable" if inapplicable(missed) else "unextracted"] += 1
        elif tool is None:
            unattributed.append(missed["id"])
    for result in results:
        found = entry(result["tool"])
        found["replayed"] += 1
        if not result.get("reproduced", True):
            found["unreproduced"].append(result["id"])
        elif result["matched"]:
            found["matched"] += 1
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
    ids, missed = {i["id"] for i in data["invocations"]}, {m["id"] for m in data["unextracted"]}
    listed = json.loads(INAPPLICABLE.read_text())
    problems = [f"picard-inapplicable.json: {i} is not an unextracted test" for i in listed["tests"] if i not in missed]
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
    assert blob("/b", f"{tr.ROOT}/replay-inputs/abc") == Path("/b/abc")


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
