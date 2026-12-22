#!/usr/bin/env python3
"""Check that every ported symbol comes from a licence-compatible source.

Decision 0014: `crates/jmath/src/exp.rs` was a line-by-line transcription of
`macroAssembler_x86_exp.cpp`, which is GPL2-only, published in an MIT crate. It was found by
reading the module headers eleven commits after it was merged. This makes that reading
mechanical, so the next one fails CI instead.

The rule: a symbol is portable into this program only if it comes from the pinned htsjdk,
Picard or GATK clones, all of which are MIT or Apache 2.0. Anything reached through the JDK is
GPL2 and is not portable, whatever the Classpath Exception says about linking.
"""

import re
import sys
from pathlib import Path

# Package prefixes that are safe to port from, with the licence that makes them safe.
ALLOWED = {
    # Fully-qualified class names, and the bare repository names used in module headers that
    # cite a whole file rather than one symbol.
    "htsjdk": "htsjdk, MIT",
    "picard": "Picard, MIT",
    "org.broadinstitute.hellbender": "GATK, Apache 2.0",
    # Picard's own dependency, and the source of the statistics the fingerprint metrics report.
    "org.apache.commons.math3": "Commons Math 3.5, Apache 2.0",
    # The argument parser of Picard's command line, and the library that tells its options from
    # their values. Both permissive; their notices are in THIRD-PARTY-NOTICES.
    "org.broadinstitute.barclay": "Barclay 5.0.0, BSD 3-Clause",
    "joptsimple": "jopt-simple 5.0.3, MIT",
}

# Anything matching these is GPL2 and must not be transcribed. Listed explicitly rather than
# as "not allowed", so a new source has to be classified deliberately.
FORBIDDEN = {
    "openjdk": "OpenJDK, GPL2",
    "jdk/src": "OpenJDK, GPL2",
    "hotspot": "HotSpot, GPL2 only, no Classpath Exception",
    "java.lang.": "JDK class library, GPL2",
    "java.util.": "JDK class library, GPL2",
    "java.text.": "JDK class library, GPL2",
    "java.math.": "JDK class library, GPL2",
}

CLAIM = re.compile(r"Ported from\s+`?([^\s`,]+)")
# Every backticked name in a claim's sentence, not only the first: "Ported from `htsjdk.X` ..., and
# from `java.util.Y`'s small-array path" names two sources, and the second is the one that matters.
NAMED = re.compile(r"`([^`\s]+)`")
SENTENCE_END = re.compile(r"\.(?:\s|$)")
# A comment that says it copies an implementation, rather than ports a specification or a measured
# behaviour. Next to a JDK name, that is a transcription of GPL2 code whatever the claim line says.
# "cannot be transcribed" and "may not be transcribed" are the opposite claim, so "be" is excluded.
COPIED = re.compile(
    r"(?<!be )\btranscribed\b|step for step|comparison for comparison|this is that code", re.I
)
# JDK-private names, which only reading the JDK's source can put in a comment.
JDK_PRIVATE = re.compile(
    r"\b(siftUp\w*|siftDown\w*|TimSort|countRunAndMakeAscending|binarySort|DoubleConsts|"
    r"computeFinalSum|tableSizeFor|treeifyBin|velvel|JDK-\d+)\b"
)
COMMENT = re.compile(r"^\s*//[/!]?\s?(.*)$")


def paragraphs(text):
    """Comment paragraphs as (first line number, the lines joined), split at blank lines and code."""
    para, start = [], 0
    for line_no, line in enumerate(text.splitlines(), 1):
        m = COMMENT.match(line)
        body = m.group(1).strip() if m else ""
        if body:
            start = start if para else line_no
            para.append(body)
        elif para:
            yield start, " ".join(para)
            para = []
    if para:
        yield start, " ".join(para)


def copied_from_the_jdk(text):
    """(line, why) for each claim naming a JDK source after its first, and each comment that says
    it copies code beside a JDK name."""
    found = []
    for start, para in paragraphs(text):
        for claim in CLAIM.finditer(para):
            sentence = SENTENCE_END.split(para[claim.start():], 1)[0]
            # What follows ", which" or ", that" describes a source rather than naming one:
            # "Ported from `fdlibm/e_exp.c`, which is what `java.lang.StrictMath.exp` is specified to be".
            sentence = re.split(r",\s+(?:which|that)\b", sentence, maxsplit=1)[0]
            for name in NAMED.findall(sentence):
                bad = next((w for w in FORBIDDEN if w in name.lower()), None)
                if bad:
                    found.append((start, name, FORBIDDEN[bad] + ", named in a Ported-from claim"))
        if COPIED.search(para):
            jdk = [n for n in NAMED.findall(para) if n.startswith("java.")]
            jdk += JDK_PRIVATE.findall(para)
            if jdk:
                found.append((start, jdk[0], "a comment says it copies code, beside a JDK name"))
    return found


def main(roots) -> int:
    violations, checked = [], 0
    for root in roots:
        for path in sorted(Path(root).rglob("*.rs")):
            text = path.read_text(errors="replace")
            for line_no, line in enumerate(text.splitlines(), 1):
                m = CLAIM.search(line)
                if not m:
                    continue
                source = m.group(1)
                checked += 1
                lowered = source.lower()
                bad = next((w for w in FORBIDDEN if w in lowered), None)
                if bad:
                    violations.append(
                        (path, line_no, source, FORBIDDEN[bad])
                    )
                    continue
                # Case-insensitive: module headers cite "Picard 3.4.0" in prose and
                # "picard.analysis.X" as a symbol, and both are the same permissive source.
                if not any(lowered.startswith(a.lower()) for a in ALLOWED):
                    violations.append(
                        (path, line_no, source, "unclassified source; add it to ALLOWED "
                         "or FORBIDDEN in this script after checking its licence")
                    )

            for line_no, source, why in copied_from_the_jdk(text):
                violations.append((path, line_no, source, why))
    print(f"checked {checked} `Ported from` claims")
    for path, line_no, source, why in violations:
        print(f"  {path}:{line_no}: {source}\n      -> {why}")
    if violations:
        print(f"\n{len(violations)} provenance violations. See decision 0014.")
        return 1
    print("all claims resolve to a licence-compatible source")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["crates"]))
