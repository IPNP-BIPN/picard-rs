/*
 * CollectMultipleMetrics under every METRIC_ACCUMULATION_LEVEL, taken from the reference.
 *
 * `CollectMultipleMetrics$Program.makeInstance` hands the levels to AlignmentSummary, InsertSize,
 * GcBias and RnaSeq and to no other program, so each of those four writes a row per sample,
 * library and read group, and the others write what they write without the levels. One run says
 * which is which: the default programs plus GcBias, QualityYield and SequencingArtifact, under
 * all four levels.
 *
 * The fixture is not built here. It is the four files under `levels/` beside this class: a SAM
 * with two samples, three libraries and four read groups, and its reference. Its reads were drawn
 * at random once, so no program could write them again; the dump emits the files as `input` rows,
 * which is what keeps the golden's copy and this directory's copy the same bytes.
 *
 * Output:
 *
 *     input\t<file name>\t<the fixture file, escaped>
 *     metrics\t<extension>\t<the metrics file without its # lines, escaped>
 *
 * Usage: CollectMultipleMetricsLevelsDump
 */

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

public class CollectMultipleMetricsLevelsDump {

    /** The harness directory as tools/conformance/run_suite.py mounts it. */
    static final Path FIXTURE = Path.of("/harness/levels");

    /** A metrics file without its `#` lines; the blank lines and the terminators stay. */
    static String withoutComments(final String text) {
        final StringBuilder kept = new StringBuilder();
        for (int at = 0; at < text.length(); ) {
            final int newline = text.indexOf('\n', at);
            final int end = newline < 0 ? text.length() : newline + 1;
            if (text.charAt(at) != '#') {
                kept.append(text, at, end);
            }
            at = end;
        }
        return kept.toString();
    }

    public static void main(final String[] args) throws Exception {
        final StringBuilder buf = CollectMultipleMetricsDump.buf;
        buf.append("# CollectMultipleMetrics under METRIC_ACCUMULATION_LEVEL=ALL_READS,SAMPLE,"
                + "LIBRARY,READ_GROUP, Picard 3.5.0.\n");
        buf.append("# input\tNAME\tTEXT: the fixture; metrics\tEXTENSION\tTEXT: Picard's file "
                + "without its # lines.\n");

        final Path dir = Files.createTempDirectory("multiplemetrics-levels");
        for (final String name : new String[]{"in.sam", "ref.fasta", "ref.fasta.fai", "ref.dict"}) {
            final String text = Files.readString(FIXTURE.resolve(name), StandardCharsets.UTF_8);
            Files.writeString(dir.resolve(name), text, StandardCharsets.UTF_8);
            CollectMultipleMetricsDump.emit("input", name, text);
        }

        final int code = new picard.analysis.CollectMultipleMetrics().instanceMain(new String[]{
                "I=" + dir.resolve("in.sam"), "O=" + dir.resolve("m"), "R=" + dir.resolve("ref.fasta"),
                "METRIC_ACCUMULATION_LEVEL=ALL_READS", "METRIC_ACCUMULATION_LEVEL=SAMPLE",
                "METRIC_ACCUMULATION_LEVEL=LIBRARY", "METRIC_ACCUMULATION_LEVEL=READ_GROUP",
                "PROGRAM=CollectGcBiasMetrics", "PROGRAM=CollectQualityYieldMetrics",
                "PROGRAM=CollectSequencingArtifactMetrics"});
        if (code != 0) {
            throw new IllegalStateException("CollectMultipleMetrics exited " + code);
        }

        final File[] written = dir.toFile().listFiles(
                (parent, name) -> name.startsWith("m.") && !name.endsWith(".pdf"));
        // `listFiles` returns the directory's own order, which is the filesystem's.
        Arrays.sort(written);
        for (final File file : written) {
            CollectMultipleMetricsDump.emit("metrics", file.getName().substring("m".length()),
                    withoutComments(Files.readString(file.toPath(), StandardCharsets.UTF_8)));
        }
        System.out.print(buf);
    }
}
