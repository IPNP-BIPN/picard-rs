import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecordSetBuilder;
import htsjdk.samtools.SAMTextHeaderCodec;
import htsjdk.samtools.util.BufferedLineReader;
import htsjdk.variant.utils.SAMSequenceDictionaryExtractor;

import java.io.File;
import java.io.FileInputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * The inputs that four of Picard 3.5.0's test classes build in Java before the tool runs and that
 * the capture does not hold. Each method is the named test's own set-up, on the same htsjdk
 * classes (SAMRecordSetBuilder is seeded, so its reads are the same on every run).
 *
 * java -cp $PICARD_JAR MakeInputs.java TEST-CLASS FILE [ARGUMENT...]; set-up.json names the rows.
 */
public class MakeInputs {
    public static void main(final String[] args) throws Exception {
        final Path out = Path.of(args[1]);
        switch (args[0]) {
            case "FilterSamReadsTest": filterSamReads(out.toFile()); break;
            case "CollectMultipleMetricsTest": multipleMetrics(out.toFile(), Path.of(args[2])); break;
            case "CollectWgsMetricsWithNonZeroCoverageTest": nonZeroCoverage(out.toFile(), Path.of(args[2]), args[3]); break;
            case "CheckIlluminaDirectoryTest":
                final List<Integer> tiles = Arrays.stream(args[5].split(",")).map(Integer::valueOf).toList();
                illuminaRun(out, Integer.parseInt(args[2]), List.of(args[3].split(",")), Integer.parseInt(args[4]), tiles,
                        args.length == 6);
                break;
            default: throw new IllegalArgumentException(args[0]);
        }
    }

    /** FilterSamReadsTest.java:60-68 and 94-100. */
    private static void filterSamReads(final File out) {
        final SAMRecordSetBuilder builder = new SAMRecordSetBuilder();
        builder.setReadLength(151);
        builder.addPair("mapped_pair_chr1", 0, 1, 151);
        builder.addPair("mapped_pair_chr2", 1, 1, 151);
        builder.addPair("prove_one_of_pair", 0, 1000, 1000);
        builder.addPair("one_of_pair", 0, 1, 1000);
        write(new SAMFileWriterFactory().setCreateIndex(true).makeSAMWriter(builder.getHeader(), false, out), builder);
    }

    /** CollectMultipleMetricsTest.java:623-698: three read groups of 100 pairs each. */
    private static void multipleMetrics(final File out, final Path dictionary) throws Exception {
        final SAMFileHeader header = new SAMTextHeaderCodec().decode(
                new BufferedLineReader(new FileInputStream(dictionary.toFile())), dictionary.toString());
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final SAMRecordSetBuilder[] builders = new SAMRecordSetBuilder[3];
        for (int id = 1; id <= 3; id++) {
            final SAMRecordSetBuilder builder = new SAMRecordSetBuilder(true, SAMFileHeader.SortOrder.coordinate);
            final SAMReadGroupRecord group = readGroup("TestReadGroup" + id, id == 3 ? "TestSample2" : "TestSample1", "TestLibrary" + id);
            header.addReadGroup(group);
            builder.setReadGroup(group);
            builder.setUseNmFlag(true);
            builder.setHeader(header);
            final Random random = new Random(5);
            for (int i = 0; i < 100; i++) {
                final int start = random.nextInt(15000) + 1;
                builder.addPair("TESTBARCODE:" + id + ":" + i, 0, start + id, start + id + 99);
            }
            builders[id - 1] = builder;
        }
        write(new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, false, out), builders);
    }

    /** CollectWgsMetricsWithNonZeroCoverageTest.java, testNoCoverage and testPoorQualityBases, on CollectWgsMetricsTestUtils.java:78-107. */
    private static void nonZeroCoverage(final File out, final Path reference, final String test) {
        final SAMFileHeader header = new SAMFileHeader(SAMSequenceDictionaryExtractor.extractDictionary(reference));
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final SAMReadGroupRecord group = readGroup("TestReadGroup1", "TestSample1", "TestLibrary1");
        header.addReadGroup(group);
        final SAMRecordSetBuilder builder = new SAMRecordSetBuilder(true, SAMFileHeader.SortOrder.coordinate, true, 100);
        builder.setReadGroup(group);
        builder.setUseNmFlag(true);
        builder.setHeader(header);
        builder.setReadLength(10);
        final boolean unmapped = test.equals("testNoCoverage");
        final List<String> names = unmapped ? List.of("query:") : List.of("GreatBQRead:", "PoorBQRead:");
        for (final String name : names) {
            for (int i = 0; i < 3; i++) {
                builder.addPair(name + i, 0, 1, 30, unmapped, unmapped, "10M", "10M", false, true, name.equals("PoorBQRead:") ? 10 : 60);
            }
        }
        write(new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(builder.getHeader(), false, out), builder);
    }

    /**
     * The run directory of CheckIlluminaDirectoryTest.java:69-147 around BaseCalls, with IlluminaFileUtilTest.java:560-665's
     * files of 14 bytes in the named formats, cycles 1 to `last`, and an InterOp file that names the lane's tiles and, unless
     * the test is a symlink one, those of the lanes beside it.
     */
    private static void illuminaRun(final Path baseCalls, final int lane, final List<String> formats, final int last,
                                    final List<Integer> tiles, final boolean lanesBeside) throws Exception {
        final Path intensities = baseCalls.getParent();
        final Path run = intensities.getParent().getParent();
        final String laneDir = String.format("L%03d", lane);
        final byte[] content = new byte[14];
        content[0] = 10;
        for (final int tile : tiles) {
            for (final String format : formats) {
                switch (format) {
                    case "Bcl":
                        for (int cycle = 1; cycle <= last; cycle++) {
                            put(baseCalls.resolve(laneDir + "/C" + cycle + ".1/s_" + lane + "_" + tile + ".bcl"), content);
                        }
                        break;
                    case "Filter": put(baseCalls.resolve(laneDir + String.format("/s_%d_%04d.filter", lane, tile)), content); break;
                    case "Locs": put(intensities.resolve(laneDir + "/s_" + lane + "_" + tile + ".locs"), content); break;
                    case "Pos": put(intensities.resolve("s_" + lane + "_" + tile + "_pos.txt"), content); break;
                    default: throw new IllegalArgumentException(format);
                }
            }
        }
        final int[] lanes = lanesBeside ? new int[]{lane - 1, lane, lane + 1} : new int[]{lane};
        final ByteBuffer metrics = ByteBuffer.allocate(2 + 10 * (lanes.length == 3 ? 3 + 2 * tiles.size() : tiles.size()));
        metrics.order(ByteOrder.LITTLE_ENDIAN).put((byte) 2).put((byte) 10);
        for (final int number : lanes) {
            for (final int tile : number < lane ? List.of(1, 2, 3) : tiles) {
                metrics.putShort((short) number).putShort((short) tile).putShort((short) 0).putFloat(0F);
            }
        }
        put(run.resolve("InterOp/TileMetricsOut.bin"), metrics.array());
    }

    private static SAMReadGroupRecord readGroup(final String id, final String sample, final String library) {
        final SAMReadGroupRecord group = new SAMReadGroupRecord(id);
        group.setSample(sample);
        group.setPlatform("ILLUMINA");
        group.setLibrary(library);
        group.setPlatformUnit(id);
        return group;
    }

    private static void write(final SAMFileWriter writer, final SAMRecordSetBuilder... builders) {
        for (final SAMRecordSetBuilder builder : builders) {
            builder.forEach(writer::addAlignment);
        }
        writer.close();
    }

    private static void put(final Path file, final byte[] content) throws Exception {
        Files.createDirectories(file.getParent());
        Files.write(file, content);
    }
}
