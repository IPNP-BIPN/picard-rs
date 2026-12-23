//! A VCF whose header does not parse, as an empty one's does not: what
//! `TribbleIndexedFeatureReader.readHeader` (line 281) throws, whether the VCF has an index or not.
//! The expected answers are Picard 3.5.0's.

mod common;

#[test]
fn a_header_that_does_not_parse_is_refused_before_a_missing_index() {
    let dir = std::env::temp_dir().join(format!("picard-rs-vcf-header-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str, text: &str| {
        std::fs::write(dir.join(name), text).unwrap();
        dir.join(name).display().to_string()
    };
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
    let good = file("good.vcf", &format!("##fileformat=VCFv4.2\n{columns}"));
    let typeless = format!("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1>\n{columns}");
    let cases = [
        (
            file("empty.vcf", ""),
            "Your input file has a malformed header: We never saw the required CHROM header line \
             (starting with one #) for the input VCF file",
        ),
        (
            file("typeless.vcf", &typeless),
            "null is not a valid type in the VCF specification (note that types are \
             case-sensitive)",
        ),
    ];
    let reference = file("ref.fasta", ">chr1\nACGTACGT\n");
    let sam = file(
        "in.sam",
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:8\n@RG\tID:g\tSM:s\n",
    );
    file("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:8\n");
    let dbsnp = format!("DBSNP={good}");
    let trios = format!("TRIOS={}", file("t.ped", "f\tc\ta\tb\t1\t1\n"));
    let tools: [(&str, &str, Vec<String>); 6] = [
        (env!("CARGO_BIN_EXE_SortVcf"), "INPUT", vec![]),
        (env!("CARGO_BIN_EXE_VcfFormatConverter"), "INPUT", vec![]),
        (
            env!("CARGO_BIN_EXE_CollectVariantCallingMetrics"),
            "INPUT",
            vec![dbsnp.clone()],
        ),
        (
            env!("CARGO_BIN_EXE_CollectArraysVariantCallingMetrics"),
            "INPUT",
            vec![dbsnp],
        ),
        (
            env!("CARGO_BIN_EXE_FindMendelianViolations"),
            "INPUT",
            vec![trios],
        ),
        (
            env!("CARGO_BIN_EXE_CollectSamErrorMetrics"),
            "VCF",
            vec![
                format!("INPUT={sam}"),
                format!("REFERENCE_SEQUENCE={reference}"),
            ],
        ),
    ];
    for (tool, name, more) in tools {
        let refusal = |vcf: &str| {
            let mut argv = vec![
                format!("{name}={vcf}"),
                format!("OUTPUT={}", dir.join("out.vcf").display()),
            ];
            argv.extend(more.clone());
            let ran = common::run(tool, &argv);
            assert_eq!(ran.code, 1, "{tool}: {}", ran.said);
            ran.said.lines().last().unwrap().to_string()
        };
        for (vcf, why) in &cases {
            let expected = format!(
                "Exception in thread \"main\" \
                 htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to parse header with \
                 error: {why}, for input source: file://{vcf}"
            );
            assert_eq!(refusal(vcf), expected, "{tool}");
        }
        if !tool.ends_with("SortVcf") {
            let expected = format!(
                "Exception in thread \"main\" htsjdk.tribble.TribbleException: An index is \
                 required, but none found with file ending .idx, for input source: file://{good}"
            );
            assert_eq!(refusal(&good), expected, "{tool}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
