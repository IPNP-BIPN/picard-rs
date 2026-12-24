//! Conformance for `CollectVariantCallingMetrics` on an edge-case VCF against Picard 3.5.0.
//!
//! The golden prints the input VCF, the dbSNP one, and both tables, the detail rows in the order
//! the reference wrote them. The binary is run on the printed inputs and its tables compared whole:
//! which counter each site reaches (`VariantContext.getType()`, a half-called genotype being
//! MIXED, the dbSNP indel bitset covering a deletion's span) and the `HashMap` order of the rows.

use std::io::Read;

fn corpus() -> String {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join("collect_variant_calling_metrics_edge.txt.gz");
    let f = std::fs::File::open(&p).expect("corpus");
    let mut s = String::new();
    flate2::read::GzDecoder::new(f)
        .read_to_string(&mut s)
        .expect("corpus is gzip");
    s
}

fn field(text: &str, kind: &str, name: &str) -> String {
    let prefix = format!("{kind}\t{name}\t");
    let line = text
        .lines()
        .find(|line| line.starts_with(&prefix))
        .unwrap_or_else(|| panic!("{kind}/{name}"));
    line[prefix.len()..]
        .replace("\\n", "\n")
        .replace("\\t", "\t")
        .replace("\\\\", "\\")
}

fn table(text: &str) -> String {
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect::<Vec<_>>()
        .join("\n")
}

/// The detail rows of a run on `vcf`, against a dbSNP file with `known`'s records.
fn detail_rows(name: &str, vcf: &str, known: &str, arguments: &[&str]) -> Vec<String> {
    let dir = std::env::temp_dir().join(format!("cvcm-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    std::fs::write(file("in.vcf"), vcf).unwrap();
    std::fs::write(file("in.vcf.idx"), "").unwrap();
    std::fs::write(
        file("known.vcf"),
        format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{known}"),
    )
    .unwrap();
    let ran = std::process::Command::new(env!("CARGO_BIN_EXE_CollectVariantCallingMetrics"))
        .arg(format!("INPUT={}", file("in.vcf")))
        .arg(format!("DBSNP={}", file("known.vcf")))
        .arg(format!("OUTPUT={}", file("out")))
        .args(arguments)
        .output()
        .unwrap();
    assert!(ran.status.success(), "{ran:?}");
    let detail = std::fs::read_to_string(file("out.variant_calling_detail_metrics")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let rows = table(&detail);
    rows.lines().skip(1).map(str::to_string).collect()
}

const HEADER: &str = "##fileformat=VCFv4.2\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    ##FORMAT=<ID=AD,Number=.,Type=Integer,Description=\"Allele depths\">\n\
    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
    ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
    ##contig=<ID=1,length=249250621>\n";

/// `GvcfMetricAccumulator.accumulate` counts a site by the alleles its one sample is called with
/// (GvcfMetricAccumulator.java:61), so `<NON_REF>` makes no site symbolic. The sites are the 27
/// variant ones of Picard's own `mini_gvcf.vcf` and one of its blocks, and the row is the one
/// Picard 3.5.0 writes for that file.
#[test]
fn a_gvcf_is_counted_by_the_alleles_its_sample_has() {
    let sites = "14673 G C 0/1 7,23,0 0;14677 G A 0/1 22,4,0 0;14699 C G 0/1 12,6,0 99;\
        14907 A G 1/1 1,82,0 99;14930 A G 1/1 0,80,0 99;15015 G C 0/1 28,4,0 13;\
        15045 C T 0/1 29,4,0 15;15118 A G 0/1 16,46,0 99;15211 T G 1/1 1,65,0 99;\
        15274 A T 1/1 0,38,0 99;881627 G A 1/1 0,39,0 99;882803 A G 1/1 0,45,0 99;\
        883625 A G 1/1 0,28,0 84;883899 T G 0/1 17,18,0 99;\
        884091 C CACCCTGGTCCCCCTGGTCCCTTTGGCCCTGCACCTGGCTGG 1/1 0,37,0 87;\
        884426 A AACAGCAAAG 1/1 0,19,0 51;884551 GAGAA G 1/1 0,35,0 99;884767 G A 0/1 28,23,0 99;\
        884815 A G 1/1 0,53,0 99;885676 C A 1/1 0,49,0 99;885689 G A 1/1 0,50,0 99;\
        885699 A G 1/1 0,51,0 99;886006 T C 1/1 0,34,0 99;886049 ACAG A 1/1 0,39,0 99;\
        886179 CA C 1/1 0,29,0 99;886182 TG T 1/1 0,33,0 99;886186 C CAG 1/1 0,33,0 99";
    let mut vcf = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n\
         1\t14565\t.\tC\t<NON_REF>\t.\t.\tEND=14573\tGT:AD:GQ\t0/0:20,0:20\n"
    );
    for site in sites.split(';') {
        let [at, reference, alternate, called, depths, quality] =
            site.split_whitespace().collect::<Vec<_>>()[..]
        else {
            panic!("{site}")
        };
        vcf += &format!(
            "1\t{at}\t.\t{reference}\t{alternate},<NON_REF>\t50\t.\t.\tGT:AD:GQ\t\
             {called}:{depths}:{quality}\n"
        );
    }
    let known = "1\t881627\t.\tG\tA\t50\tPASS\t.\n";
    assert_eq!(
        detail_rows("gvcf", &vcf, known, &["GVCF_INPUT=true"]),
        [
            "NA12878\t0.421053\t0.074074\t2\t287\t20\t1\t19\t0\t0.05\t0\t1.714286\t7\t7\t0\t0\t0\t0\t\
             0.75\t0\t0\t0\t0\t0.554007\t8"
        ]
    );
}

/// The rows leave the accumulator's `HashMap` for the one `Result.merge` groups them in
/// (CallingMetricAccumulator.java:71), which gives two samples of one bucket the other order. The
/// samples are the fifty of Picard's `mini.vcf`, and the order that of the rows it writes for it.
#[test]
fn the_rows_have_been_through_two_hash_maps() {
    let samples = "HG00116 HG00123 HG00158 HG00160 HG00265 HG00311 HG00371 HG00380 HG00404 \
        HG00551 HG00610 HG00628 HG00635 HG01048 HG01079 HG01094 HG01247 HG01256 HG01260 HG01461 \
        HG01488 NA06989 NA11918 NA11919 NA12341 NA18510 NA18520 NA18522 NA18574 NA18634 NA18867 \
        NA18960 NA18986 NA19004 NA19067 NA19092 NA19102 NA19474 NA19675 NA19703 NA19711 NA19725 \
        NA19819 NA19908 NA19920 NA20787 NA20798 NA20801 NA20803 NA20805";
    let samples: Vec<&str> = samples.split_whitespace().collect();
    let vcf = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n\
         1\t100\t.\tA\tG\t50\t.\t.\tGT{}\n",
        samples.join("\t"),
        "\t0/1".repeat(samples.len())
    );
    let rows = detail_rows("order", &vcf, "1\t9\t.\tA\tG\t50\tPASS\t.\n", &[]);
    let order: Vec<&str> = rows.iter().map(|r| r.split('\t').next().unwrap()).collect();
    assert_eq!(order.len(), samples.len());
    assert_eq!(
        order[..33].join(" "),
        "NA20801 NA20803 NA20805 NA18960 NA18520 NA18522 NA12341 HG01260 HG01461 HG00371 NA19092 HG00610 \
         NA19703 NA18574 NA19102 NA19067 NA20798 NA06989 HG01094 HG00160 HG00123 HG01256 HG00404 \
         NA19819 NA18986 NA19711 NA18867 NA19675 NA19474 NA20787 HG01488 HG01048 HG01247"
    );
}

#[test]
fn the_edge_cases_match_the_reference() {
    let golden = corpus();
    let dir = std::env::temp_dir().join(format!("cvcm-edge-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("in.vcf");
    let dbsnp = dir.join("dbsnp.vcf");
    std::fs::write(&input, field(&golden, "in", "edge")).unwrap();
    std::fs::write(&dbsnp, field(&golden, "in", "dbsnp")).unwrap();
    // The binary only asks that an index exist, as the reference's processor does.
    std::fs::write(dir.join("in.vcf.idx"), b"").unwrap();
    let out = dir.join("out");
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_CollectVariantCallingMetrics"))
        .arg(format!("I={}", input.display()))
        .arg(format!("DBSNP={}", dbsnp.display()))
        .arg(format!("O={}", out.display()))
        .status()
        .unwrap();
    assert!(status.success());
    for (kind, extension) in [
        ("detail", "variant_calling_detail_metrics"),
        ("summary", "variant_calling_summary_metrics"),
    ] {
        let written = std::fs::read_to_string(format!("{}.{extension}", out.display())).unwrap();
        assert_eq!(table(&written), field(&golden, kind, "edge"), "{kind}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
