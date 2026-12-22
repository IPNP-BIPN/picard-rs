//! `FixVcfHeader` without `HEADER`: the order of the dictionary in the index it writes.

mod common;

/// `FixVcfHeader.java:193` gathers the header's lines in a `HashSet`, so the contigs of the header
/// it makes, and the `DICT:` properties of its index, come in that set's order. The contigs are
/// those of Picard's `FixVcfHeaderTest/input.vcf`, less the unplaced ones, in as many lines, and
/// the order is that of the index Picard 3.5.0 writes for it.
#[test]
fn the_dictionary_of_the_index_is_in_the_hash_set_s_order() {
    let contigs = [
        "1:249250621",
        "2:243199373",
        "3:198022430",
        "4:191154276",
        "5:180915260",
        "6:171115067",
        "7:159138663",
        "8:146364022",
        "9:141213431",
        "10:135534747",
        "11:135006516",
        "12:133851895",
        "13:115169878",
        "14:107349540",
        "15:102531392",
        "16:90354753",
        "17:81195210",
        "18:78077248",
        "19:59128983",
        "20:63025520",
        "21:48129895",
        "22:51304566",
        "X:155270560",
        "Y:59373566",
        "MT:16569",
    ];
    let mut vcf = "##fileformat=VCFv4.1\n".to_string();
    for contig in contigs {
        let (name, length) = contig.split_once(':').unwrap();
        vcf += &format!("##contig=<ID={name},length={length},assembly=b37>\n");
    }
    for n in contigs.len() + 1..142 {
        vcf += &format!("##INFO=<ID=X{n},Number=1,Type=String,Description=\"another\">\n");
    }
    vcf += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tA\tG\t.\t.\t.\n";
    let dir = std::env::temp_dir().join(format!("fix-vcf-header-index-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| dir.join(name).display().to_string();
    std::fs::write(file("in.vcf"), vcf).unwrap();
    let ran = common::run(
        env!("CARGO_BIN_EXE_FixVcfHeader"),
        &[
            format!("INPUT={}", file("in.vcf")),
            format!("OUTPUT={}", file("out.vcf")),
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.said);
    let index = std::fs::read(file("out.vcf.idx")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let dictionary: Vec<&str> = index
        .split(|byte| *byte == 0)
        .filter_map(|text| std::str::from_utf8(text).ok()?.strip_prefix("DICT:"))
        .collect();
    assert_eq!(
        dictionary.join(" "),
        "2 22 8 17 14 3 10 X 16 19 6 9 12 5 15 4 13 MT 11 Y 18 7 1 21 20"
    );
}
