#!/usr/bin/env python3
"""Derive every input tools/speed/rows.txt names from the chr20 scale data, reproducibly.

    python3 tools/speed/make_scale_inputs.py <scale-data dir> <derived dir>

The scale data (gatk-rs tools/speed/scale.json pins it: NA12878 chr20 30x BAM, chr20 FASTA,
dbSNP 138 and gnomAD chr20 VCFs) is mounted read-only; everything else a row needs is built here
from it with fixed seeds, laid out as tools/benchmark/make_nonbam_inputs.py expects (`bench.*` and
`big/`), and that script is then run on it for the arrays, Illumina, fingerprint and metrics inputs.

The queryname BAM and the duplicate-marked BAM are made by Picard itself (in the speed image),
so no input is shaped by the port. Real VCFs are sites-only, so the multi-sample callset is
dbSNP's biallelic sites with a seeded trio of genotypes.
"""

import gzip
import os
import random
import shlex
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = Path(sys.argv[1]).resolve()
D = Path(sys.argv[2]).resolve()
BIG = D / "big"
rng = random.Random(20)
CONTIG, LENGTH = "chr20", 64444167


def link(name, target):
    """A symlink resolved inside the container (scale data at /data), or a copy of a small file."""
    path = D / name
    if path.exists() or path.is_symlink():
        return
    if target.stat().st_size < 1 << 20:
        path.write_bytes(target.read_bytes())
    else:
        path.symlink_to(Path("/data") / target.name)


def write(path, lines):
    if not path.exists():
        tmp = path.with_suffix(path.suffix + ".tmp")
        with open(tmp, "w") as f:
            f.writelines(lines)
        tmp.rename(path)


def picard(command):
    """One Picard run in the speed image, scale data at /data, derived inputs at /derived."""
    subprocess.run(
        ["docker", "run", "--rm", "-m", "6g", "-v", f"{SCALE}:/data:ro", "-v", f"{D}:/derived",
         "picard-rs-speed:3.5.0", f"java -jar $PICARD_JAR {command}"],
        check=True,
    )


BIG.mkdir(parents=True, exist_ok=True)
# The scale BAM keeps GRCh38's whole dictionary (3,366 contigs) while the reference is chr20 alone,
# so every tool that checks one against the other refuses it. bench.bam is the same records over
# chr20's dictionary alone, without the reads whose mate is on another contig (that mate is not in
# the file) and without SA tags. samtools does it, so no input is shaped by either side.
if not (D / "bench.bam").exists():
    keep_chr20 = ("BEGIN { FS = OFS = \"\\t\" } /^@SQ/ { if ($2 == \"SN:chr20\") print; next } /^@/ { print; next } "
                  "$3 == \"*\" || $3 == \"chr20\" { if ($7 == \"=\" || $7 == \"*\" || $7 == \"chr20\") print }")
    source, made, index = (shlex.quote(str(p)) for p in (
        SCALE / "NA12878.chr20.bam", D / "bench.tmp.bam", D / "bench.bam.bai"))
    subprocess.run(
        f"samtools view -h -x SA {source} | awk '{keep_chr20}' "
        f"| samtools view -b -@4 -o {made} - && samtools index {made} {index}",
        shell=True, check=True)
    os.rename(D / "bench.tmp.bam", D / "bench.bam")
for name, target in (("bench.bai", "bench.bam.bai"), ("coord.bam", "bench.bam"), ("coord.bai", "bench.bam.bai")):
    if not (D / name).is_symlink():
        (D / name).symlink_to(target)
for name in ("bench.fasta", "bench.fasta.fai", "bench.dict"):
    source = {"bench.fasta": "chr20.fasta", "bench.fasta.fai": "chr20.fasta.fai", "bench.dict": "chr20.dict"}[name]
    link(name, SCALE / source)
link("big/genome.fasta", SCALE / "chr20.fasta")
link("big/genome.fasta.fai", SCALE / "chr20.fasta.fai")
link("big/genome.dict", SCALE / "chr20.dict")
dict_text = (SCALE / "chr20.dict").read_text()
header_il = "@HD\tVN:1.6\n" + "".join(l + "\n" for l in dict_text.splitlines() if l.startswith("@SQ"))

# The trio callset: every biallelic dbSNP site, GT:AD:DP:GQ per sample, AF in INFO.
if not (BIG / "big.vcf").exists():
    head = ["##fileformat=VCFv4.2\n",
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n',
            f"##contig=<ID={CONTIG},length={LENGTH}>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n"]
    body = []
    gts = ("0/0", "0/1", "1/1")
    with gzip.open(SCALE / "dbsnp138.chr20.vcf.gz", "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, pos, ident, ref, alt = line.split("\t", 5)[:5]
            if "," in alt:
                continue
            row = [c, pos, ident, ref, alt, str(rng.randrange(10, 900)), "PASS",
                   f"AF={rng.random():.3f}", "GT:AD:DP:GQ"]
            for _ in range(3):
                g = rng.randrange(3)
                dp = rng.randrange(0, 60)
                alt_reads = (0, dp // 2, dp)[g]
                row.append(f"{gts[g]}:{dp - alt_reads},{alt_reads}:{dp}:{rng.randrange(0, 99)}")
            body.append("\t".join(row) + "\n")
    write(BIG / "big.vcf", head + body)
    shuffled = body[:]
    rng.shuffle(shuffled)
    write(BIG / "shuffled.vcf", head + shuffled)
# The same trio with a PL per genotype, which FindMendelianViolations weighs its parents by.
if not (BIG / "trio_pl.vcf").exists():
    likelihoods = {"0/0": "0,30,300", "0/1": "30,0,30", "1/1": "300,30,0"}
    with open(BIG / "big.vcf") as big, open(BIG / "trio_pl.vcf", "w") as out:
        for line in big:
            if line.startswith("#CHROM"):
                out.write('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n')
            if line[0] != "#":
                fields = line.rstrip("\n").split("\t")
                fields[8] += ":PL"
                fields[9:] = [f"{g}:{likelihoods[g[:3]]}" for g in fields[9:]]
                line = "\t".join(fields) + "\n"
            out.write(line)
write(BIG / "trio.ped", ["fam1\tchild\tfather\tmother\t1\t0\n", "fam1\tfather\t0\t0\t1\t0\n",
                         "fam1\tmother\t0\t0\t2\t0\n"])

# 200,000 intervals of 50-1000 bases, unsorted and overlapping, as a list and as a BED.
spans = []
for i in range(200_000):
    start = rng.randrange(1, LENGTH - 1000)
    spans.append((start, start + rng.randrange(50, 1000), "+-"[i % 2], f"i{i}"))
write(BIG / "many.interval_list", [header_il] + [f"{CONTIG}\t{s}\t{e}\t{st}\t{n}\n" for s, e, st, n in spans])
write(BIG / "many.bed", [f"{CONTIG}\t{s - 1}\t{e}\t{n}\t0\t{st}\n" for s, e, st, n in spans])

# An identity chain (one block over the whole contig): LiftOver's work without a moved base.
write(BIG / "identity.chain", [f"chain 1000 {CONTIG} {LENGTH} + 0 {LENGTH} {CONTIG} {LENGTH} + 0 {LENGTH} 1\n",
                               f"{LENGTH}\n", "\n"])

# 100,000 GFF3 genes with one mRNA and two exons each, shuffled, for SortGff.
gff = []
for i in range(100_000):
    start = rng.randrange(1, LENGTH - 5000)
    end = start + rng.randrange(1000, 5000)
    gff.append(f"{CONTIG}\tsim\tgene\t{start}\t{end}\t.\t+\t.\tID=g{i}\n")
    gff.append(f"{CONTIG}\tsim\tmRNA\t{start}\t{end}\t.\t+\t.\tID=m{i};Parent=g{i}\n")
    gff.append(f"{CONTIG}\tsim\texon\t{start}\t{start + 200}\t.\t+\t.\tParent=m{i}\n")
    gff.append(f"{CONTIG}\tsim\texon\t{end - 200}\t{end}\t.\t+\t.\tParent=m{i}\n")
rng.shuffle(gff)
write(BIG / "big.gff3", ["##gff-version 3\n"] + gff)

# An exome-like target set (200 bases every 5 kb, 12,888 targets) and genes made of them.
targets = [(s, s + 199) for s in range(60_000, LENGTH - 60_000, 5000)]
write(D / "targets.interval_list", [header_il] + [f"{CONTIG}\t{s}\t{e}\t+\tt{i}\n" for i, (s, e) in enumerate(targets)])
refflat = []
for g in range(0, len(targets) - 4, 4):
    exons = targets[g:g + 4]
    refflat.append(f"gene{g}\ttx{g}\t{CONTIG}\t{'+-'[g % 8 == 0]}\t{exons[0][0] - 1}\t{exons[-1][1]}\t"
                   f"{exons[0][0] - 1}\t{exons[-1][1]}\t4\t{','.join(str(s - 1) for s, _ in exons)},\t"
                   f"{','.join(str(e) for _, e in exons)},\n")
write(D / "refflat.txt", refflat)

# Picard's own queryname sort and duplicate marking of the BAM, once.
if not (D / "qname.bam").exists():
    picard("SortSam I=/derived/bench.bam O=/derived/qname.tmp.bam SORT_ORDER=queryname")
    os.rename(D / "qname.tmp.bam", D / "qname.bam")
if not (D / "md.bam").exists():
    picard("MarkDuplicates I=/derived/bench.bam O=/derived/md.tmp.bam M=/derived/md.metrics")
    os.rename(D / "md.tmp.bam", D / "md.bam")



def retagged(name, source, program, region=""):
    """`source` through an awk program that adds what no scale read carries, once."""
    if (D / name).exists():
        return
    source, made = (shlex.quote(str(p)) for p in (D / source, D / (name + ".tmp")))
    subprocess.run(
        f"samtools view -h {source} {region} | LC_ALL=C awk '{program}' | samtools view -b -@4 -o {made} -",
        shell=True, check=True)
    os.rename(D / (name + ".tmp"), D / name)


# An eight-base UMI made of the read name's last coordinate, so mates share it: on the coordinate
# BAM for UmiAwareMarkDuplicatesWithMateCigar; and on the queryname one, beside an OQ, for
# SamToFastqWithTags and RevertOriginalBaseQualitiesAndAddMateCigar.
umi = """BEGIN { FS = OFS = "\\t" } /^@/ { print; next }
{ n = split($1, name, ":"); y = name[n]; rx = ""
  for (i = 0; i < 8; i++) { rx = rx substr("ACGT", y % 4 + 1, 1); y = int(y / 4) }
  print $0, "RX:Z:" rx MORE }"""
retagged("umi.bam", "bench.bam", umi.replace("MORE", ""))
retagged("tags.bam", "qname.bam", umi.replace("MORE", ', "QX:Z:FFFFFFFF", "OQ:Z:" $11'))
# Flow reads and SNV qualities: eight megabases of the same reads, called flow-based by their read
# groups, with the qualities they have as every per-base tag.
retagged("flow.bam", "bench.bam", """BEGIN { FS = OFS = "\\t" }
/^@RG/ { gsub(/\\tPL:[^\\t]*/, ""); print $0, "PL:ULTIMA", "FO:TGCA", "mc:12"; next } /^@/ { print; next }
$10 !~ /N/ { tp = "tp:B:c"; for (i = length($10); i > 0; i--) tp = tp ",0"
  print $0, tp, "t0:Z:" $11, "qa:Z:" $11, "qc:Z:" $11, "qg:Z:" $11, "qt:Z:" $11 }""", "chr20:1000000-9000000")

# The genotyping-array chip (200,000 loci) from the corpus's own writers, in the speed image.
arrays = D / "nonbam" / "arrays"
if not (arrays / "arr_s1.vcf").exists():
    arrays.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["docker", "run", "--rm", "-m", "6g", "-v", f"{HERE.parent}:/tools:ro", "-v", f"{D}:/derived",
         "picard-rs-speed:3.5.0",
         "mkdir -p /tmp/mba && cd /tmp/mba && cp /tools/coverage/*.java /tools/benchmark/MakeBigArrays.java . "
         "&& javac -cp $PICARD_JAR -d . *.java && java -Xmx4g -cp .:$PICARD_JAR MakeBigArrays "
         "/derived/nonbam/arrays 200000"],
        check=True,
    )

subprocess.run([sys.executable, str(HERE.parent / "benchmark" / "make_nonbam_inputs.py"), str(D)], check=True)

# make_nonbam_inputs.py names its Illumina output prefixes by host path; a row writes in /work/out.
for path in (D / "nonbam").glob("ill_*.txt"):
    text = path.read_text()
    for suffix in ("_384", ""):
        text = text.replace(f"{D / 'nonbam'}/ill_out{suffix}/", "/work/out/")
    path.write_text(text)

# Tribble indexes beside every plain VCF but the unsorted one and the one whose header lost lines:
# CollectVariantCallingMetrics and others require one.
vcfs = [p for p in sorted((D / "big").glob("*.vcf")) + sorted((D / "nonbam").glob("*.vcf"))
        if not Path(str(p) + ".idx").exists() and p.name not in ("shuffled.vcf", "big_missing.vcf")]
if vcfs:
    subprocess.run(
        ["docker", "run", "--rm", "-m", "1g", "-v", f"{HERE.parent}:/tools:ro", "-v", f"{D}:/derived",
         "picard-rs-speed:3.5.0",
         "mkdir -p /tmp/ix && cd /tmp/ix && cp /tools/benchmark/IndexVcfs.java . "
         "&& javac -cp $PICARD_JAR IndexVcfs.java && java -cp .:$PICARD_JAR IndexVcfs "
         + " ".join(f"/derived/{p.relative_to(D)}" for p in vcfs)],
        check=True,
    )
