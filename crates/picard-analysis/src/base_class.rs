//! `SequenceUtil.basesEqual` as two table reads the compiler can inline into a per-base loop,
//! where htsjdk-rs's own is a call per base.

use htsjdk_bam::alignment_block::AlignmentBlock;

use crate::fasta_records::Stretch;

/// A byte no base equals, itself included: out of `basesEqual`'s table.
const NONE: u8 = u8::MAX;

/// For every byte, the smallest byte `basesEqual` calls it equal to, or [`NONE`].
fn classes() -> &'static [u8; 256] {
    static CLASSES: std::sync::OnceLock<[u8; 256]> = std::sync::OnceLock::new();
    CLASSES.get_or_init(|| {
        std::array::from_fn(|b| {
            (0..=255u8)
                .find(|&c| htsjdk_bam::sequence::bases_equal(b as u8, c))
                .unwrap_or(NONE)
        })
    })
}

/// The table [`BaseClasses::equal`] reads: fetch it once before a per-base loop.
#[derive(Clone, Copy)]
pub struct BaseClasses(&'static [u8; 256]);

impl BaseClasses {
    pub fn get() -> Self {
        BaseClasses(classes())
    }

    /// `SequenceUtil.basesEqual(lhs, rhs)`, answered as htsjdk-rs's `bases_equal` answers it.
    #[inline]
    pub fn equal(self, lhs: u8, rhs: u8) -> bool {
        let class = self.0[lhs as usize];
        class != NONE && class == self.0[rhs as usize]
    }
}

/// [`BaseClasses::equal`] for a caller outside a per-base loop.
pub fn bases_equal(lhs: u8, rhs: u8) -> bool {
    BaseClasses::get().equal(lhs, rhs)
}

/// Whether every base is the letter of the reference under it, in either case, and none is a
/// no-call: true of most reads, and answered many bases at a time.
pub fn all_match(bases: &[u8], under: &[u8]) -> bool {
    bases.iter().zip(under).fold(true, |all, (&base, &under)| {
        let letter = base & !0x20;
        all & (letter == under & !0x20) & (letter.wrapping_sub(b'A') < 26) & (letter != b'N')
    })
}

/// Whether each is an `A`, a `C`, a `G`, a `T` or an `N`, in either case: two of those are equal
/// where they are the same letter.
pub fn all_letters(bases: &[u8]) -> bool {
    !any(bases, |base| {
        let is = |letter: u8| u8::from(base & !0x20 == letter);
        is(b'A') | is(b'C') | is(b'G') | is(b'T') | is(b'N') == 0
    })
}

/// How many bases do not equal the reference under them, a `but.1` over a `but.0` not counted:
/// the two of a bisulfite read, or the same twice.
pub fn mismatches(bases: &[u8], under: &[u8], (from, to): (u8, u8)) -> i64 {
    if all_match(bases, under) {
        return 0;
    }
    if all_letters(bases) && all_letters(under) {
        let mut count = 0;
        // As many as a byte counts.
        for (bases, under) in bases.chunks(255).zip(under.chunks(255)) {
            let differ = |(&base, &under): (&u8, &u8)| {
                let (base, under) = (base & !0x20, under & !0x20);
                u8::from(base != under) & u8::from((under != from) | (base != to))
            };
            count += i64::from(bases.iter().zip(under).map(differ).sum::<u8>());
        }
        return count;
    }
    let classes = BaseClasses::get();
    let differ = |(&base, &under): &(&u8, &u8)| {
        !(classes.equal(base, under) || classes.equal(under, from) && classes.equal(base, to))
    };
    bases.iter().zip(under).filter(differ).count() as i64
}

/// `SequenceUtil.countMismatches` where nothing is bisulfite.
pub fn count_mismatches(read: &[u8], blocks: &[AlignmentBlock], reference: Stretch) -> i64 {
    let of = |block: &AlignmentBlock| {
        let length = block.length as usize;
        let (at, on) = (
            block.read_start as usize - 1,
            block.reference_start as usize - 1,
        );
        let (bases, under) = (&read[at..at + length], reference.slice(on..on + length));
        mismatches(bases, under, (b'A', b'A'))
    };
    blocks.iter().map(of).sum()
}

/// Whether any of the bytes is wanted, looked for many at a time: for bytes that mostly are not.
pub fn any(bytes: &[u8], wanted: impl Fn(u8) -> bool) -> bool {
    // As numbers: the compiler makes no vectors of truth values.
    bytes.iter().fold(0, |any, &b| any | u8::from(wanted(b))) != 0
}

/// `SequenceUtil.isNoCall`, without a branch: the compiler makes no vectors of the one with.
pub fn is_no_call(base: u8) -> bool {
    (base | 0x20 == b'n') | (base == b'.')
}

/// `SequenceUtil.reverseComplement`, as [`htsjdk_bam::sequence::reverse_complement`], many bases at
/// a time: the two letters of a pair differ in the same bits in either case.
pub fn reverse_complement(bases: &mut [u8]) {
    bases.reverse();
    for base in bases {
        let is = |letter: u8| u8::from(*base & !0x20 == letter);
        let at = is(b'A') | is(b'T');
        let cg = is(b'C') | is(b'G');
        *base ^= ((b'A' ^ b'T') * at) | ((b'C' ^ b'G') * cg);
    }
}

/// `SAMUtils.fastqToPhred`, as [`htsjdk_bam::fastq::fastq_to_phred`], many characters at a time.
pub fn fastq_to_phred(text: &str) -> Vec<u8> {
    if any(text.as_bytes(), |byte| byte.wrapping_sub(33) > 126 - 33) {
        // It says which one is refused.
        return htsjdk_bam::fastq::fastq_to_phred(text);
    }
    text.bytes().map(|byte| byte.wrapping_sub(33)).collect()
}

/// Counts of each byte value below `N`, which the qualities of many reads are added to.
#[derive(Clone)]
pub struct ByteCounts<const N: usize> {
    /// In any of four lists: a byte is often the one beside it, and a count waits for the one before
    /// it in the same place.
    counts: [[i64; N]; 4],
    /// A value many of the last bytes had.
    common: u8,
}

impl<const N: usize> Default for ByteCounts<N> {
    fn default() -> Self {
        ByteCounts {
            counts: [[0; N]; 4],
            common: 0,
        }
    }
}

impl<const N: usize> ByteCounts<N> {
    pub fn add(&mut self, bytes: &[u8]) {
        let common = self.common;
        let same = count(bytes, |byte| byte == common);
        let (eights, rest) = bytes.as_chunks::<8>();
        if same * 4 >= bytes.len() as i64 * 3 {
            // As most qualities are one value where the sequencer bins them: the others are looked
            // for, eight bytes at a time.
            self.counts[0][usize::from(common)] += same;
            for eight in eights {
                let mut others = u64::from_le_bytes(*eight) ^ u64::from_ne_bytes([common; 8]);
                while others != 0 {
                    let at = others.trailing_zeros() / 8;
                    self.counts[1][usize::from(eight[at as usize])] += 1;
                    others &= !(0xff << (8 * at));
                }
            }
            for &byte in rest.iter().filter(|&&byte| byte != common) {
                self.counts[1][usize::from(byte)] += 1;
            }
            return;
        }
        for four in eights.as_flattened().as_chunks::<4>().0 {
            for (counts, &byte) in self.counts.iter_mut().zip(four) {
                counts[usize::from(byte)] += 1;
            }
        }
        for &byte in rest {
            self.counts[0][usize::from(byte)] += 1;
        }
        self.common = bytes.get(bytes.len() / 2).copied().unwrap_or(common);
    }

    /// Adds to the count of one value.
    pub fn add_to(&mut self, value: u8, count: i64) {
        self.counts[0][usize::from(value)] += count;
    }

    /// Adds the counts of others.
    pub fn merge(&mut self, other: &Self) {
        for value in 0..N {
            self.counts[0][value] += other.of(value);
        }
    }

    pub fn of(&self, value: usize) -> i64 {
        self.counts.iter().map(|counts| counts[value]).sum()
    }
}

/// How many of the bytes are wanted, counted many at a time.
pub fn count(bytes: &[u8], wanted: impl Fn(u8) -> bool) -> i64 {
    // As many as a byte counts.
    let few = |bytes: &[u8]| bytes.iter().map(|&byte| u8::from(wanted(byte))).sum::<u8>();
    bytes.chunks(255).map(|bytes| i64::from(few(bytes))).sum()
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_no_call_is_the_one_of_htsjdk() {
        for base in 0..=255 {
            let theirs = htsjdk_bam::sequence::is_no_call(base);
            assert_eq!(super::is_no_call(base), theirs);
        }
    }

    #[test]
    fn a_reverse_complement_is_the_one_of_htsjdk() {
        let bases: Vec<u8> = (0..=255).collect();
        for length in [0, 1, 7, 150, 256] {
            let (mut ours, mut theirs) = (bases[..length].to_vec(), bases[..length].to_vec());
            super::reverse_complement(&mut ours);
            htsjdk_bam::sequence::reverse_complement(&mut theirs);
            assert_eq!(ours, theirs);
        }
    }

    #[test]
    fn every_byte_is_counted_once() {
        // Runs of one value and none, so that both ways count.
        for few in [1, 3, 40] {
            let (mut counts, mut all) = (super::ByteCounts::<256>::default(), Vec::new());
            for read in 0..400u32 {
                let value = |i: u32| (7 * (i / 40 * i + read) % few) as u8;
                let bytes: Vec<u8> = (0..read).map(value).collect();
                counts.add(&bytes);
                all.extend(bytes);
            }
            counts.add_to(5, 2);
            counts.add_to(5, -2);
            for byte in 0..=255 {
                let counted = all.iter().filter(|&&b| b == byte).count() as i64;
                assert_eq!(counts.of(usize::from(byte)), counted);
                assert_eq!(super::any(&all, |b| b == byte), all.contains(&byte));
            }
        }
    }

    #[test]
    fn counts_and_matches_as_one_byte_at_a_time() {
        let bytes: Vec<u8> = (0..1000).map(|i| (i % 251) as u8).collect();
        let slow = bytes.iter().filter(|&&b| b >= 20).count() as i64;
        assert_eq!(super::count(&bytes, |b| b >= 20), slow);
        for a in 0..=255u8 {
            for b in 0..=255u8 {
                let whole = super::all_match(&[b'A', a], &[b'a', b]);
                assert!(!whole || super::bases_equal(a, b));
                assert!(!whole || !htsjdk_bam::sequence::is_no_call(a));
            }
        }
        assert!(super::all_match(b"ACGTacgt", b"acgtACGT"));
        assert!(!super::all_match(b"ACNT", b"ACNT"));
        assert!(!super::all_match(b"ACAT", b"ACGT"));
    }

    #[test]
    fn mismatches_are_the_pairs_that_differ() {
        for but in [(b'A', b'A'), (b'C', b'T'), (b'G', b'A')] {
            for a in 0..=255u8 {
                for b in 0..=255u8 {
                    let equal = super::bases_equal;
                    let same = equal(a, b) || equal(b, but.0) && equal(a, but.1);
                    // Alone, and with a pair that takes the loop over any byte.
                    let found = super::mismatches(&[a], &[b], but);
                    assert_eq!(found, i64::from(!same), "{a} {b}");
                    assert_eq!(super::mismatches(&[a, b'R'], &[b, b'Y'], but), found + 1);
                }
            }
        }
        let (read, under) = ([b'a'; 1000], [b'C'; 1000]);
        assert_eq!(super::mismatches(&read, &under, (b'C', b'T')), 1000);
    }

    #[test]
    fn agrees_with_htsjdk_on_every_pair() {
        for a in 0..=255u8 {
            for b in 0..=255u8 {
                assert_eq!(
                    super::bases_equal(a, b),
                    htsjdk_bam::sequence::bases_equal(a, b),
                    "{a} {b}"
                );
            }
        }
    }
}
