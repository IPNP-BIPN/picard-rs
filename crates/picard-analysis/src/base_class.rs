//! `SequenceUtil.basesEqual` as two table reads the compiler can inline into a per-base loop,
//! where htsjdk-rs's own is a call per base.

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

#[cfg(test)]
mod tests {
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
