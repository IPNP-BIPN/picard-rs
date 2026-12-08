//! The sum `Collectors.summingDouble` returns, written from the behaviour recorded in decision 0016.
//!
//! The Javadoc of `Collectors.summingDouble` says it uses compensated summation, so its result can
//! differ from a plain left-to-right sum in the last bits, and those bits reach printed metrics.

/// `Collectors.summingDouble`: compensated (Kahan) summation of `values`, in order.
///
/// The loop is the textbook one (Higham, *Accuracy and Stability of Numerical Algorithms*,
/// algorithm 4.2). `compensation` holds the low-order bits the running sum lost on the last step,
/// and the next value is corrected by them before it is added. A plain sum is kept beside it.
///
/// Two details were measured on JDK 17 rather than read from the Javadoc. The result is the sum
/// minus the compensation, not the sum alone. And when that is NaN while the plain sum is
/// infinite (an overflow makes the compensation infinite too, and infinity minus infinity is
/// NaN), the answer is the plain sum, so an overflowing sum is infinite rather than NaN.
pub fn kahan_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    let mut plain = 0.0_f64;
    for value in values {
        let corrected = value - compensation;
        let next = sum + corrected;
        compensation = (next - sum) - corrected;
        sum = next;
        plain += value;
    }
    let result = sum - compensation;
    if result.is_nan() && plain.is_infinite() {
        plain
    } else {
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opposite_infinities_are_nan() {
        assert!(kahan_sum([f64::INFINITY, f64::NEG_INFINITY]).is_nan());
    }

    /// The second addition overflows: the sum and the compensation are both infinite, so the sum
    /// minus the compensation is NaN, and the infinite plain sum is returned instead.
    #[test]
    fn an_overflow_is_infinite_through_the_plain_sum() {
        assert_eq!(kahan_sum([1e308, 1e308]), f64::INFINITY);
    }

    #[test]
    fn empty_is_zero() {
        assert_eq!(kahan_sum([]), 0.0);
    }

    /// Ten times 0.1 is 0.9999999999999999 when added plainly; the compensation carries the
    /// rounding error of each step into the next, and the result is exactly 1.0.
    #[test]
    fn compensation_recovers_the_bits_a_plain_sum_loses() {
        let values = [0.1; 10];
        assert_eq!(values.iter().sum::<f64>(), 0.9999999999999999);
        assert_eq!(kahan_sum(values), 1.0);
    }

    /// 1.0 then two 1e-16: each 1e-16 alone is under half an ulp of 1.0, so a plain sum stays at
    /// 1.0. The compensation holds the first 1e-16 and adds it to the second, and 2e-16 rounds up
    /// to one ulp, so the compensated sum is the next double above 1.0.
    #[test]
    fn small_values_that_a_plain_sum_drops_are_kept() {
        let values = [1.0, 1e-16, 1e-16];
        assert_eq!(values.iter().sum::<f64>(), 1.0);
        assert_eq!(kahan_sum(values), 1.0 + f64::EPSILON);
    }
}
