// SPDX-License-Identifier: MIT AND Apache-2.0
//
// Portions of this file are translated to Rust from code licensed under the Apache
// License, Version 2.0: Apache Commons Math.
// Copyright 2001-2015 The Apache Software Foundation
// Licensed under the Apache License, Version 2.0 (the "License"); you may not use
// this file except in compliance with the License. You may obtain a copy of the License at
// http://www.apache.org/licenses/LICENSE-2.0 or in THIRD-PARTY-NOTICES. Unless required by
// applicable law or agreed to in writing, software distributed under the License is
// distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.
// Changed: translated from Java to Rust by Benjamin Demaille, 2026.

//! `TheoreticalSensitivity.hetSNPSensitivity`, the `HET_SNP_SENSITIVITY` column of every
//! `WgsMetrics` row.
//!
//! The figure is a Monte-Carlo estimate, so reproducing it means reproducing the random stream:
//! `RouletteWheel` draws through a `java.util.Random` seeded with 51, and every draw it makes is
//! two `nextDouble` calls (one to pick a bin, one to accept it) until a bin is accepted or 600
//! attempts have failed. The draws are consumed in the order the Java consumes them -- sample by
//! sample, summand by summand -- because a different order is a different estimate.
//!
//! Ported from `picard.analysis.TheoreticalSensitivity` (Picard 3.4.0). The generator is
//! `java.util.Random` as its Javadoc specifies it: the seed scramble, `next`, `nextInt` and
//! `nextGaussian` are each given there.

use rayon::prelude::*;

/// `java.util.Random`: the 48-bit linear congruential generator.
#[derive(Debug, Clone)]
pub struct JavaRandom {
    seed: i64,
    next_next_gaussian: Option<f64>,
}

const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1 << 48) - 1;

impl JavaRandom {
    /// `new Random(seed)`, which scrambles the seed before use.
    pub fn new(seed: i64) -> Self {
        JavaRandom {
            seed: (seed ^ MULTIPLIER) & MASK,
            next_next_gaussian: None,
        }
    }

    /// `Random.next(bits)`.
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = (self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND)) & MASK;
        ((self.seed as u64) >> (48 - bits)) as i32
    }

    /// `Random.nextInt()`: the next 32 bits, signed.
    pub fn next_int_unbounded(&mut self) -> i32 {
        self.next(32)
    }

    /// `Random.nextInt(bound)`: a power of two takes the high bits, anything else rejects the
    /// draws that would bias the remainder.
    pub fn next_int(&mut self, bound: i32) -> i32 {
        assert!(bound > 0, "bound must be positive");
        if bound.isolate_lowest_one() == bound {
            return ((bound as i64 * self.next(31) as i64) >> 31) as i32;
        }
        loop {
            let bits = self.next(31);
            let val = bits % bound;
            if bits.wrapping_sub(val).wrapping_add(bound - 1) >= 0 {
                return val;
            }
        }
    }

    /// `Random.nextGaussian`: the polar method, which draws PAIRS and hands out the second one on
    /// the next call.
    pub fn next_gaussian(&mut self) -> f64 {
        if let Some(cached) = self.next_next_gaussian.take() {
            return cached;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let multiplier = (-2.0 * jmath::strict_log::log(s) / s).sqrt();
                self.next_next_gaussian = Some(v2 * multiplier);
                return v1 * multiplier;
            }
        }
    }

    /// `Random.nextDouble`: 53 random bits scaled into [0, 1).
    pub fn next_double(&mut self) -> f64 {
        let high = (self.next(26) as i64) << 27;
        let low = self.next(27) as i64;
        (high + low) as f64 * (1.0f64 / (1u64 << 53) as f64)
    }
}

const SAMPLING_MAX: usize = 600;
const MAX_CONSIDERED_DEPTH_HET_SENS: usize = 1000;
const RANDOM_SEED: i64 = 51;

/// `MathUtil.max`, which is `nums[indexOfMax(nums)]`: a strict `>` scan from the first element,
/// so a leading NaN is never replaced and is what comes back.
fn java_max(nums: &[f64]) -> f64 {
    let mut max = nums[0];
    for &n in &nums[1..] {
        if n > max {
            max = n;
        }
    }
    max
}

/// `TheoreticalSensitivity.RouletteWheel`.
struct RouletteWheel {
    probabilities: Vec<f64>,
    /// The seed of the generator after the attempts made so far, how many they are, and how many
    /// have failed since the last that did not.
    seed: i64,
    tried: usize,
    failed: usize,
    /// The bins they drew that have not been asked for.
    drawn: std::vec::IntoIter<i32>,
    /// By the first bits of the number a bin is picked with, what the first bits of the number that
    /// decides are below where the bin may be accepted: most qualities have few bases or none, and
    /// an attempt on one ends there.
    may_accept: Vec<i16>,
}

/// How many first bits of a number are looked at.
const PICK_BITS: u32 = 12;

/// How many attempts are looked at together.
const ATTEMPTS: usize = 64;

/// How many times as many a thread makes at a time.
const LOOKS: usize = 256;

/// What takes the seed of a [`JavaRandom`] so many steps on, a multiplier and an addend. An attempt
/// is four steps, so that what a later one picks needs not wait for the ones before it.
const STEPS: [(i64, i64); 4 * ATTEMPTS + 1] = {
    let mut steps = [(1i64, 0i64); 4 * ATTEMPTS + 1];
    let mut step = 1;
    while step < steps.len() {
        let (multiplier, addend) = steps[step - 1];
        steps[step] = (
            multiplier.wrapping_mul(MULTIPLIER),
            addend.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND),
        );
        step += 1;
    }
    steps
};

/// The seed so many steps after another.
#[inline(always)]
fn after(seed: i64, steps: usize) -> i64 {
    let (multiplier, addend) = STEPS[steps];
    seed.wrapping_mul(multiplier).wrapping_add(addend) & MASK
}

/// [`after`] for any number of steps: as many are taken at once as each of its bits stands for.
fn long_after(mut seed: i64, mut steps: usize) -> i64 {
    let (mut multiplier, mut addend) = (MULTIPLIER, ADDEND);
    while steps > 0 {
        if steps & 1 == 1 {
            seed = seed.wrapping_mul(multiplier).wrapping_add(addend);
        }
        addend = addend.wrapping_mul(multiplier).wrapping_add(addend);
        multiplier = multiplier.wrapping_mul(multiplier);
        steps >>= 1;
    }
    seed & MASK
}

impl RouletteWheel {
    /// Refuses an all-zero distribution. An all-NaN one (a histogram with no observations,
    /// normalized by a zero sum) is NOT refused: its maximum is NaN, which is not `== 0`.
    fn new(weights: &[f64]) -> Result<Self, String> {
        let w_max = java_max(weights);
        if w_max == 0.0 {
            return Err("picard.PicardException: Quality score distribution is empty.".to_string());
        }
        let probabilities: Vec<f64> = weights.iter().map(|w| w / w_max).collect();
        let bin = |bits: usize| {
            let number = bits as f64 / f64::from(1 << PICK_BITS);
            (weights.len() as f64 * number) as usize
        };
        let below = |n: usize| match probabilities[n] {
            some if some > 0.0 => (some * f64::from(1 << PICK_BITS)) as i16 + 1,
            _ => 0,
        };
        let may_accept = (0..1 << PICK_BITS)
            // To the bin the next bits begin with, as these may end in it.
            .map(|bits| bin(bits)..=bin(bits + 1).min(weights.len() - 1))
            .map(|bins| bins.map(below).max().unwrap_or(0))
            .collect();
        Ok(RouletteWheel {
            probabilities,
            seed: JavaRandom::new(RANDOM_SEED).seed,
            tried: 0,
            failed: 0,
            drawn: Vec::new().into_iter(),
            may_accept,
        })
    }

    /// Which of the [`ATTEMPTS`] from a seed on may be accepted, the first in the lowest bit.
    fn look(&self, seed: i64) -> u64 {
        let may_accept = self.may_accept.first_chunk::<{ 1 << PICK_BITS }>();
        let may_accept = may_accept.expect("one of each");
        // Four attempts side by side, each going on to the fourth after it.
        let mut picks: [i64; 4] = std::array::from_fn(|n| after(seed, 4 * n + 1));
        let mut found = 0;
        for _ in 0..ATTEMPTS / 4 {
            let mut four = 0;
            for (n, pick) in picks.iter_mut().enumerate() {
                let below = may_accept[(*pick >> (48 - PICK_BITS)) as usize];
                let decides = after(*pick, 2) >> (48 - PICK_BITS);
                four |= u64::from(decides < i64::from(below)) << n;
                *pick = after(*pick, 16);
            }
            found = found >> 4 | four << (ATTEMPTS - 4);
        }
        found
    }

    /// Which of so many times [`ATTEMPTS`] from a seed on are accepted, and the bin of each.
    fn accepted(&self, mut seed: i64, looks: usize) -> Vec<(usize, i32)> {
        let mut accepted = Vec::new();
        for first in (0..looks).map(|look| look * ATTEMPTS) {
            let mut found = self.look(seed);
            while found != 0 {
                let next = found.trailing_zeros() as usize;
                found &= found - 1;
                let mut rng = JavaRandom {
                    seed: after(seed, 4 * next),
                    next_next_gaussian: None,
                };
                let n = (self.probabilities.len() as f64 * rng.next_double()) as i32;
                if rng.next_double() < self.probabilities[n as usize] {
                    accepted.push((first + next, n));
                }
            }
            seed = after(seed, 4 * ATTEMPTS);
        }
        accepted
    }

    /// Makes more attempts, an eighth of those made so far as long as that is not too many to keep:
    /// how many will be asked for is not known. Which are accepted does not depend on the others, so
    /// they are shared out among threads.
    fn attempt(&mut self) {
        let looks = (self.tried / ATTEMPTS / 8).clamp(1, 32 * LOOKS);
        let (parts, looks) = match looks / LOOKS {
            0 => (1, looks),
            parts => (parts, LOOKS),
        };
        let part = |part: usize| {
            let seed = long_after(self.seed, 4 * ATTEMPTS * looks * part);
            self.accepted(seed, looks)
        };
        let accepted: Vec<_> = match parts {
            1 => vec![part(0)],
            _ => (0..parts).into_par_iter().map(part).collect(),
        };
        let mut drawn = Vec::new();
        let mut failed = self.failed;
        // So many failures in a row draw the first bin.
        let give_up = |failed: &mut usize, drawn: &mut Vec<i32>| {
            drawn.extend(std::iter::repeat_n(0, *failed / SAMPLING_MAX));
            *failed %= SAMPLING_MAX;
        };
        for accepted in accepted {
            let mut next = 0;
            for (at, n) in accepted {
                failed += at - next;
                give_up(&mut failed, &mut drawn);
                drawn.push(n);
                (failed, next) = (0, at + 1);
            }
            failed += looks * ATTEMPTS - next;
        }
        give_up(&mut failed, &mut drawn);
        let tried = parts * looks * ATTEMPTS;
        self.seed = long_after(self.seed, 4 * tried);
        self.tried += tried;
        self.failed = failed;
        self.drawn = drawn.into_iter();
    }

    fn draw(&mut self) -> i32 {
        loop {
            match self.drawn.next() {
                Some(n) => return n,
                None => self.attempt(),
            }
        }
    }

    /// `sampleCumulativeSums` and `proportionsAboveThresholds`: for each number of summands below
    /// that of the thresholds, which ascend, the part of so many sums of draws that is not below
    /// each threshold.
    ///
    /// A sum is counted by how many of the thresholds it reaches, not kept to be sorted.
    fn proportions_above_thresholds(
        &mut self,
        thresholds: &[f64],
        sample_size: i32,
    ) -> Vec<Vec<f64>> {
        let reached: Vec<u32> = (0..=thresholds.len() * (self.probabilities.len() - 1))
            .map(|sum| thresholds.partition_point(|&t| t <= sum as f64) as u32)
            .collect();
        let of_one = thresholds.len() + 1;
        let mut counts = vec![0u32; thresholds.len() * of_one];
        for _ in 0..sample_size {
            let mut sum = 0;
            for counts in counts.chunks_exact_mut(of_one) {
                counts[reached[sum] as usize] += 1;
                sum += self.draw() as usize;
            }
        }
        let proportions = |counts: &[u32]| {
            let mut row = vec![0.0; thresholds.len()];
            let mut above = 0;
            for (row, &reach) in row.iter_mut().zip(&counts[1..]).rev() {
                above += reach;
                if above > 0 {
                    *row = f64::from(above) / f64::from(sample_size);
                }
            }
            row
        };
        counts.chunks_exact(of_one).map(proportions).collect()
    }
}

/// `TheoreticalSensitivity.normalizeHistogram`, over a histogram whose bins are `0..len`.
pub fn normalize(values: &[f64]) -> Vec<f64> {
    let sum: f64 = values.iter().sum();
    values.iter().map(|v| v / sum).collect()
}

fn het_alt_depth_distribution(n_max: usize) -> Vec<Vec<f64>> {
    let mut table: Vec<Vec<f64>> = Vec::with_capacity(n_max);
    for n in 0..n_max {
        let mut row = Vec::with_capacity(n + 1);
        row.push(jmath::strict_math::pow(0.5, n as f64));
        for m in 1..n {
            let value = (n as f64 * 0.5 / m as f64) * table[n - 1][m - 1];
            row.push(value);
        }
        if n > 0 {
            row.push(row[0]);
        }
        table.push(row);
    }
    table
}

/// `TheoreticalSensitivity.hetSNPSensitivity(depth, quality, sampleSize, logOddsThreshold)`.
pub fn het_snp_sensitivity(
    depth_distribution: &[f64],
    quality_distribution: &[f64],
    sample_size: i32,
    log_odds_threshold: f64,
) -> Result<f64, String> {
    let n_max = depth_distribution
        .len()
        .min(MAX_CONSIDERED_DEPTH_HET_SENS + 1);
    let mut sampler = RouletteWheel::new(quality_distribution)?;
    let log_10 = jmath::math::log10(2.0);
    let thresholds: Vec<f64> = (0..n_max)
        .map(|n| 10.0 * (n as f64 * log_10 + log_odds_threshold))
        .collect();
    let probability = sampler.proportions_above_thresholds(&thresholds, sample_size);
    let alt = het_alt_depth_distribution(n_max);
    let mut result = 0.0;
    for n in 0..n_max {
        for m in 0..=n {
            result += depth_distribution[n] * alt[n][m] * probability[m][n];
        }
    }
    Ok(result)
}

/// `QualityUtil.getPhredScoreFromErrorProbability`: `(int) Math.round(-10 * log10(p))`.
///
/// `Math.round` returns a `long` and the cast keeps its low 32 bits, so a probability of zero --
/// a sensitivity of exactly one -- gives `Long.MAX_VALUE`, which is `-1` as an `int`.
pub fn phred_from_error_probability(probability: f64) -> i32 {
    java_round(-10.0 * jmath::math::log10(probability)) as i32
}

/// `Math.round(double)`: `floor(x + 1/2)` computed exactly, NaN to zero, saturating.
pub fn java_round(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    if x >= i64::MAX as f64 {
        return i64::MAX;
    }
    if x <= i64::MIN as f64 {
        return i64::MIN;
    }
    let floor = x.floor();
    if x - floor >= 0.5 {
        floor as i64 + 1
    } else {
        floor as i64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_draw_that_skips_hopeless_bins_is_the_one_that_tries_them() {
        let mut one = vec![0.0; 127];
        one[37] = 1.0;
        let mut few = vec![0.0; 100];
        (few[2], few[11], few[25], few[99]) = (0.01, 0.2, 0.3, 0.7);
        let mut never = vec![0.0; 2000];
        never[1999] = 3.0;
        for weights in [
            one,
            few,
            never,
            vec![1.0],
            vec![0.2, 0.5, 0.0],
            vec![f64::NAN; 5],
        ] {
            let mut wheel = RouletteWheel::new(&weights).unwrap();
            let w_max = java_max(&weights);
            let (mut rng, mut count) = (JavaRandom::new(RANDOM_SEED), 0);
            // Enough for several threads to make the attempts, for those that need many.
            for _ in 0..30_000 {
                let expected = loop {
                    let n = (weights.len() as f64 * rng.next_double()) as i32;
                    count += 1;
                    if rng.next_double() < weights[n as usize] / w_max {
                        break n;
                    } else if count >= SAMPLING_MAX {
                        break 0;
                    }
                };
                count = 0;
                assert_eq!(wheel.draw(), expected);
            }
        }
    }

    #[test]
    fn sums_are_counted_by_the_thresholds_they_reach() {
        let mut weights = vec![0.0; 31];
        (weights[2], weights[11], weights[30]) = (0.01, 0.2, 0.7);
        let thresholds: Vec<f64> = (0..40).map(|n| 10.0 * (n as f64 * 0.3 + 3.0)).collect();
        let mut wheel = RouletteWheel::new(&weights).unwrap();
        let proportions = wheel.proportions_above_thresholds(&thresholds, 50);
        let mut wheel = RouletteWheel::new(&weights).unwrap();
        let mut expected = vec![vec![0.0; 40]; 40];
        for _ in 0..50 {
            let mut sum = 0;
            for expected in &mut expected {
                for (expected, &threshold) in expected.iter_mut().zip(&thresholds) {
                    *expected += f64::from(u8::from(f64::from(sum) >= threshold));
                }
                sum += wheel.draw();
            }
        }
        for (proportions, expected) in proportions.iter().zip(expected) {
            let expected: Vec<f64> = expected.iter().map(|above| above / 50.0).collect();
            assert_eq!(*proportions, expected);
        }
    }

    #[test]
    fn java_random_matches_the_jdk_sequence() {
        // new Random(42).nextDouble() == 0.7275636800328681 on every JDK.
        let mut rng = JavaRandom::new(42);
        assert_eq!(rng.next_double(), 0.7275636800328681);
    }

    #[test]
    fn rounding_follows_math_round() {
        assert_eq!(java_round(2.5), 3);
        assert_eq!(java_round(-2.5), -2);
        assert_eq!(java_round(f64::NAN), 0);
        assert_eq!(phred_from_error_probability(0.0), -1);
    }
}

/// `org.apache.commons.math3.random.Well19937c` (Commons Math 3.5), as `new Well19937c(long)`
/// builds it: the seed split into two ints and spread over the pool by the Mersenne Twister's
/// initialisation recurrence.
pub struct Well19937c {
    v: Vec<i32>,
    index: usize,
    i_rm1: Vec<usize>,
    i_rm2: Vec<usize>,
    i1: Vec<usize>,
    i2: Vec<usize>,
    i3: Vec<usize>,
}

impl Well19937c {
    pub fn new(seed: i64) -> Self {
        const K: usize = 19937;
        const R: usize = K.div_ceil(32);
        let (m1, m2, m3) = (70, 179, 449);
        let mut v = vec![0i32; R];
        let init = [(seed as u64 >> 32) as i32, seed as i32];
        v[..2].copy_from_slice(&init);
        for i in 2..R {
            let l = v[i - 2] as i64;
            v[i] = (1_812_433_253i64
                .wrapping_mul(l ^ (l >> 30))
                .wrapping_add(i as i64)
                & 0xffff_ffff) as i32;
        }
        Well19937c {
            v,
            index: 0,
            i_rm1: (0..R).map(|j| (j + R - 1) % R).collect(),
            i_rm2: (0..R).map(|j| (j + R - 2) % R).collect(),
            i1: (0..R).map(|j| (j + m1) % R).collect(),
            i2: (0..R).map(|j| (j + m2) % R).collect(),
            i3: (0..R).map(|j| (j + m3) % R).collect(),
        }
    }

    /// `Well19937c.next(bits)`, the Matsumoto-Kurita tempering included.
    fn next(&mut self, bits: u32) -> i32 {
        let index_rm1 = self.i_rm1[self.index];
        let index_rm2 = self.i_rm2[self.index];
        let v0 = self.v[self.index];
        let vm1 = self.v[self.i1[self.index]];
        let vm2 = self.v[self.i2[self.index]];
        let vm3 = self.v[self.i3[self.index]];
        let ushr = |x: i32, n: u32| ((x as u32) >> n) as i32;
        let z0 = (0x8000_0000u32 as i32 & self.v[index_rm1]) ^ (0x7FFF_FFFF & self.v[index_rm2]);
        let z1 = (v0 ^ (v0 << 25)) ^ (vm1 ^ ushr(vm1, 27));
        let z2 = ushr(vm2, 9) ^ (vm3 ^ ushr(vm3, 1));
        let z3 = z1 ^ z2;
        let mut z4 = z0 ^ (z1 ^ (z1 << 9)) ^ (z2 ^ (z2 << 21)) ^ (z3 ^ ushr(z3, 21));
        self.v[self.index] = z3;
        self.v[index_rm1] = z4;
        self.v[index_rm2] &= 0x8000_0000u32 as i32;
        self.index = index_rm1;
        z4 ^= (z4 << 7) & 0xe46e_1700u32 as i32;
        z4 ^= (z4 << 15) & 0x9b86_8000u32 as i32;
        ushr(z4, 32 - bits)
    }

    /// `BitsStreamGenerator.nextDouble`: two 26-bit draws, 52 bits in all.
    pub fn next_double(&mut self) -> f64 {
        let high = (self.next(26) as i64) << 26;
        let low = self.next(26) as i64;
        (high | low) as f64 * f64::powi(2.0, -52)
    }
}

/// `TheoreticalSensitivity.trimDistribution`: the trailing zeros removed.
fn trim_distribution(distribution: &[f64]) -> &[f64] {
    let mut end = distribution.len();
    while end > 0 && distribution[end - 1] == 0.0 {
        end -= 1;
    }
    &distribution[..end]
}

/// `TheoreticalSensitivity.sensitivityAtConstantDepth` with its seed of 51: simulated variants at
/// a depth, their alt counts binomial (inverted from a `Well19937c`), their summed qualities drawn
/// from the quality distribution below ten alt reads and from a Gaussian above.
fn sensitivity_at_constant_depth(
    depth: i32,
    quality: &JavaHistogram,
    log_odds_threshold: f64,
    sample_size: i32,
    allele_fraction: f64,
) -> Result<f64, String> {
    if depth == 0 {
        return Ok(0.0);
    }
    let mut wheel = RouletteWheel::new(trim_distribution(&quality.normalized()))?;
    let mut gaussian = JavaRandom::new(RANDOM_SEED);
    let mut uniform = Well19937c::new(RANDOM_SEED);
    let (average, deviation) = (quality.mean, quality.deviation);
    let mut called = 0;
    for _ in 0..sample_size {
        let alt_depth = jmath::binomial::inverse_cumulative_probability(
            depth,
            allele_fraction,
            uniform.next_double(),
        )
        .map_err(|e| format!("{e:?}"))?;
        let sum_of_qualities: i32 = if alt_depth < 10 {
            (0..alt_depth).map(|_| wheel.draw()).sum()
        } else {
            (alt_depth as f64 * average
                + gaussian.next_gaussian() * (alt_depth as f64).sqrt() * deviation)
                as i32
        };
        let threshold = 10.0
            * (alt_depth as f64 * -jmath::math::log10(allele_fraction)
                + (depth - alt_depth) as f64 * -jmath::math::log10(1.0 - allele_fraction)
                + log_odds_threshold);
        if sum_of_qualities as f64 > threshold {
            called += 1;
        }
    }
    Ok(called as f64 / sample_size as f64)
}

/// `TheoreticalSensitivityMetrics`.
#[derive(Debug, Clone, PartialEq)]
pub struct SensitivityRow {
    pub allele_fraction: f64,
    pub theoretical_sensitivity: f64,
    pub theoretical_sensitivity_q: i32,
    pub log_odds_threshold: f64,
    pub sample_size: i32,
}

/// A `Histogram<Integer>` as `TheoreticalSensitivity` reads it: `normalizeHistogram`'s view, which
/// is `get(i) / getSumOfValues()` for `i` below the number of BINS (so a histogram with a gap loses
/// its top keys there but not from the sum), and the mean and deviation over every bin.
pub struct JavaHistogram {
    pub values: Vec<f64>,
    pub sum: f64,
    pub mean: f64,
    pub deviation: f64,
}

impl JavaHistogram {
    /// From the bins, in key order.
    pub fn from_bins(bins: &[(f64, f64)]) -> Self {
        let by_key: std::collections::HashMap<i64, f64> =
            bins.iter().map(|(k, v)| (*k as i64, *v)).collect();
        let values = (0..bins.len())
            .map(|i| by_key.get(&(i as i64)).copied().unwrap_or(0.0))
            .collect();
        let count: f64 = bins.iter().map(|(_, v)| v).sum();
        let mean = bins.iter().map(|(k, v)| k * v).sum::<f64>() / count;
        let squares: f64 = bins
            .iter()
            .map(|(k, v)| v * jmath::strict_math::pow(k - mean, 2.0))
            .sum();
        JavaHistogram {
            values,
            sum: count,
            mean,
            deviation: (squares / (count - 1.0)).sqrt(),
        }
    }

    /// From an array with a bin at every index.
    pub fn from_dense(values: &[i64]) -> Self {
        let bins: Vec<(f64, f64)> = values
            .iter()
            .enumerate()
            .map(|(k, &v)| (k as f64, v as f64))
            .collect();
        Self::from_bins(&bins)
    }

    fn normalized(&self) -> Vec<f64> {
        self.values.iter().map(|v| v / self.sum).collect()
    }
}

/// `TheoreticalSensitivity.calculateSensitivities` over a depth and a base-quality histogram with a
/// bin at every index, which is how the WGS collectors hand them over.
pub fn calculate_sensitivities(
    sample_size: i32,
    depth: &[i64],
    quality: &[i64],
    allele_fractions: &[f64],
) -> Result<Vec<SensitivityRow>, String> {
    calculate_sensitivities_with(
        sample_size,
        &JavaHistogram::from_dense(depth),
        &JavaHistogram::from_dense(quality),
        allele_fractions,
    )
}

/// The same over `normalizeHistogram`'s view of a depth histogram, for a collector whose
/// histograms have bins only where something was counted.
pub fn calculate_sensitivities_with(
    sample_size: i32,
    depth: &JavaHistogram,
    quality: &JavaHistogram,
    allele_fractions: &[f64],
) -> Result<Vec<SensitivityRow>, String> {
    const DEPTH_BIN_WIDTH: f64 = 0.01;
    let log_odds_threshold = 6.2;
    let distribution = depth.normalized();
    let mut rows = Vec::new();
    for &allele_fraction in allele_fractions {
        if !(0.0..=1.0).contains(&allele_fraction) {
            return Err(
                "java.lang.IllegalArgumentException: Allele fractions must be between 0 and 1."
                    .to_string(),
            );
        }
        let mut sensitivity = 0.0;
        let mut current = 0usize;
        let mut right = 0.0;
        while current < distribution.len() {
            let mut delta = 0.0;
            while (delta == 0.0 && current < distribution.len())
                || (delta < DEPTH_BIN_WIDTH
                    && current < distribution.len()
                    && distribution[current] < DEPTH_BIN_WIDTH / 2.0)
            {
                delta += distribution[current];
                current += 1;
            }
            let left = right;
            right = sensitivity_at_constant_depth(
                current as i32,
                quality,
                log_odds_threshold,
                sample_size,
                allele_fraction,
            )?;
            sensitivity += delta * (left + right) / 2.0;
        }
        rows.push(SensitivityRow {
            allele_fraction,
            theoretical_sensitivity: sensitivity,
            theoretical_sensitivity_q: phred_from_error_probability(1.0 - sensitivity),
            log_odds_threshold,
            sample_size,
        });
    }
    Ok(rows)
}

#[cfg(test)]
mod well_tests {
    use super::*;

    /// The first draws of `new Well19937c(51L)`, of a `BinomialDistribution(37, 0.1)` sampled from
    /// another, and of `new Random(51).nextGaussian()`, printed by Commons Math 3.5 and JDK 17 in
    /// the oracle container.
    #[test]
    fn the_generators_draw_what_the_reference_draws() {
        let mut well = Well19937c::new(51);
        let doubles: Vec<f64> = (0..5).map(|_| well.next_double()).collect();
        assert_eq!(
            doubles,
            [
                0.6236127482818385,
                0.31954229124778966,
                0.960406052784996,
                0.3707656267778141,
                0.541059975047363
            ]
        );
        let mut uniform = Well19937c::new(51);
        let samples: Vec<i32> = (0..20)
            .map(|_| {
                jmath::binomial::inverse_cumulative_probability(37, 0.1, uniform.next_double())
                    .unwrap()
            })
            .collect();
        assert_eq!(
            samples,
            [4, 3, 7, 3, 4, 8, 2, 5, 4, 5, 2, 6, 3, 3, 3, 4, 4, 6, 4, 5]
        );
        let mut random = JavaRandom::new(51);
        let gaussians: Vec<f64> = (0..3).map(|_| random.next_gaussian()).collect();
        assert_eq!(
            gaussians,
            [0.7059203462238288, 0.8721702467442611, -0.8754653493198823]
        );
    }
}
