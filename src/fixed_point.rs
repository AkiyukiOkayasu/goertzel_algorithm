//! Fixed-point Goertzel algorithm.
//!
//! This module processes `i16` samples with Q15 coefficients and integer state.
//! No floating-point operation is performed in the sample loop.

use core::f32::consts::PI;

/// Fixed-point Goertzel algorithm.
///
/// It calculates the magnitude of the frequency from `i16` samples.
/// The magnitude is scaled so that a full-scale sine at the target frequency is approximately 32767.
/// It is not clamped; off-bin signals can produce larger values.
///
/// # Example
///
/// ```
/// use goertzel_algorithm::FixedGoertzel;
///
/// const SAMPLE_RATE: u32 = 48_000;
/// const TARGET_FREQUENCY: f32 = 750.0;
/// const BLOCK_SIZE: u32 = 128;
///
/// let mut goertzel = FixedGoertzel::new();
/// goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
///
/// let mut samples = [0i16; BLOCK_SIZE as usize];
/// let phase_increment = TARGET_FREQUENCY * core::f32::consts::TAU / SAMPLE_RATE as f32;
/// let mut phase = 0.0f32;
/// for sample in samples.iter_mut() {
///     *sample = (phase.sin() * i16::MAX as f32) as i16;
///     phase += phase_increment;
///     if phase >= core::f32::consts::TAU {
///         phase -= core::f32::consts::TAU;
///     }
/// }
///
/// let magnitude = goertzel.process_block(&samples);
/// assert!(magnitude > 32_000);
/// ```
///
/// # Input scaling
///
/// Samples are interpreted as full-scale `i16` values.
/// For a 12-bit ADC, shift the samples left by 4 bits.
///
/// # State range
///
/// The state is stored as `i32`.
/// For full-scale `i16` input, the approximate maximum is
/// `32767 * block_size / (4 * sin(pi * target_frequency / sample_rate))`.
/// Keep this below `i32::MAX`, or scale the input down, for very low frequencies or long blocks.
///
/// # Accuracy
///
/// The Q15 coefficient quantizes the target frequency.
/// The error is usually negligible for audio, but it can shift the center frequency when `target_frequency` is very small compared with `sample_rate`.
pub struct FixedGoertzel {
    coeff_q15: i32,
    block_size: u32,
    inv_q32: u64,
    counter: u32,
    q1: i32,
    q2: i32,
}

impl FixedGoertzel {
    /// Creates a new instance.
    ///
    /// Call [`prepare`](Self::prepare) before processing samples.
    pub fn new() -> Self {
        Self {
            coeff_q15: 0,
            block_size: 128,
            inv_q32: (2u64 << 32) / 128,
            counter: 0,
            q1: 0,
            q2: 0,
        }
    }

    /// Prepare the Goertzel algorithm's coefficients.
    ///
    /// # Arguments
    ///
    /// * 'sample_rate' - The sample rate of the input signal.
    /// * 'target_frequency' - The frequency to detect.
    /// * 'block_size' - The number of samples to process at a time. It does not have to be a power of 2.
    ///
    /// # Panics
    ///
    /// Panics if `sample_rate` or `block_size` is zero.
    pub fn prepare(&mut self, sample_rate: u32, target_frequency: f32, block_size: u32) {
        assert!(sample_rate > 0);
        assert!(block_size > 0);

        let w = 2.0f32 * PI * target_frequency / sample_rate as f32;
        let coeff = 2.0f32 * libm::cosf(w) * 32768.0;
        self.coeff_q15 = round_to_i32(coeff);

        self.block_size = block_size;
        self.inv_q32 = (2u64 << 32) / block_size as u64;
        self.counter = 0;
        self.q1 = 0;
        self.q2 = 0;
    }

    /// Process a sample.
    ///
    /// # Arguments
    ///
    /// * 'input' - The sample to add.
    ///
    /// # Returns
    ///
    /// Returns the Q15 magnitude of the frequency if a block is completed, otherwise None.
    #[inline]
    #[must_use]
    pub fn process_sample(&mut self, input: i16) -> Option<i32> {
        let q0 = mul_q15(self.coeff_q15, self.q1) - self.q2 + input as i32;
        self.q2 = self.q1;
        self.q1 = q0;

        self.counter += 1;
        if self.counter >= self.block_size {
            let power = power_q15(self.coeff_q15, self.q1, self.q2);
            let magnitude = magnitude_q15(power, self.inv_q32);

            self.q1 = 0;
            self.q2 = 0;
            self.counter = 0;

            Some(magnitude)
        } else {
            None
        }
    }

    /// Process a complete block.
    ///
    /// # Arguments
    ///
    /// * 'samples' - The samples of one block.
    ///
    /// # Returns
    ///
    /// Returns the Q15 magnitude of the frequency.
    ///
    /// # Panics
    ///
    /// Panics if `samples.len()` is not equal to the block size passed to `prepare`.
    ///
    /// # Note
    ///
    /// The internal streaming state is reset after processing.
    #[inline]
    #[must_use]
    pub fn process_block(&mut self, samples: &[i16]) -> i32 {
        assert_eq!(samples.len(), self.block_size as usize);
        debug_assert_eq!(self.counter, 0);

        let (q1, q2) = goertzel_block_q15(self.coeff_q15, samples);
        let magnitude = magnitude_q15(power_q15(self.coeff_q15, q1, q2), self.inv_q32);

        self.q1 = 0;
        self.q2 = 0;
        self.counter = 0;

        magnitude
    }

    /// Process a complete block and return the unnormalized power.
    ///
    /// This avoids the integer square root when only a threshold comparison is needed.
    /// The power is `q1^2 + q2^2 - q1 * q2 * coeff`, where `coeff` is the Q15 coefficient.
    /// It scales with the square of the input amplitude and the square of the block size.
    ///
    /// # Arguments
    ///
    /// * 'samples' - The samples of one block.
    ///
    /// # Returns
    ///
    /// Returns the power of the frequency.
    ///
    /// # Panics
    ///
    /// Panics if `samples.len()` is not equal to the block size passed to `prepare`.
    ///
    /// # Note
    ///
    /// The internal streaming state is reset after processing.
    #[inline]
    #[must_use]
    pub fn process_block_power(&mut self, samples: &[i16]) -> i64 {
        assert_eq!(samples.len(), self.block_size as usize);
        debug_assert_eq!(self.counter, 0);

        let (q1, q2) = goertzel_block_q15(self.coeff_q15, samples);
        let power = power_q15(self.coeff_q15, q1, q2);

        self.q1 = 0;
        self.q2 = 0;
        self.counter = 0;

        power
    }
}

impl Default for FixedGoertzel {
    fn default() -> Self {
        Self::new()
    }
}

fn round_to_i32(value: f32) -> i32 {
    if value >= 0.0 {
        (value + 0.5) as i32
    } else {
        (value - 0.5) as i32
    }
}

// (coeff_q15 * q) >> 15 is computed with two 32-bit multiplies.
#[inline(always)]
fn mul_q15(coeff_q15: i32, q: i32) -> i32 {
    let hi = q >> 15;
    let lo = q & 0x7fff;
    coeff_q15
        .wrapping_mul(hi)
        .wrapping_add((coeff_q15 * lo) >> 15)
}

#[inline]
fn goertzel_block_q15(coeff_q15: i32, samples: &[i16]) -> (i32, i32) {
    let mut q1 = 0i32;
    let mut q2 = 0i32;
    for &input in samples {
        let q0 = mul_q15(coeff_q15, q1) - q2 + input as i32;
        q2 = q1;
        q1 = q0;
    }
    (q1, q2)
}

#[inline]
fn power_q15(coeff_q15: i32, q1: i32, q2: i32) -> i64 {
    let q1 = q1 as i64;
    let q2 = q2 as i64;
    q1 * q1 + q2 * q2 - ((q1 * q2) >> 15) * coeff_q15 as i64
}

fn magnitude_q15(power: i64, inv_q32: u64) -> i32 {
    let power = if power > 0 { power as u64 } else { 0 };
    let magnitude = isqrt(power);
    ((magnitude * inv_q32) >> 32) as i32
}

fn isqrt(mut value: u64) -> u64 {
    let mut result = 0u64;
    let mut bit = 1u64 << 62;
    while bit > value {
        bit >>= 2;
    }
    while bit != 0 {
        if value >= result + bit {
            value -= result + bit;
            result = (result >> 1) + bit;
        } else {
            result >>= 1;
        }
        bit >>= 2;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::OptimizedGoertzel;
    use approx::assert_relative_eq;

    const SAMPLE_RATE: u32 = 48_000;
    const TARGET_FREQUENCY: f32 = 750.0;
    const BLOCK_SIZE: u32 = 128;

    fn samples_i16<const N: usize>(frequency: f32) -> [i16; N] {
        let phase_increment = frequency * core::f32::consts::TAU / SAMPLE_RATE as f32;
        let mut phase = 0.0f32;
        let mut samples = [0i16; N];
        for sample in samples.iter_mut() {
            *sample = (phase.sin() * i16::MAX as f32) as i16;
            phase += phase_increment;
            if phase >= core::f32::consts::TAU {
                phase -= core::f32::consts::TAU;
            }
        }
        samples
    }

    fn f32_magnitude<const N: usize>(samples: &[i16], target_frequency: f32) -> f32 {
        let mut samples_f32 = [0.0f32; N];
        for (dst, &src) in samples_f32.iter_mut().zip(samples.iter()) {
            *dst = src as f32 / 32768.0;
        }

        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, target_frequency, N as u32);
        goertzel.process_block(&samples_f32) * 32768.0
    }

    #[test]
    fn same_freq() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);
        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);

        let magnitude = goertzel.process_block(&samples);
        let reference = f32_magnitude::<128>(&samples, TARGET_FREQUENCY);

        assert_relative_eq!(magnitude as f32, reference, epsilon = 100.0f32);
        assert!(magnitude > 32_000);
    }

    #[test]
    fn different_freq() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);
        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, 2000.0f32, BLOCK_SIZE);

        let magnitude = goertzel.process_block(&samples);
        let reference = f32_magnitude::<128>(&samples, 2000.0f32);

        assert_relative_eq!(magnitude as f32, reference, epsilon = 100.0f32);
    }

    #[test]
    fn block_matches_sample() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);

        let mut streaming = FixedGoertzel::new();
        streaming.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let mut last = None;
        for &sample in samples.iter() {
            last = streaming.process_sample(sample);
        }

        let mut block = FixedGoertzel::new();
        block.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let magnitude = block.process_block(&samples);

        assert_eq!(last.unwrap(), magnitude);
    }

    #[test]
    fn power_matches_magnitude() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);

        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let power = goertzel.process_block_power(&samples);
        let magnitude = goertzel.process_block(&samples);

        assert_eq!(magnitude, magnitude_q15(power, goertzel.inv_q32));
    }

    #[test]
    fn default_matches_new() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);

        let mut default = FixedGoertzel::default();
        default.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let mut new = FixedGoertzel::new();
        new.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);

        assert_eq!(default.process_block(&samples), new.process_block(&samples));
    }

    #[test]
    fn silence_returns_zero() {
        let samples = [0i16; 128];

        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);

        assert_eq!(goertzel.process_block(&samples), 0);
        assert_eq!(goertzel.process_block_power(&samples), 0);
    }

    #[test]
    fn multiple_blocks_reset() {
        let samples = samples_i16::<128>(TARGET_FREQUENCY);

        let mut streaming = FixedGoertzel::new();
        streaming.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);

        for _ in 0..2 {
            let mut last = None;
            for &sample in samples.iter() {
                last = streaming.process_sample(sample);
            }

            let mut block = FixedGoertzel::new();
            block.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
            assert_eq!(last.unwrap(), block.process_block(&samples));
        }
    }

    #[test]
    fn low_frequency_accuracy() {
        const FREQUENCY: f32 = 100.0;
        let samples = samples_i16::<128>(FREQUENCY);

        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, FREQUENCY, BLOCK_SIZE);
        let magnitude = goertzel.process_block(&samples);

        let reference = f32_magnitude::<128>(&samples, FREQUENCY);
        assert_relative_eq!(magnitude as f32, reference, epsilon = reference * 0.01f32);
    }

    #[test]
    fn non_power_of_two_block_size() {
        const BLOCK_SIZE: u32 = 100;
        const FREQUENCY: f32 = 960.0;
        let samples = samples_i16::<100>(FREQUENCY);

        let mut streaming = FixedGoertzel::new();
        streaming.prepare(SAMPLE_RATE, FREQUENCY, BLOCK_SIZE);
        let mut last = None;
        for &sample in samples.iter() {
            last = streaming.process_sample(sample);
        }

        let mut block = FixedGoertzel::new();
        block.prepare(SAMPLE_RATE, FREQUENCY, BLOCK_SIZE);
        let magnitude = block.process_block(&samples);

        assert_eq!(last.unwrap(), magnitude);
        assert!(magnitude > 32_000);

        let reference = f32_magnitude::<100>(&samples, FREQUENCY);
        assert_relative_eq!(magnitude as f32, reference, epsilon = 100.0f32);
    }

    #[test]
    fn mul_q15_matches_i64() {
        for coeff in [-65536, -32768, 0, 32768, 65220, 65536] {
            for q in [
                -1_000_000_000,
                -((1 << 30) - 1),
                -32768,
                -1,
                0,
                1,
                32768,
                (1 << 30) - 1,
                1_000_000_000,
            ] {
                let expected = ((coeff as i64 * q as i64) >> 15) as i32;
                assert_eq!(mul_q15(coeff, q), expected);
            }
        }
    }

    #[test]
    fn round_to_i32_rounds() {
        assert_eq!(round_to_i32(0.0), 0);
        assert_eq!(round_to_i32(0.4), 0);
        assert_eq!(round_to_i32(0.5), 1);
        assert_eq!(round_to_i32(1.4), 1);
        assert_eq!(round_to_i32(1.5), 2);
        assert_eq!(round_to_i32(-0.4), 0);
        assert_eq!(round_to_i32(-0.5), -1);
        assert_eq!(round_to_i32(-1.4), -1);
        assert_eq!(round_to_i32(-1.5), -2);
    }

    #[test]
    fn isqrt_matches_expected() {
        for value in 0u64..=1024 {
            let root = isqrt(value);
            assert!(root * root <= value);
            assert!((root + 1) * (root + 1) > value);
        }

        for root in [1u64, 10, 1000, 1_000_000, 4_294_967_295] {
            let value = root * root;
            assert_eq!(isqrt(value), root);
            assert_eq!(isqrt(value - 1), root - 1);
            assert_eq!(isqrt(value + 1), root);
        }
    }

    #[test]
    #[should_panic]
    fn sample_rate_zero_panics() {
        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(0, TARGET_FREQUENCY, BLOCK_SIZE);
    }

    #[test]
    #[should_panic]
    fn block_size_zero_panics() {
        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, 0);
    }

    #[test]
    #[should_panic]
    fn block_requires_full_block() {
        let mut goertzel = FixedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let samples = [0i16; 64];
        let _ = goertzel.process_block(&samples);
    }
}
