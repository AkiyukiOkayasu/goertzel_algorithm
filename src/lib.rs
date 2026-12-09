//! # Goertzel algorithm
//!
//! This crate provides a Goertzel algorithm implementation.
//!
//! # Example
//!
//! ```
//! use goertzel_algorithm::Goertzel;
//! use approx::{assert_relative_eq, assert_relative_ne};
//!
//! const SAMPLE_RATE: u32 = 48_000u32;
//! const TARGET_FREQUENCY: f32 = 750.0f32;
//! const BLOCK_SIZE: u32 = 128u32;
//! let phase_increment = TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
//! let mut phase = 0.0f32;
//!
//! let mut goertzel = Goertzel::new();
//! goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
//!
//! for i in 0..BLOCK_SIZE {
//!     let input = phase.sin();//Generate a sine wave same frequency as the target frequency
//!     if let Some(mag_phase) = goertzel.process_sample(&input) {
//!         println!("{}: {}", i, mag_phase.magnitude);//127: 1.0
//!     }
//!
//!     phase += phase_increment;
//!     if phase >= std::f32::consts::PI * 2.0f32 {
//!         phase -= std::f32::consts::PI * 2.0f32;
//!     }
//! }            
//! ```
//!
//! # Non-power-of-two block size
//!
//! Unlike an FFT, the block size does not have to be a power of 2.
//! A 100-sample block at 48 kHz has a 480 Hz bin width.
//!
//! ```
//! use goertzel_algorithm::OptimizedGoertzel;
//!
//! const SAMPLE_RATE: u32 = 48_000;
//! const TARGET_FREQUENCY: f32 = 960.0; // 2 bins of a 100-sample block
//! const BLOCK_SIZE: u32 = 100;
//!
//! let mut goertzel = OptimizedGoertzel::new();
//! goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
//!
//! let phase_increment = TARGET_FREQUENCY * core::f32::consts::TAU / SAMPLE_RATE as f32;
//! let mut phase = 0.0f32;
//! let mut samples = [0.0f32; BLOCK_SIZE as usize];
//! for sample in samples.iter_mut() {
//!     *sample = phase.sin();
//!     phase += phase_increment;
//!     if phase >= core::f32::consts::TAU {
//!         phase -= core::f32::consts::TAU;
//!     }
//! }
//!
//! let magnitude = goertzel.process_block(&samples);
//! assert!((magnitude - 1.0).abs() < 0.001);
//! ```
//!
//! # Fixed-point
//!
//! Enable the `fixed-point` feature to use `FixedGoertzel`.
//! It processes `i16` samples with integer arithmetic and avoids software floating-point on FPU-less MCUs such as the RP2040.

#![deny(missing_docs)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![cfg_attr(not(test), no_std)]

use core::f32::consts::PI;

#[cfg(feature = "fixed-point")]
mod fixed_point;

#[cfg(feature = "fixed-point")]
#[cfg_attr(docsrs, doc(cfg(feature = "fixed-point")))]
pub use fixed_point::FixedGoertzel;

/// Magnitude and phase of a detected frequency.
#[derive(Clone, Copy, Debug, Default)]
pub struct MagnitudePhase {
    /// Normalized magnitude. A full-scale sine input gives approximately 1.0.
    pub magnitude: f32,
    /// Phase in radians.
    pub phase: f32,
}

#[inline]
fn goertzel_block(coeff: f32, samples: &[f32]) -> (f32, f32) {
    let mut q1 = 0.0f32;
    let mut q2 = 0.0f32;
    for &input in samples {
        let q0 = coeff * q1 - q2 + input;
        q2 = q1;
        q1 = q0;
    }
    (q1, q2)
}

/// Basic Goertzel algorithm.
///
/// It calculates the magnitude and phase of the frequency.
pub struct Goertzel {
    q1: f32,
    q2: f32,
    coeff: f32,
    cosine: f32,
    sine: f32,
    block_size: u32,
    norm: f32,
    counter: u32,
}

impl Goertzel {
    /// Creates a new instance.
    ///
    /// Call [`prepare`](Self::prepare) before processing samples.
    pub fn new() -> Self {
        Self {
            q1: 0.0f32,
            q2: 0.0f32,
            coeff: 0.0f32,
            cosine: 0.0f32,
            sine: 0.0f32,
            block_size: 128u32,
            norm: 2.0f32 / 128.0f32,
            counter: 0u32,
        }
    }

    /// Prepare the Goertzel algorithm's coefficients.
    ///
    /// # Arguments
    ///
    /// * 'sample_rate' - The sample rate of the input signal.
    /// * 'target_frequency' - The frequency to detect.
    /// * 'block_size' - The number of samples to process at a time. It is like FFT size, but does not have to be a power of 2.
    ///
    /// # Panics
    ///
    /// Panics if `sample_rate` or `block_size` is zero.
    pub fn prepare(&mut self, sample_rate: u32, target_frequency: f32, block_size: u32) {
        assert!(sample_rate > 0);
        assert!(block_size > 0);
        let w = 2.0f32 * PI * target_frequency / sample_rate as f32;
        self.cosine = libm::cosf(w);
        self.sine = libm::sinf(w);
        self.coeff = 2.0f32 * self.cosine;

        self.block_size = block_size;
        self.norm = 2.0f32 / block_size as f32;

        self.q1 = 0.0f32;
        self.q2 = 0.0f32;
        self.counter = 0u32;
    }

    /// Process a sample.
    ///
    /// # Arguments
    ///
    /// * 'input' - The sample to add.
    ///
    /// # Returns
    ///
    /// Returns the magnitude and phase of the frequency if a block is completed, otherwise None.
    /// Magnitude is normalized to [0.0, 1.0].
    #[inline]
    #[must_use]
    pub fn process_sample(&mut self, input: &f32) -> Option<MagnitudePhase> {
        let q0 = self.coeff * self.q1 - self.q2 + input;
        self.q2 = self.q1;
        self.q1 = q0;

        self.counter += 1;
        if self.counter >= self.block_size {
            // Basic goertzel (magnitude and phase)
            let real = self.q1 - self.q2 * self.cosine;
            let imag = self.q2 * self.sine;
            let magnitude = libm::sqrtf(real * real + imag * imag);
            let phase = libm::atan2f(imag, real);

            // optimized goertzel (only magnitude)
            /*
            let magnitude = libm::sqrtf(
                (self.q1 * self.q1) + (self.q2 * self.q2) - (self.q1 * self.q2 * self.coeff),
            );
            */

            let normalized_magnitude = magnitude * self.norm; //[0.0, 1.0]

            self.q1 = 0.0f32;
            self.q2 = 0.0f32;
            self.counter = 0u32;

            Some(MagnitudePhase {
                magnitude: normalized_magnitude,
                phase,
            })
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
    /// Returns the magnitude and phase of the frequency.
    /// Magnitude is normalized to [0.0, 1.0].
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
    pub fn process_block(&mut self, samples: &[f32]) -> MagnitudePhase {
        assert_eq!(samples.len(), self.block_size as usize);
        debug_assert_eq!(self.counter, 0u32);

        let (q1, q2) = goertzel_block(self.coeff, samples);
        let real = q1 - q2 * self.cosine;
        let imag = q2 * self.sine;
        let magnitude = libm::sqrtf(real * real + imag * imag);
        let phase = libm::atan2f(imag, real);

        self.q1 = 0.0f32;
        self.q2 = 0.0f32;
        self.counter = 0u32;

        MagnitudePhase {
            magnitude: magnitude * self.norm,
            phase,
        }
    }
}

impl Default for Goertzel {
    fn default() -> Self {
        Self::new()
    }
}

/// Optimized Goertzel algorithm.
///
/// It only calculates the magnitude.
/// ```
/// use goertzel_algorithm::OptimizedGoertzel;
/// use approx::{assert_relative_eq, assert_relative_ne};
///
/// const SAMPLE_RATE: u32 = 48_000u32;
/// const TARGET_FREQUENCY: f32 = 750.0f32;
/// const BLOCK_SIZE: u32 = 128u32;
/// let phase_increment = TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
/// let mut phase = 0.0f32;
///
/// let mut goertzel = OptimizedGoertzel::new();
/// goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
///
/// for i in 0..BLOCK_SIZE {
///     let input = phase.sin();//Generate a sine wave same frequency as the target frequency
///     if let Some(magnitude) = goertzel.process_sample(&input) {
///         println!("{}: {}", i, magnitude);//127: 1.0
///     }
///
///     phase += phase_increment;
///     if phase >= std::f32::consts::PI * 2.0f32 {
///         phase -= std::f32::consts::PI * 2.0f32;
///     }
/// }            
/// ```
pub struct OptimizedGoertzel {
    q1: f32,
    q2: f32,
    coeff: f32,
    block_size: u32,
    norm: f32,
    counter: u32,
}

impl OptimizedGoertzel {
    /// Creates a new instance.
    ///
    /// Call [`prepare`](Self::prepare) before processing samples.
    pub fn new() -> Self {
        Self {
            q1: 0.0f32,
            q2: 0.0f32,
            coeff: 0.0f32,
            block_size: 128u32,
            norm: 2.0f32 / 128.0f32,
            counter: 0u32,
        }
    }

    /// Prepare the Goertzel algorithm's coefficients.
    ///
    /// # Arguments
    ///
    /// * 'sample_rate' - The sample rate of the input signal.
    /// * 'target_frequency' - The frequency to detect.
    /// * 'block_size' - The number of samples to process at a time. It is like FFT size, but does not have to be a power of 2.
    ///
    /// # Panics
    ///
    /// Panics if `sample_rate` or `block_size` is zero.
    pub fn prepare(&mut self, sample_rate: u32, target_frequency: f32, block_size: u32) {
        assert!(sample_rate > 0);
        assert!(block_size > 0);
        let w = 2.0f32 * PI * target_frequency / sample_rate as f32;
        self.coeff = 2.0f32 * libm::cosf(w);

        self.block_size = block_size;
        self.norm = 2.0f32 / block_size as f32;

        self.q1 = 0.0f32;
        self.q2 = 0.0f32;
        self.counter = 0u32;
    }

    /// Process a sample.
    ///
    /// # Arguments
    ///
    /// * 'input' - The sample to add.
    ///
    /// # Returns
    ///
    /// Returns the magnitude of the frequency if a block is completed, otherwise None.
    /// Magnitude is normalized to [0.0, 1.0].
    #[inline]
    #[must_use]
    pub fn process_sample(&mut self, input: &f32) -> Option<f32> {
        let q0 = self.coeff * self.q1 - self.q2 + input;
        self.q2 = self.q1;
        self.q1 = q0;

        self.counter += 1;
        if self.counter >= self.block_size {
            // optimized goertzel (only magnitude)
            let magnitude = libm::sqrtf(
                (self.q1 * self.q1) + (self.q2 * self.q2) - (self.q1 * self.q2 * self.coeff),
            );

            let normalized_magnitude = magnitude * self.norm; //[0.0, 1.0]

            self.q1 = 0.0f32;
            self.q2 = 0.0f32;
            self.counter = 0u32;

            Some(normalized_magnitude)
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
    /// Returns the magnitude of the frequency.
    /// Magnitude is normalized to [0.0, 1.0].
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
    pub fn process_block(&mut self, samples: &[f32]) -> f32 {
        assert_eq!(samples.len(), self.block_size as usize);
        debug_assert_eq!(self.counter, 0u32);

        let (q1, q2) = goertzel_block(self.coeff, samples);
        let magnitude = libm::sqrtf(q1 * q1 + q2 * q2 - q1 * q2 * self.coeff);

        self.q1 = 0.0f32;
        self.q2 = 0.0f32;
        self.counter = 0u32;

        magnitude * self.norm
    }
}

impl Default for OptimizedGoertzel {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::{assert_relative_eq, assert_relative_ne};

    fn test_signal() -> [f32; 128] {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        let phase_increment =
            TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
        let mut phase = 0.0f32;
        let mut samples = [0.0f32; 128];
        for sample in samples.iter_mut() {
            *sample = phase.sin();
            phase += phase_increment;
            if phase >= std::f32::consts::PI * 2.0f32 {
                phase -= std::f32::consts::PI * 2.0f32;
            }
        }
        samples
    }

    fn non_power_of_two_signal() -> [f32; 100] {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 960.0f32;
        let phase_increment = TARGET_FREQUENCY * std::f32::consts::TAU / SAMPLE_RATE as f32;
        let mut phase = 0.0f32;
        let mut samples = [0.0f32; 100];
        for sample in samples.iter_mut() {
            *sample = phase.sin();
            phase += phase_increment;
            if phase >= std::f32::consts::TAU {
                phase -= std::f32::consts::TAU;
            }
        }
        samples
    }

    #[test]
    fn same_freq_basic() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let phase_increment =
            TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
        let mut phase = 0.0f32;

        let mut goertzel = Goertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        for _k in 0..100 {
            for i in 0..BLOCK_SIZE {
                let input = phase.sin();
                if let Some(v) = goertzel.process_sample(&input) {
                    assert_eq!(i, BLOCK_SIZE - 1);
                    assert_relative_eq!(v.magnitude, 1.0f32, epsilon = 0.0001f32);
                }
                phase += phase_increment;
                if phase >= std::f32::consts::PI * 2.0f32 {
                    phase -= std::f32::consts::PI * 2.0f32;
                }
            }
        }
    }

    #[test]
    fn same_freq_optimized() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let phase_increment =
            TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
        let mut phase = 0.0f32;

        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        for _k in 0..100 {
            for i in 0..BLOCK_SIZE {
                let input = phase.sin();
                if let Some(mag) = goertzel.process_sample(&input) {
                    assert_eq!(i, BLOCK_SIZE - 1);
                    assert_relative_eq!(mag, 1.0f32, epsilon = 0.0001f32);
                }
                phase += phase_increment;
                if phase >= std::f32::consts::PI * 2.0f32 {
                    phase -= std::f32::consts::PI * 2.0f32;
                }
            }
        }
    }

    #[test]
    fn different_freq_basic() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let phase_increment =
            TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
        let mut phase = 0.0f32;

        let mut goertzel = Goertzel::new();
        goertzel.prepare(SAMPLE_RATE, 2000.0f32, BLOCK_SIZE);

        for _k in 0..100 {
            for i in 0..BLOCK_SIZE {
                let input = phase.sin();
                if let Some(v) = goertzel.process_sample(&input) {
                    assert_eq!(i, BLOCK_SIZE - 1);
                    assert_relative_ne!(v.magnitude, 0.0001f32);
                }
                phase += phase_increment;
                if phase >= std::f32::consts::PI * 2.0f32 {
                    phase -= std::f32::consts::PI * 2.0f32;
                }
            }
        }
    }

    #[test]
    fn different_freq_optimized() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let phase_increment =
            TARGET_FREQUENCY * std::f32::consts::PI * 2.0f32 * (1.0f32 / SAMPLE_RATE as f32);
        let mut phase = 0.0f32;

        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, 2000.0f32, BLOCK_SIZE);

        for _k in 0..100 {
            for i in 0..BLOCK_SIZE {
                let input = phase.sin();
                if let Some(mag) = goertzel.process_sample(&input) {
                    assert_eq!(i, BLOCK_SIZE - 1);
                    assert_relative_ne!(mag, 0.0001f32);
                }
                phase += phase_increment;
                if phase >= std::f32::consts::PI * 2.0f32 {
                    phase -= std::f32::consts::PI * 2.0f32;
                }
            }
        }
    }

    #[test]
    fn block_matches_sample_basic() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let samples = test_signal();

        let mut streaming = Goertzel::new();
        streaming.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let mut last = None;
        for sample in samples.iter() {
            last = streaming.process_sample(sample);
        }
        let streaming = last.unwrap();

        let mut block = Goertzel::new();
        block.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let block = block.process_block(&samples);

        assert_relative_eq!(streaming.magnitude, block.magnitude, epsilon = 0.0001f32);
        assert_relative_eq!(streaming.phase, block.phase, epsilon = 0.0001f32);
    }

    #[test]
    fn block_matches_sample_optimized() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 750.0f32;
        const BLOCK_SIZE: u32 = 128u32;
        let samples = test_signal();

        let mut streaming = OptimizedGoertzel::new();
        streaming.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let mut last = None;
        for sample in samples.iter() {
            last = streaming.process_sample(sample);
        }
        let streaming = last.unwrap();

        let mut block = OptimizedGoertzel::new();
        block.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let block = block.process_block(&samples);

        assert_relative_eq!(streaming, block, epsilon = 0.0001f32);
    }

    #[test]
    #[should_panic]
    fn block_requires_full_block() {
        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(48_000, 750.0, 128);
        let samples = [0.0f32; 64];
        let _ = goertzel.process_block(&samples);
    }

    #[test]
    fn non_power_of_two_block_size_basic() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 960.0f32;
        const BLOCK_SIZE: u32 = 100u32;
        let samples = non_power_of_two_signal();

        let mut streaming = Goertzel::new();
        streaming.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let mut last = None;
        for sample in samples.iter() {
            last = streaming.process_sample(sample);
        }
        let streaming = last.unwrap();

        let mut block = Goertzel::new();
        block.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let block = block.process_block(&samples);

        assert_relative_eq!(streaming.magnitude, block.magnitude, epsilon = 0.001f32);
        assert_relative_eq!(streaming.phase, block.phase, epsilon = 0.001f32);
        assert_relative_eq!(block.magnitude, 1.0f32, epsilon = 0.001f32);
    }

    #[test]
    fn non_power_of_two_block_size_optimized() {
        const SAMPLE_RATE: u32 = 48_000u32;
        const TARGET_FREQUENCY: f32 = 960.0f32;
        const BLOCK_SIZE: u32 = 100u32;
        let samples = non_power_of_two_signal();

        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE);
        let magnitude = goertzel.process_block(&samples);

        assert_relative_eq!(magnitude, 1.0f32, epsilon = 0.001f32);
    }

    #[test]
    fn basic_default_matches_new() {
        let samples = test_signal();

        let mut default = Goertzel::default();
        default.prepare(48_000, 750.0, 128);
        let mut new = Goertzel::new();
        new.prepare(48_000, 750.0, 128);

        let default = default.process_block(&samples);
        let new = new.process_block(&samples);
        assert_relative_eq!(default.magnitude, new.magnitude, epsilon = 0.0001f32);
        assert_relative_eq!(default.phase, new.phase, epsilon = 0.0001f32);
    }

    #[test]
    fn optimized_default_matches_new() {
        let samples = test_signal();

        let mut default = OptimizedGoertzel::default();
        default.prepare(48_000, 750.0, 128);
        let mut new = OptimizedGoertzel::new();
        new.prepare(48_000, 750.0, 128);

        assert_relative_eq!(
            default.process_block(&samples),
            new.process_block(&samples),
            epsilon = 0.0001f32
        );
    }

    #[test]
    #[should_panic]
    fn basic_prepare_rejects_zero_sample_rate() {
        let mut goertzel = Goertzel::new();
        goertzel.prepare(0, 750.0, 128);
    }

    #[test]
    #[should_panic]
    fn basic_prepare_rejects_zero_block_size() {
        let mut goertzel = Goertzel::new();
        goertzel.prepare(48_000, 750.0, 0);
    }

    #[test]
    #[should_panic]
    fn optimized_prepare_rejects_zero_sample_rate() {
        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(0, 750.0, 128);
    }

    #[test]
    #[should_panic]
    fn optimized_prepare_rejects_zero_block_size() {
        let mut goertzel = OptimizedGoertzel::new();
        goertzel.prepare(48_000, 750.0, 0);
    }
}
