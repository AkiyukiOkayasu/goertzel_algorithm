//! Regression test for numerical compatibility with v0.1.0.
//!
//! The reference values were produced by goertzel_algorithm 0.1.0.

// The reference values keep the full decimal form of the v0.1.0 f32 outputs.
#![allow(clippy::excessive_precision)]

use approx::assert_relative_eq;
use goertzel_algorithm::{Goertzel, OptimizedGoertzel};
use std::f32::consts::TAU;

struct Case {
    sample_rate: u32,
    target_frequency: f32,
    block_size: usize,
    magnitude: f32,
    phase: f32,
    optimized_magnitude: f32,
}

const CASES: &[Case] = &[
    Case {
        sample_rate: 48_000,
        target_frequency: 750.0,
        block_size: 128,
        magnitude: 9.999998212e-1,
        phase: -1.298970342e0,
        optimized_magnitude: 1.000000000e0,
    },
    Case {
        sample_rate: 48_000,
        target_frequency: 960.0,
        block_size: 100,
        magnitude: 1.000002146e0,
        phase: -1.326467633e0,
        optimized_magnitude: 1.000000000e0,
    },
    Case {
        sample_rate: 44_100,
        target_frequency: 440.0,
        block_size: 64,
        magnitude: 1.013710737e0,
        phase: 2.937844038e0,
        optimized_magnitude: 1.013710499e0,
    },
    Case {
        sample_rate: 16_000,
        target_frequency: 1000.0,
        block_size: 127,
        magnitude: 1.007865667e0,
        phase: -1.985833526e0,
        optimized_magnitude: 1.007865787e0,
    },
    Case {
        sample_rate: 48_000,
        target_frequency: 100.0,
        block_size: 128,
        magnitude: 1.493320942e0,
        phase: 7.327071428e-1,
        optimized_magnitude: 1.493148446e0,
    },
    Case {
        sample_rate: 96_000,
        target_frequency: 12_000.0,
        block_size: 333,
        magnitude: 9.977826476e-1,
        phase: 1.942806602e0,
        optimized_magnitude: 9.977826476e-1,
    },
];

fn signal(case: &Case) -> Vec<f32> {
    let increment = case.target_frequency * TAU / case.sample_rate as f32;
    let mut phase = 0.37f32;
    let mut samples = vec![0.0f32; case.block_size];
    for sample in samples.iter_mut() {
        *sample = phase.sin();
        phase += increment;
        if phase >= TAU {
            phase -= TAU;
        }
    }
    samples
}

#[test]
fn matches_v0_1_0_magnitude_and_phase() {
    for case in CASES {
        let samples = signal(case);

        let mut basic = Goertzel::new();
        basic.prepare(
            case.sample_rate,
            case.target_frequency,
            case.block_size as u32,
        );
        let block = basic.process_block(&samples);
        assert_relative_eq!(
            block.magnitude,
            case.magnitude,
            max_relative = 1e-5,
            epsilon = 1e-7
        );
        assert!((block.phase - case.phase).abs() < 1e-4);

        let mut basic_stream = Goertzel::new();
        basic_stream.prepare(
            case.sample_rate,
            case.target_frequency,
            case.block_size as u32,
        );
        let mut last = None;
        for &sample in samples.iter() {
            last = basic_stream.process_sample(&sample);
        }
        let stream = last.unwrap();
        assert_eq!(stream.magnitude, block.magnitude);
        assert_eq!(stream.phase, block.phase);

        let mut optimized = OptimizedGoertzel::new();
        optimized.prepare(
            case.sample_rate,
            case.target_frequency,
            case.block_size as u32,
        );
        let block = optimized.process_block(&samples);
        assert_relative_eq!(
            block,
            case.optimized_magnitude,
            max_relative = 1e-5,
            epsilon = 1e-7
        );

        let mut optimized_stream = OptimizedGoertzel::new();
        optimized_stream.prepare(
            case.sample_rate,
            case.target_frequency,
            case.block_size as u32,
        );
        let mut last = None;
        for &sample in samples.iter() {
            last = optimized_stream.process_sample(&sample);
        }
        assert_eq!(last.unwrap(), block);
    }
}
