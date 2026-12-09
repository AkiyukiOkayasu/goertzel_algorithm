//! Benchmark for the Goertzel algorithm.
//!
//! # Usage
//!
//! ```sh
//! cargo bench
//! ```
//!

#![allow(clippy::incompatible_msrv)]

use criterion::{criterion_group, criterion_main, Criterion, Throughput};
use goertzel_algorithm::{Goertzel, OptimizedGoertzel};
use std::hint::black_box;

const SAMPLE_RATE: u32 = 48_000;
const TARGET_FREQUENCY: f32 = 750.0;
const BLOCK_SIZE: usize = 128;

/// Generates a sine wave at the target frequency.
///
/// A zero input takes the fast paths in the software floating-point routines on FPU-less targets and underestimates the real cost.
fn test_signal() -> [f32; BLOCK_SIZE] {
    let phase_increment = TARGET_FREQUENCY * std::f32::consts::TAU / SAMPLE_RATE as f32;
    let mut phase = 0.0f32;
    let mut samples = [0.0f32; BLOCK_SIZE];
    for sample in samples.iter_mut() {
        *sample = phase.sin();
        phase += phase_increment;
        if phase >= std::f32::consts::TAU {
            phase -= std::f32::consts::TAU;
        }
    }
    samples
}

fn basic_goertzel_benchmark(c: &mut Criterion) {
    let samples = test_signal();
    let mut goertzel = Goertzel::new();
    goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE as u32);

    let mut group = c.benchmark_group("basic_goertzel");
    group.throughput(Throughput::Elements(BLOCK_SIZE as u64));
    group.bench_function("streaming", |b| {
        b.iter(|| {
            let mut last = None;
            for sample in samples.iter() {
                last = goertzel.process_sample(black_box(sample));
            }
            black_box(last)
        })
    });
    group.bench_function("process_block", |b| {
        b.iter(|| black_box(goertzel.process_block(black_box(samples.as_slice()))))
    });
    group.finish();
}

fn optimized_goertzel_benchmark(c: &mut Criterion) {
    let samples = test_signal();
    let mut goertzel = OptimizedGoertzel::new();
    goertzel.prepare(SAMPLE_RATE, TARGET_FREQUENCY, BLOCK_SIZE as u32);

    let mut group = c.benchmark_group("optimized_goertzel");
    group.throughput(Throughput::Elements(BLOCK_SIZE as u64));
    group.bench_function("streaming", |b| {
        b.iter(|| {
            let mut last = None;
            for sample in samples.iter() {
                last = goertzel.process_sample(black_box(sample));
            }
            black_box(last)
        })
    });
    group.bench_function("process_block", |b| {
        b.iter(|| black_box(goertzel.process_block(black_box(samples.as_slice()))))
    });
    group.finish();
}

criterion_group!(
    benches,
    basic_goertzel_benchmark,
    optimized_goertzel_benchmark
);
criterion_main!(benches);
