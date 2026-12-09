# Changelog

All notable changes to this project will be documented in this file.

## [0.2.0] - 2026-12-09

### Added

- `Goertzel::process_block` and `OptimizedGoertzel::process_block` for processing a complete block without per-sample state management.
- `FixedGoertzel` for `i16` samples with Q15 coefficients and integer state.
  - `process_block` returns a Q15-scaled magnitude.
  - `process_block_power` returns unnormalized power for threshold detection without a square root.
- Tests and documentation for non-power-of-two block sizes.

### Changed

- `Goertzel::prepare` and `OptimizedGoertzel::prepare` now panic if `sample_rate` or `block_size` is zero.
- `Default` for `Goertzel` and `OptimizedGoertzel` now matches `new()`.
- `MagnitudePhase` derives `Clone`, `Copy`, and `Debug`.
- MSRV is now 1.63 because `libm` 0.2.16 requires it.
- Dependencies updated: `libm` 0.2.16, `approx` 0.7.0, and `criterion` 0.8.2 (dev).
- Benchmarks use a non-zero sine input and report throughput.

### Fixed

- Benchmark names are distinct, and the basic/optimized benchmarks no longer share a name.
- Block API documentation no longer places the streaming-state note under `# Panics`.

### Migration

- `prepare(0, ...)` or `prepare(..., 0)` now panics instead of producing invalid values.
- If you relied on `Default` producing a zero block size, call `new()` or `prepare` explicitly.
- `FixedGoertzel` uses `i32` state. See the type documentation for the state range at low frequencies or with long blocks.

### Known limitations

- The fixed-point Q15 coefficient can shift the center frequency for very small `target_frequency / sample_rate` ratios.
- `FixedGoertzel::process_sample` is slower than `process_block`; prefer block processing where possible.
