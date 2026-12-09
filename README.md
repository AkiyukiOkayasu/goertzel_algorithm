# Goertzel algorithm  

[![Cargo](https://img.shields.io/crates/v/goertzel_algorithm.svg)](https://crates.io/crates/goertzel_algorithm)
[![Documentation](https://docs.rs/goertzel_algorithm/badge.svg)](https://docs.rs/goertzel_algorithm)

Useful when analyzing the amplitude or phase of a specific frequency.  

## Difference from FFT

When analyzing only a few specific frequencies, it may be more efficient than an FFT.  
Different from the FFT, the computational cost remains the same even when the block size is not a power of 2.  
For example, a 100-sample block at 48 kHz has a 480 Hz bin width and can detect 960 Hz without zero-padding.  

## no_std

Works with no_std by default.

## Fixed-point

Enable the `fixed-point` feature to process `i16` samples with integer arithmetic.
This avoids the software floating-point cost on FPU-less MCUs such as the RP2040.

```toml
[dependencies]
goertzel_algorithm = { version = "0.1", features = ["fixed-point"] }
```
