# WASP ZK

C++ implementations of the $Wasp$ polynomial commitment scheme and three zero-knowledge protocols $Wasp^S$, $Wasp^G$, $Wasp^C$.


## Dependencies and compilation

- Use Clang with C++17 support, CMake 3.21 or later, Git, Make, and Perl.
- Run the bootstrap script once from the repository root.
  - Linux x86_64 — `./scripts/bootstrap_linux_deps.sh`
  - Apple Silicon macOS — `./scripts/bootstrap_macos_deps.sh` (requires Rosetta 2)
- The script installs the following dependencies locally.
  - [Intel HEXL](https://github.com/intel/hexl) 1.2.3
  - [Microsoft SEAL](https://github.com/microsoft/SEAL) 4.0.0, built with `-DSEAL_USE_INTEL_HEXL=ON`
  - [emp-tool](https://github.com/emp-toolkit/emp-tool) and [emp-ot](https://github.com/emp-toolkit/emp-ot) 0.3.0
  - [OpenSSL](https://github.com/openssl/openssl) 1.1.1w and [zlib](https://github.com/madler/zlib) 1.3.1
- Run `./scripts/build.sh` to compile the project and run the smoke tests.

## Test

Run these commands from `build/linux-x86_64` or `build/macos-rosetta`.

All sizes are base-2 logarithms. Omit arguments to print usage.

- `bin/test_wasp_pcs <log_size>` — $Wasp$ (Polynomial Commitment Scheme)
- `bin/test_wasp_s <log_batch_size> <log_circuit_size>` — $Wasp^S$ (SIMD ZK)
- `bin/test_wasp_g <log_size>` — $Wasp^G$ (General ZK with PLONK)
- `bin/test_wasp_c <log_size>` — $Wasp^C$ (SIMD-to-General ZK Compiler)
