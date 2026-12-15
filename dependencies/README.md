# Dependency management

Dependency versions are pinned in `versions.env`. Platform-specific binaries
are installed below `.deps/install` and are not committed.

Use the matching entry point:

```bash
./scripts/bootstrap_macos_deps.sh  # macOS, creates x86_64 libraries
./scripts/bootstrap_linux_deps.sh  # Linux x86_64
```

Both call the shared `scripts/bootstrap_dependencies.sh` implementation. It
clones pinned sources into `.deps/sources`, builds below
`.deps/build/<platform>`, installs OpenSSL, zlib, Intel HEXL, and Microsoft SEAL into
`core`, and installs emp-tool and emp-ot into `emp`.

The HEXL portability patch also makes its `cpu_features` dependency select
sources for the x86_64 target on Apple Silicon instead of the ARM64 host.

The small patches in `patches/` remove host-specific `-march=native` output and
make EMP use `std::random_device` by default, so a bundle is not tied to the CPU
that compiled it. AES, PCLMUL, SSSE3, and SSE4.2 are still required by EMP.

WASP-G proof transport uses zlib independently of SEAL serialization compression.
Existing bundles can use a system zlib development installation; new bootstraps
install the pinned zlib version into `core`.
