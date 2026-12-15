# Local dependency bundles

This directory contains platform-specific, machine-local dependency installs.
Compiled libraries are ignored by Git and must not be copied between operating
systems.

Expected layout:

```text
macos-x86_64/{core,emp}
linux-x86_64/{core,emp}
```

`core` contains OpenSSL, Intel HEXL, and Microsoft SEAL. `emp` contains
emp-tool and emp-ot.
