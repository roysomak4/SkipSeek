# Contributing

Thanks for helping to improve SkipSeek.

- **Open pull requests against the `test` branch, not `main`.** `main` only moves when a release is made.
- Run `make check` first; it runs the same linting, tests and vulnerability scan as CI. It needs [golangci-lint](https://golangci-lint.run) 2.14.
- Add a test for each behavior you change. Tests build small synthetic BAMs in code.
- **Never include patient data**: no real BAMs, read names, sample names or results from real samples in code, tests, issues or pull requests.
- Start commit subjects with `feat:`, `fix:` or `perf:` where one fits; the release notes are grouped by these.
- Leave `internal/version/VERSION` alone. The maintainer sets the version at release.

How the checks, versions and releases work is described in [DEVELOPER.md](DEVELOPER.md).
