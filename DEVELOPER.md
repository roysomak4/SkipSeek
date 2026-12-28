# Developer and maintainer guide

How changes to SkipSeek are checked, versioned and released. If you only want to contribute a change, [CONTRIBUTING.md](CONTRIBUTING.md) is enough.

## Overview

```
feature branch ──PR──▶ test ──make promote──▶ main ──automatic──▶ draft release ──publish──▶ tag vX.Y.Z
                 │                   │
            CI must pass     CI + Release ready must
                             be green on that commit
```

- `test` is where all work is merged. Pull requests go here.
- `main` always holds the code of the latest release, or of the release being drafted. It takes no pull requests: it is moved to a commit that already passed on `test`, so what is released is exactly what was tested.
- Nothing is public as a release until a person publishes the draft.

## Local setup

- Go 1.26 or later. `go.mod` also names the exact toolchain used by CI and releases; Go downloads it when needed.
- [golangci-lint](https://golangci-lint.run) 2.14, the version CI uses.
- `make help` lists every target. The main ones:

| Command | What it does |
|---|---|
| `make build` | Build `./skipseek` for this machine |
| `make test` | Run the tests |
| `make fmt` | Format the code |
| `make check` | Lint, vulnerability scan, `go.mod` check and tests with the race detector. Run before opening a pull request |
| `make dist` | Build all six release platforms into `dist/` |
| `make bump-patch`, `bump-minor`, `bump-major` | Set the next version |
| `make promote` | Release what is on `test` |

## Making a change

1. Branch from `test`.
2. Make the change with a test for it, and run `make check`.
3. Start the commit subject with `feat:`, `fix:` or `perf:` where one fits. The release notes are grouped by these.
4. Open a pull request against `test` and merge it when the checks are green.

**No patient data, ever:** no real BAMs, read names, sample names or results from real samples in code, tests, issues, pull requests or release notes. Tests build small synthetic BAMs in code. If you have real samples to validate against, compare the old and new results on your own machine before releasing.

## Checks

### CI (`.github/workflows/ci.yml`)

Runs on every pull request into `test` and every push to `test`.

| Job | What must hold | If it fails |
|---|---|---|
| `lint` | golangci-lint is clean (settings in `.golangci.yml`), code is formatted, `go.mod` is tidy, workflow files are valid | `make fmt`, `make tidy`, `make lint` |
| `test` | All tests pass on Linux (with the race detector), macOS and Windows | `make test`; for one system only, look for path or line-ending assumptions |
| `vulnerabilities` | No known vulnerability in the code, its dependencies or Go itself | Update the dependency, or the `toolchain` line in `go.mod`. This can start failing without a code change, when a new vulnerability is published |
| `build` | All six binaries build, and the binary reports the number in `VERSION` | `make dist` |
| `ci-ok` | All of the above passed. This is the check the branch rules require | Fix the job that failed |

### Release ready (`.github/workflows/release-ready.yml`)

Runs only on pushes to `test`, and is required for `main`. It fails when the app changed since the last release but the version did not go up. **Red here does not mean `test` is broken**; it means a version bump is needed before the next release. To see the reason locally, run `scripts/check_release_ready.sh`.

## Versions

The version is one line in `internal/version/VERSION`. It is compiled into every build, so the number in the binary, the reports and the release tag all come from that file.

| Command | Use for | Example |
|---|---|---|
| `make bump-patch` | Bug fixes | 1.2.3 → 1.2.4 |
| `make bump-minor` | New features, such as a new biomarker | 1.2.3 → 1.3.0 |
| `make bump-major` | Changes that break existing use, such as renamed flags or report columns | 1.2.3 → 2.0.0 |

The next number is counted from the last release tag, not from the file, so bumping twice before a release does not skip a number, and a smaller bump never replaces a larger one that is waiting. For any other number, run `scripts/bump_version.sh X.Y.Z`.

`skipseek --version` and the reports show how a binary was built:

| Shown | Meaning |
|---|---|
| `1.2.3` | A released build (`--version` adds the commit) |
| `1.2.3-dev+abc1234` | Any other build, from commit `abc1234` |
| `1.2.3-dev+abc1234.modified` | The same, with uncommitted changes |

## Making a release

1. **Bump the version** on a branch, commit it, and merge it into `test`. This can be part of the last change, or a pull request of its own.
2. **Optionally, write an introduction** in `.github/release-notes/vX.Y.Z.md`, merged the same way. It goes at the top of the notes.
3. **Wait for `ci-ok` and `release-ready`** to be green on `test`.
4. **Run `make promote`.** It lists the commits to be released, asks for confirmation, and moves `main` to the commit on `test`. GitHub refuses the push if the checks have not passed.
5. **Wait for the Release workflow** (`.github/workflows/release.yml`). It tests and builds that commit, checks the version the binary reports, and drafts the release with the six binaries, `SHA256SUMS` and the notes.
6. **Review and publish** on the repository's Releases page. Edit the notes, check the version and files, then click **Publish release**. Publishing creates the `vX.Y.Z` tag.

If only documentation, tests or workflows changed, no bump is needed: `make promote` updates `main` and no release is drafted.

### When something goes wrong

| Situation | What to do |
|---|---|
| `make promote` is rejected by GitHub | Check that `ci-ok` and `release-ready` are green on the latest commit of `test`, and that you may update `main` |
| `make promote` says `main` has commits that `test` lacks | Something was pushed to `main` directly. Merge `main` into `test` through a pull request, then promote again |
| A problem is found while the release is still a draft | Fix it through `test` and promote again, with the same version. The draft gets the new binaries and commit; its notes are kept, so add the fix to them by hand |
| The Release workflow failed partway | Re-run it from the Actions tab. It picks up an existing draft |
| A problem is found after publishing | Do not replace the files or move the tag. Fix it, run `make bump-patch` and release the new version. Add a warning to the notes of the faulty release |

## Branch rules

These are GitHub settings (Settings → Rules → Rulesets), not files in this repository. GitHub enforces them on public repositories, or on private ones with a paid plan.

| Rule | Applies to | Exceptions |
|---|---|---|
| `ci-ok` must pass; no force-push or deletion | `test` | None |
| Pull request with one approval | `test` | The owner can merge without approval, using GitHub's "bypass rules" option |
| `ci-ok` and `release-ready` must pass; no force-push or deletion | `main` | None |
| Only the owner can update the branch | `main` | None |
| Tags `v*` cannot be moved or deleted | release tags | None |

The rules refer to the checks by name. If you rename the `ci-ok` or `release-ready` job, change the rules too, or merging will wait forever for a check that no longer exists.

## Handing over maintenance

- **To review and merge changes:** add the person as a collaborator (Settings → Collaborators). They can approve and merge pull requests into `test`; their own pull requests need someone else's approval.
- **To make releases as well:** they also need to be allowed past the "only the owner can update" rule on `main`. Add them, or their role, to that rule's bypass list. Leave the rule requiring the checks without exceptions.
- There are no secrets or signing keys to pass on. The workflows use the token GitHub gives each run.

## Upkeep

- **Go version:** change the `toolchain` line with `go mod edit -toolchain=goX.Y.Z`. CI and releases follow it.
- **Dependencies:** `go get -u ./... && make tidy && make check`. Read the changes in `github.com/biogo/hts` with care, since it reads the BAMs.
- **golangci-lint:** the version is in `ci.yml` and mentioned here, in `Makefile` and in `CONTRIBUTING.md`. **govulncheck:** `ci.yml` and `Makefile`.
- **GitHub Actions** are pinned to exact commits, with the version in a comment, so that a changed tag cannot alter the build. To update one, replace both the commit and the comment.
