# SkipSeek

A bioinformatics tool to identify exon-skipping events — MET exon 14 skipping, EGFRvIII, CTNNB1 exon 3 skipping (AR exon skipping to come) — from targeted hybrid-capture cancer RNA-seq data.

For each candidate biomarker region, SkipSeek scans an indexed BAM for reads that span the skip junction, using two complementary detection methods:

- **CIGAR N-gap** (primary) — a single alignment record whose spliced (`N`) CIGAR operation jumps directly from the left breakpoint to the right breakpoint.
- **Soft-clip + `SA`-tag split-read reconstruction** (fallback) — for junctions the aligner didn't call as a clean spliced read, using the chimeric alignment's `SA` optional tag.

Reads are deduplicated using the standard `0x400` BAM FLAG (set upstream by Picard/samtools `MarkDuplicates`) rather than any custom dedup logic. Output is a TSV and a JSON report, one row/entry per biomarker, with a `Y`/`N` detected call based on a configurable minimum dedup read-support threshold.

## Requirements

- [Go 1.26+](https://go.dev/dl/) to build from source.
- Input BAM must be:
  - Aligned (e.g. via STAR), **sorted by coordinate, and indexed** (`.bai` alongside the `.bam`).
  - Duplicate-**marked**, not duplicate-removed (SAM FLAG `0x400`, e.g. via Picard/samtools `MarkDuplicates`).

## Install

Clone and build:

```sh
git clone https://github.com/roysomak4/SkipSeek.git
cd SkipSeek
go build -o skipseek ./cmd/skipseek
```

This produces a single `skipseek` binary with no other runtime dependencies. Move it onto your `$PATH` if you'd like:

```sh
mv skipseek /usr/local/bin/
```

Alternatively, install directly from source with `go install` (requires Go and a configured `$GOBIN`/`$GOPATH/bin` on your `$PATH`):

```sh
go install github.com/roysomak4/SkipSeek/cmd/skipseek@latest
```

### Cross-platform release builds

`make dist` cross-compiles static, stripped release binaries for macOS, Linux, and Windows, on both amd64 and arm64, into `./dist/`:

```sh
make dist        # all 6 platform/arch binaries: dist/skipseek-<os>-<arch>[.exe]
make checksums   # also write dist/SHA256SUMS
make release     # test + vet, then dist + checksums
```

Or build a single platform, e.g. `make build-linux-arm64`. Run `make help` for the full target list. No cross-compilers or Docker needed — Go's toolchain cross-compiles natively, and this module has no cgo dependencies.

## Usage

```sh
skipseek -bam sample.bam -out sample_report
```

By default this uses the app's built-in **GRCh38** baseline regions (MET, EGFR, CTNNB1) and writes `sample_report.tsv` + `sample_report.json`. Supply your own BED to override the baseline entirely, or target GRCh37 (requires `-bed`, since no GRCh37 baseline is built in yet):

```sh
# Custom regions
skipseek -bam sample.bam -bed my_regions.bed -out sample_report

# GRCh37 BAM, with your own GRCh37 regions
skipseek -bam sample.bam -bed my_regions_grch37.bed -genome-build 37 -out sample_report
```

SkipSeek checks the BAM header's chromosome lengths against the selected `-genome-build` and **hard-stops** if they don't match a known GRCh37/GRCh38 assembly — aligning against the wrong build silently shifts every coordinate and can cause false positive/negative calls. If you're confident a mismatch is a false positive (e.g. a custom/patched reference), pass `-ignore-genome-build-mismatch` to downgrade it to a warning and continue.

### Flags

| Flag | Default | Description |
|---|---|---|
| `-bam` | *(required)* | Path to the sorted + indexed input BAM. |
| `-bed` | *(built-in baseline, if one exists for `-genome-build`)* | Path to a BED file of candidate breakpoint regions. See [BED format](#bed-format) below. |
| `-out` | `skipseek` | Output path prefix; writes `<prefix>.tsv` and `<prefix>.json`. |
| `-genome-build` | `38` | Reference genome build the BAM is aligned to: `37`/`GRCh37`/`hg19` or `38`/`GRCh38`/`hg38`. |
| `-ignore-genome-build-mismatch` | `false` | Downgrade a detected genome build mismatch from a fatal error to a warning. |
| `-mapq` | `0` | Minimum MAPQ to keep a read. |
| `-threshold` | `5` | Default minimum dedup read support to call a region detected; overridden per-region by the BED's `call_read_threshold` column when present. |
| `-padding` | `150` | bp to widen the indexed BAM query window beyond each region's breakpoints, to catch soft-clipped/split reads whose primary alignment starts outside the region. |
| `-min-ngap-fraction` | `0.9` | Minimum fraction of a region's span a single CIGAR `N` op must cover to count as a junction-spanning read; `0` disables the check. |
| `-split-read-tolerance` | `5` | bp tolerance for the SA-tag split-read fallback method's breakpoint boundary matching. |
| `-threads` / `-j` | number of CPUs | Number of BED regions to scan concurrently. |

Run `skipseek -h` for the live list.

Set `NO_COLOR=1` to disable colored console output (auto-disabled already when output isn't a terminal, e.g. when redirected to a file).

### BED format

Tab-separated, one row per candidate breakpoint region:

```
chrom  start  end  name  gene  call_read_threshold
```

- `start`/`end` — 0-based, half-open, the exact flanking breakpoints of the skip junction (not a broad search window).
- `name` — biomarker label, used as the output row/key.
- `gene` — gene symbol, optionally `GENE;TRANSCRIPT`.
- `call_read_threshold` — optional per-region override of `-threshold`.

Example (the built-in GRCh38 baseline):

```
chr3	41224021	41240445	CTNNB1_ex3_skip	CTNNB1	5
chr7	55019017	55155946	EGFRvIII	EGFR	5
chr7	116771498	116798337	MET_ex14	MET	5
```

Multiple rows may share the same `name` (e.g. several candidate CTNNB1 breakpoint pairs) — their read counts are summed into a single output row.

### Output

**TSV** (`<prefix>.tsv`):

```
#genome_build: GRCh38
biomarker        gene    non_dedup_reads  dedup_reads  detected
MET_ex14         MET     42               38           Y
EGFRvIII         EGFR    3                2            N
CTNNB1_ex3_skip  CTNNB1  0                0            N
```

**JSON** (`<prefix>.json`), an object keyed by biomarker name:

```json
{
  "genome_build": "GRCh38",
  "biomarkers": {
    "MET_ex14": {
      "gene": "MET",
      "non_dedup_reads": 42,
      "dedup_reads": 38,
      "detected": true
    }
  }
}
```

## Development

```sh
make build       # or: go build ./...
make test         # or: go test ./...
make vet          # or: go vet ./...
make fmt-check    # or: gofmt -l .
make fmt          # apply gofmt -w .
make clean        # remove build/dist artifacts
```

## License

MIT — see [LICENSE](LICENSE).
