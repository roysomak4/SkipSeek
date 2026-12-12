# SkipSeek

A bioinformatics tool to identify exon-skipping events — MET exon 14 skipping, EGFRvIII, CTNNB1 exon 3 skipping (AR exon skipping to come) — from targeted hybrid-capture cancer RNA-seq data.

For each biomarker, SkipSeek scans an indexed BAM for reads carrying the exon-skip junction, using two complementary detection methods:

- **CIGAR N-gap** (primary) — a single spliced (`N`) CIGAR operation that starts at the last retained base before the skipped exon(s) and ends at the first retained base after them. Both ends must land on the junction: reads that merely span the region (through normal splicing, or through a spurious long intron) don't count.
- **Soft-clip + `SA`-tag split-read reconstruction** (fallback) — for junctions the aligner soft-clipped instead of splicing: one aligned segment (the primary or an `SA` entry, same chromosome and strand) must end at the junction's donor and another must start at its acceptor.

A junction can be a single canonical junction (matched within `-junction-tolerance` bp) or, for events whose breakpoints vary from case to case such as CTNNB1 exon 3 deletions, a range of donor and acceptor positions (see [BED format](#bed-format)).

Reads are deduplicated using the standard `0x400` BAM FLAG (set upstream by `sambamba markdup`, Picard `MarkDuplicates` or `samtools markdup`) rather than any custom dedup logic; SkipSeek warns if the BAM header shows no duplicate-marking step. Output is a TSV and a JSON report, one row/entry per biomarker, with a `Y`/`N` detected call based on a configurable minimum dedup read-support threshold.

## Requirements

- [Go 1.26+](https://go.dev/dl/) to build from source.
- Input BAM must be:
  - Aligned (e.g. via STAR), **sorted by coordinate, and indexed** (`.bai` alongside the `.bam`).
  - Duplicate-**marked**, not duplicate-removed (SAM FLAG `0x400`, e.g. via `sambamba markdup` or Picard `MarkDuplicates`). Without marking, `dedup_reads` equals `non_dedup_reads`.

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

By default this uses the app's built-in **GRCh38** baseline regions (MET, EGFR, CTNNB1) and writes `sample_report.tsv`, `sample_report.junctions.tsv` and `sample_report.json`. Supply your own BED to override the baseline entirely, or target GRCh37 (requires `-bed`, since no GRCh37 baseline is built in yet):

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
| `-bed` | *(built-in baseline, if one exists for `-genome-build`)* | Path to a BED file of exon-skip junctions. See [BED format](#bed-format) below. |
| `-out` | `skipseek` | Output path prefix; writes `<prefix>.tsv`, `<prefix>.junctions.tsv` and `<prefix>.json`. |
| `-genome-build` | `38` | Reference genome build the BAM is aligned to: `37`/`GRCh37`/`hg19` or `38`/`GRCh38`/`hg38`. |
| `-ignore-genome-build-mismatch` | `false` | Downgrade a detected genome build mismatch from a fatal error to a warning. |
| `-mapq` | `1` | Minimum MAPQ to keep a read. |
| `-threshold` | `5` | Default minimum dedup read support to call a region detected; overridden per-region by the BED's `call_read_threshold` column when present. |
| `-padding` | `150` | bp to widen the indexed BAM query window beyond each junction, to catch soft-clipped/split reads whose primary alignment lies just outside it. |
| `-junction-tolerance` | `5` | bp an observed junction's donor or acceptor may differ from a BED row's canonical junction and still count (both detection methods). Not applied to rows with explicit donor/acceptor windows. |
| `-threads` / `-j` | number of CPUs | Number of BED regions to scan concurrently. |

Run `skipseek -h` for the live list.

Set `NO_COLOR=1` to disable colored console output (auto-disabled already when output isn't a terminal, e.g. when redirected to a file).

### BED format

Tab-separated, one row per exon-skip junction:

```
chrom  start  end  name  gene  [call_read_threshold  [donor_window  acceptor_window]]
```

- `start`/`end` — the **skipped intron** of the canonical skip junction, 0-based half-open (standard BED). `start` equals the 1-based position of the last retained base before the skip (the donor); `end` + 1 is the 1-based first retained base after it (the acceptor).
- `name` — biomarker label, used as the output row/key.
- `gene` — gene symbol, optionally `GENE;TRANSCRIPT`.
- `call_read_threshold` — optional per-region override of `-threshold`. Use `.` to leave it unset while still giving windows.
- `donor_window` / `acceptor_window` — optional, given together, each a 1-based inclusive `lo-hi` range (like a samtools region). When present, any junction whose donor falls in `donor_window` and acceptor in `acceptor_window` counts, instead of only the canonical junction ± `-junction-tolerance`. The canonical junction must lie inside both windows.

The built-in GRCh38 baseline:

```
chr3	41224081	41224953	CTNNB1_ex3_skip	CTNNB1	5	41224021-41224525	41224754-41225572
chr7	55019365	55155829	EGFRvIII	EGFR	5
chr7	116771654	116774880	MET_ex14	MET	5
```

- **CTNNB1 exon 3** — canonical exon 2 → exon 4 junction. The windows also accept larger deletions that join exon 2 (or intron 2) to anywhere from intron 3 through the end of exon 5; every such junction removes all of exon 3, while normal splicing (exon 2 → 3, exon 3 → 4) never falls inside both windows.
- **EGFRvIII** — exon 1 → exon 8.
- **MET exon 14** — exon 13 → exon 15.

Chromosome names match with or without a `chr` prefix, so the baseline works with both UCSC- and Ensembl-named BAMs.

Multiple rows may share the same `name` — their read counts are summed into a single output row.

### Output

**TSV** (`<prefix>.tsv`), one row per biomarker:

```
#genome_build: GRCh38
biomarker        gene    non_dedup_reads  dedup_reads  detected
MET_ex14         MET     42               38           Y
EGFRvIII         EGFR    3                2            N
CTNNB1_ex3_skip  CTNNB1  0                0            N
```

**Junction TSV** (`<prefix>.junctions.tsv`), one row per exact junction observed, strongest first within each biomarker. `donor`/`acceptor` are 1-based: the last retained base before the skipped sequence and the first retained base after it. `canonical` is `Y` for the BED row's canonical junction and `N` for a variant accepted by `-junction-tolerance` or by donor/acceptor windows. Each biomarker's rows sum to its totals in the main TSV; biomarkers without supporting reads have no rows.

```
#genome_build: GRCh38
biomarker        gene    chrom  donor      acceptor   canonical  non_dedup_reads  dedup_reads
MET_ex14         MET     chr7   116771654  116774881  Y          40               36
MET_ex14         MET     chr7   116771651  116774878  N          2                2
EGFRvIII         EGFR    chr7   55019365   55155830   Y          3                2
```

This shows which form of an event a sample carries — for CTNNB1, the classic exon 3 skip versus a larger deletion — and helps spot alignment artefacts.

**JSON** (`<prefix>.json`), an object keyed by biomarker name, with the same junction breakdown:

```json
{
  "genome_build": "GRCh38",
  "biomarkers": {
    "MET_ex14": {
      "gene": "MET",
      "non_dedup_reads": 42,
      "dedup_reads": 38,
      "detected": true,
      "junctions": [
        {"chrom": "chr7", "donor": 116771654, "acceptor": 116774881, "canonical": true, "non_dedup_reads": 40, "dedup_reads": 36},
        {"chrom": "chr7", "donor": 116771651, "acceptor": 116774878, "canonical": false, "non_dedup_reads": 2, "dedup_reads": 2}
      ]
    }
  }
}
```

A read is attributed to one junction (the first its alignment records matched), so junction counts never double-count a fragment.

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
