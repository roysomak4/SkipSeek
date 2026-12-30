# SkipSeek

[![CI](https://github.com/roysomak4/SkipSeek/actions/workflows/ci.yml/badge.svg?branch=test)](https://github.com/roysomak4/SkipSeek/actions/workflows/ci.yml?query=branch%3Atest)
[![Coverage](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Froysomak4%2FSkipSeek%2Fbadges%2Fcoverage.json)](https://github.com/roysomak4/SkipSeek/actions/workflows/release.yml)
[![Latest release](https://img.shields.io/github/v/release/roysomak4/SkipSeek)](https://github.com/roysomak4/SkipSeek/releases/latest)
[![Go version](https://img.shields.io/github/go-mod/go-version/roysomak4/SkipSeek)](go.mod)
![Platforms: Linux and macOS](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-blue)
[![License: MIT](https://img.shields.io/github/license/roysomak4/SkipSeek)](LICENSE)

SkipSeek finds exon-skipping events in targeted hybrid-capture cancer RNA-seq data from formalin fixed paraffin embedded (FFPE) and fresh/frozen tissue. It is primarily designed to identify ***CTNNB1* exon 3 skipping** due to complex large deletion or splicing events in *CTNNB1* gene but can also identify ***MET* exon 14 skipping**, and **EGFRvIII** alteration. Give it a sorted and, preferably deduplicated, BAM file and it reports, for each biomarker, a yes/no call and the supporting reads.

> This tool is for **Research use only.** For clinical use, the laboratory has to validate the use of this bioinformatics tool following laboratory-developed test (LDT) protocol in the context of applicable regulatory framework (federal/state/local).

**Contents:** [Quick start](#quick-start) · [Example pipeline](#example-pipeline-from-fastq-to-result) · [Known limitations](#known-limitations) · [Input requirements](#input-requirements) · [Other ways to install](#other-ways-to-install) · [Command-line reference](#command-line-reference) · [How it works](#how-it-works) · [BED format](#bed-format) · [Output files](#output-files) · [Development](#development)

## Quick start

You need a Linux or macOS computer and an RNA-seq BAM file aligned to GRCh38/hg38 that is **sorted, duplicate-marked and indexed**. Starting from FASTQ files? See the [example pipeline](#example-pipeline-from-fastq-to-result).

**1. Download.** Paste this into a terminal. It picks the right file for your computer:

```sh
os=$(uname -s | tr 'A-Z' 'a-z')
arch=$(uname -m | sed 's/x86_64/amd64/; s/aarch64/arm64/')
curl -fL -o skipseek "https://github.com/roysomak4/SkipSeek/releases/latest/download/skipseek-$os-$arch"
chmod +x skipseek
```

**2. Run.**

```sh
./skipseek --bam sample.dedup.bam --out sample
```

If it reports that no `.bai` index was found, run `samtools index sample.dedup.bam` first.

**3. Read the result** in `sample.tsv`. These are the main columns:

| biomarker | detected | call_reads | threshold | review |
|---|---|---|---|---|
| MET_ex14 | **Y** | 34 | 5 | N |
| EGFRvIII | N | 2 | 5 | **Y** |
| CTNNB1_ex3_skip | N | 0 | 5 | N |

- `detected` is `Y` when at least `threshold` reads support the event.
- `review` is `Y` when there is some support, but too little to call. Look at those reads yourself in a viewer such as IGV: they are listed in `sample.reads.tsv`.

[Output files](#output-files) explains every column and the other files.

To run `skipseek` from any folder, move it onto your `PATH`: `sudo mv skipseek /usr/local/bin/`.

## Example pipeline: from FASTQ to result

```
FASTQ ──fastp──▶ trimmed FASTQ ──STAR──▶ BAM ──samtools sort──▶ sorted BAM ──sambamba markdup──▶ duplicate-marked BAM ──▶ SkipSeek
```

You need [fastp](https://github.com/OpenGene/fastp), [STAR](https://github.com/alexdobin/STAR) (2.7.10a or later), [samtools](https://www.htslib.org), [sambamba](https://github.com/biod/sambamba) and `skipseek` on your `PATH`, a STAR index of GRCh38, and about 45 GB of memory for STAR. To build an index, see [Arriba's quickstart](https://github.com/suhrig/arriba/wiki/02-Quickstart): its `download_references.sh hg38+GENCODE38` downloads the genome and annotation and builds it.

Set the first three lines, then run the rest:

```sh
sample=my_sample
threads=8
star_index=/path/to/STAR_index_hg38_GENCODE38

# 1. Trim adapters and remove low-quality reads
fastp --thread "$threads" --detect_adapter_for_pe \
  --in1 "${sample}_R1.fastq.gz" --in2 "${sample}_R2.fastq.gz" \
  --out1 "$sample.trimmed_R1.fastq.gz" --out2 "$sample.trimmed_R2.fastq.gz" \
  --json "$sample.fastp.json" --html "$sample.fastp.html"

# 2. Align with STAR, using the options Arriba recommends
STAR --runThreadN "$threads" \
  --genomeDir "$star_index" --genomeLoad NoSharedMemory \
  --readFilesIn "$sample.trimmed_R1.fastq.gz" "$sample.trimmed_R2.fastq.gz" \
  --readFilesCommand gunzip -c \
  --outFileNamePrefix "$sample." \
  --outSAMtype BAM Unsorted --outSAMunmapped Within \
  --outFilterMultimapNmax 50 --peOverlapNbasesMin 10 \
  --alignSplicedMateMapLminOverLmate 0.5 --alignSJstitchMismatchNmax 5 -1 5 5 \
  --chimSegmentMin 10 --chimOutType WithinBAM HardClip \
  --chimJunctionOverhangMin 10 --chimScoreDropMax 30 \
  --chimScoreJunctionNonGTAG 0 --chimScoreSeparation 1 \
  --chimSegmentReadGapMax 3 --chimMultimapNmax 50

# 3. Sort by coordinate
samtools sort -@ "$threads" -o "$sample.sorted.bam" "$sample.Aligned.out.bam"

# 4. Mark duplicates (do not remove them), then index
sambamba markdup -t "$threads" "$sample.sorted.bam" "$sample.dedup.bam"
samtools index "$sample.dedup.bam"

# 5. Detect exon skipping
skipseek --bam "$sample.dedup.bam" --out "$sample"
```

- **STAR options:** these are the ones [recommended by Arriba](https://github.com/suhrig/arriba/wiki/03-Workflow), so the same alignment can also be used to find gene fusions. The `--chim...` options, with `WithinBAM`, keep split reads in the BAM, where SkipSeek can use them.
- **Mark duplicates, don't remove them.** SkipSeek counts reads with and without duplicates, and makes its calls without them. Picard `MarkDuplicates` and `samtools markdup` work too.
- This is a starting point. Adjust the trimming to your library preparation, and check the pipeline on samples with known results.

## Known limitations

- EGFRvIII has so far been tested on a well characterized commercially available reference material only.
- The *CTNNB1* exon 1 → 4 form (loss of exons 2 and 3 together) has so far been tested on simulated NGS data only, not on a tumor sample known to carry it.
- *AR* exon skipping is not included yet.
- The built-in regions are for GRCh38 only. For GRCh37, supply your own [BED file](#bed-format).

## Input requirements

The BAM must be:

- Aligned with a splice-aware aligner (e.g. STAR), **sorted by coordinate, and indexed** (`.bai` alongside the `.bam`).
- Duplicate-**marked**, not duplicate-removed (SAM FLAG `0x400`, e.g. via `sambamba markdup` or Picard `MarkDuplicates`). Without marking, `dedup_reads` equals `non_dedup_reads`.

## Other ways to install

Binaries for macOS and Linux (amd64 and arm64), with their checksums, are on the [releases page](https://github.com/roysomak4/SkipSeek/releases). They have no other runtime dependencies. Windows is not supported.

The options below need [Go 1.26+](https://go.dev/dl/).

**With `go install`**, which puts `skipseek` in `$GOBIN` (by default `~/go/bin`):

```sh
go install github.com/roysomak4/SkipSeek/cmd/skipseek@latest
```

**From source:**

```sh
git clone https://github.com/roysomak4/SkipSeek.git
cd SkipSeek
go build -o skipseek ./cmd/skipseek
```

### Cross-platform release builds

`make dist` cross-compiles static, stripped release binaries for macOS and Linux, on both amd64 and arm64, into `./dist/`:

```sh
make dist        # all 4 platform/arch binaries: dist/skipseek-<os>-<arch>
make checksums   # also write dist/SHA256SUMS
```

Or build a single platform, e.g. `make build-linux-arm64`. Run `make help` for the full target list. No cross-compilers or Docker needed — Go's toolchain cross-compiles natively, and this module has no cgo dependencies.

## Command-line reference

By default SkipSeek uses its built-in **GRCh38** regions (MET, EGFR, CTNNB1). Supply your own BED to replace them entirely, or to use GRCh37 (which requires `--bed`, since no GRCh37 baseline is built in yet):

```sh
# Built-in GRCh38 regions
skipseek --bam sample.bam --out sample_report

# Custom regions
skipseek --bam sample.bam --bed my_regions.bed --out sample_report

# GRCh37 BAM, with your own GRCh37 regions
skipseek --bam sample.bam --bed my_regions_grch37.bed --genome-build 37 --out sample_report
```

### All flags

| Flag | Default | Description |
|---|---|---|
| `--bam` | *(required)* | Path to the sorted + indexed input BAM. |
| `--bed` | *(built-in baseline, if one exists for `--genome-build`)* | Path to a BED file of exon-skip junctions. See [BED format](#bed-format) below. |
| `--out` | `skipseek` | Output path prefix; writes `<prefix>.tsv`, `<prefix>.junctions.tsv`, `<prefix>.reads.tsv` and `<prefix>.json`. |
| `--genome-build` | `38` | Reference genome build the BAM is aligned to: `37`/`GRCh37`/`hg19` or `38`/`GRCh38`/`hg38`. |
| `--ignore-genome-build-mismatch` | `false` | Downgrade a detected genome build mismatch from a fatal error to a warning. |
| `--mapq` | `1` | Minimum MAPQ to keep a read. |
| `--threshold` | `5` | Default minimum dedup read support to call a region detected; overridden per-region by the BED's `call_read_threshold` column when present. |
| `--padding` | `150` | bp to widen the indexed BAM query window beyond each junction, to catch soft-clipped/split reads whose primary alignment lies just outside it. |
| `--junction-tolerance` | `5` | bp an observed junction's donor or acceptor may differ from a BED row's canonical junction and still count (both detection methods). Not applied to rows with explicit donor/acceptor windows. |
| `--max-review-reads` | `20` | Most reads listed per junction in `<prefix>.reads.tsv`; `0` lists all. Never affects counts or calls. |
| `--threads` / `-j` | number of CPUs | Number of BED regions to scan concurrently. |
| `--version` | | Print the version and exit. |

Run `skipseek --help` for the live list.

Set `NO_COLOR=1` to disable colored console output (auto-disabled already when output isn't a terminal, e.g. when redirected to a file).

### Genome build check

SkipSeek checks the BAM header's chromosome lengths against the selected `--genome-build` and **hard-stops** if they don't match a known GRCh37/GRCh38 assembly — aligning against the wrong build silently shifts every coordinate and can cause false positive/negative calls. If you're confident a mismatch is a false positive (e.g. a custom/patched reference), pass `--ignore-genome-build-mismatch` to downgrade it to a warning and continue.

## How it works

For each biomarker, SkipSeek scans an indexed BAM for reads carrying the exon-skip junction, using two complementary detection methods:

- **CIGAR N-gap** (primary) — a single spliced (`N`) CIGAR operation that starts at the last retained base before the skipped exon(s) and ends at the first retained base after them. Both ends must land on the junction: reads that merely span the region (through normal splicing, or through a spurious long intron) don't count.
- **Soft-clip + `SA`-tag split-read reconstruction** (fallback) — for junctions the aligner soft-clipped instead of splicing: one aligned segment (the primary or an `SA` entry, same chromosome and strand) must end at the junction's donor and another must start at its acceptor.

A junction can be a single canonical junction (matched within `--junction-tolerance` bp) or, for events whose breakpoints vary from case to case such as CTNNB1 exon 3 deletions, a range of donor and acceptor positions (see [BED format](#bed-format)).

Reads are deduplicated using the standard `0x400` BAM FLAG (set upstream by `sambamba markdup`, Picard `MarkDuplicates` or `samtools markdup`) rather than any custom dedup logic; SkipSeek warns if the BAM header shows no duplicate-marking step. Output is a TSV and a JSON report, one row/entry per biomarker, with a `Y`/`N` detected call based on a configurable minimum dedup read-support threshold.

## BED format

Tab-separated, one row per exon-skip junction:

```
chrom  start  end  name  gene  [call_read_threshold  [donor_window  acceptor_window  [must_remove  [exclude_within  [call_by  [options]]]]]]
```

- `start`/`end` — the **skipped intron** of the canonical skip junction, 0-based half-open (standard BED). `start` equals the 1-based position of the last retained base before the skip (the donor); `end` + 1 is the 1-based first retained base after it (the acceptor).
- `name` — biomarker label, used as the output row/key.
- `gene` — gene symbol, optionally `GENE;TRANSCRIPT`.
- `call_read_threshold` — optional per-region override of `--threshold`. Use `.` to leave it unset while still giving windows.
- `donor_window` / `acceptor_window` — optional, given together, each a 1-based inclusive `lo-hi` range (like a samtools region). When present, any junction whose donor falls in `donor_window` and acceptor in `acceptor_window` counts, instead of only the canonical junction ± `--junction-tolerance`. The canonical junction must lie inside both windows. The windows may overlap. Give `.` for both to leave them unset (e.g. to reach `call_by` on a row without windows).
- `must_remove` / `exclude_within` — optional, need the windows, each a 1-based inclusive `lo-hi` base range (`.` leaves one unset). A junction accepted by the windows counts only if the sequence it skips includes at least one base of `must_remove` and does not lie entirely inside `exclude_within`. The canonical junction must pass both.
- `call_by` — optional: `total` (default) calls the region when its total dedup reads reach the threshold; `junction` calls it when the single strongest junction's dedup reads do. A real deletion gives one dominant junction, while background splicing noise is spread over many weak ones.
- `options` — optional `;`-separated `key=value` settings (`.` for none; give `.` for any unused column before it):
  - `min_anchor=N` and `max_mismatch=N` — a **read-quality rule** for supporting reads: at least `N` aligned bases on each side of the junction (soft-clipped bases don't count), and at most `N` mismatches (the `NM` tag; a read without one is not held to the mismatch limit). With either set, the call is made on the reads that pass (`pass_reads`); the others are still counted in `dedup_reads` and listed in the reads TSV.
  - `inclusion=D>A,...` — the normal splice junctions of the skipped sequence, as 1-based `donor>acceptor` (same convention as the junction TSV). Their reads measure the included isoform, so the skip is also reported as a percentage of the gene's transcripts (`skip_pct`). Reads are counted on the exact junction.

The built-in GRCh38 baseline:

```
chr3	41224081	41224953	CTNNB1_ex3_skip	CTNNB1	5	41224021-41225572	41224021-41225572	41224609-41224647	41224526-41224753	junction
chr3	41199670	41224953	CTNNB1_ex3_skip	CTNNB1	5	.	.	.	.	junction
chr7	55019365	55155829	EGFRvIII	EGFR	5	.	.	.	.	.	inclusion=55019365>55142286
chr7	116771654	116774880	MET_ex14	MET	5	.	.	.	.	.	min_anchor=10;max_mismatch=3;inclusion=116771654>116771849,116771989>116774881
```

- **CTNNB1 exon 3** — canonical exon 2 → exon 4 junction, but exon 3 loss takes several shapes: exon 2 (or intron 2) joined to exon 4 or 5, exon 2 joined to the middle of exon 3, or early exon 3 joined to the middle of exon 4. What they share is the loss of the GSK3β degron, codons 33–45 (c.97–135, `must_remove`). So any junction with both ends between the start of exon 2 and the edge of exon 5 counts if it removes part of the degron, unless the deletion is confined to exon 3 (`exclude_within`): an in-exon deletion is not exon 3 skipping. Normal splicing (exon 2 → 3, exon 3 → 4) never removes degron bases. A second row adds the exon 1 → exon 4 junction, the loss of exons 2 and 3 together [reported in adrenocortical carcinoma](https://doi.org/10.1038/s41598-018-26799-2). It is matched at that one junction (± `--junction-tolerance`), and both rows are reported as `CTNNB1_ex3_skip`. The call uses the strongest single junction, at 5 dedup reads.
- **EGFRvIII** — exon 1 → exon 8. The inclusion junction exon 1 → 2 measures normally spliced EGFR. It gives `skip_pct` and shows whether EGFR was expressed well enough for a negative result to be meaningful; it does not affect the call.
- **MET exon 14** — exon 13 → exon 15. Skip reads need at least 10 aligned bases on each exon and at most 3 mismatches. In tumors with high MET expression the skip read count otherwise rises with expression: the aligner places spurious reads on this junction, mostly reads that start in exon 15 with a few bases of non-genomic sequence in front, of which the last 4 happen to match the end of exon 13. Real skip reads are anchored well into both exons. The inclusion junctions exon 13 → 14 and exon 14 → 15 give `skip_pct`: background skipping sits well under 1% of MET transcripts, while a tumor with MET exon 14 skipping usually shows a substantial share. A low `skip_pct` does not rule out real skipping, though: in a MET-amplified tumor, abundant normally spliced transcripts can dilute it to a few percent. The call therefore rests on `pass_reads`, not on `skip_pct`.

Chromosome names match with or without a `chr` prefix, so the baseline works with both UCSC- and Ensembl-named BAMs.

Multiple rows may share the same `name` — their read counts are summed into a single output row. With `call_by` `junction`, that row is still called on its strongest single junction.

## Output files

Every report records the genome build and the SkipSeek version that wrote it: in the TSVs as lines starting with `#` above the column header, in the JSON as `genome_build` and `skipseek_version`. A version such as `1.0.0-dev+abc1234` comes from a build that is not a release.

**TSV** (`<prefix>.tsv`), one row per biomarker:

```
#genome_build: GRCh38
#skipseek_version: 1.0.0
biomarker        gene    non_dedup_reads  dedup_reads  detected  call_basis  call_reads  threshold  review  pass_reads  inclusion_reads  skip_pct
MET_ex14         MET     42               38           Y         total       34          5          N       34          3.50             90.67
EGFRvIII         EGFR    3                2            N         total       2           5          Y       .           412.00           0.48
CTNNB1_ex3_skip  CTNNB1  0                0            N         junction    0           5          N       .           .                .
```

`detected` is `call_reads` ≥ `threshold`. `call_reads` is the total when `call_basis` is `total`, or the strongest single junction's when it is `junction` (see `call_by` above) — counting `pass_reads` for a row with a read-quality rule, else `dedup_reads`.

`pass_reads` is the dedup reads passing the row's read-quality rule. `inclusion_reads` is the mean dedup reads over the row's inclusion junctions, and `skip_pct` is 100 × skip / (skip + `inclusion_reads`), where skip is `pass_reads` (or `dedup_reads` without a rule). Each is `.` when the row doesn't set it.

`review` is `Y` when a biomarker is not detected but at least one read of the kind it is called on (`pass_reads`, or `dedup_reads` without a rule) supports one of its junctions. The call stays `N`; the flag marks a sub-threshold signal for manual review instead of dropping it silently, and the run also prints a warning for it. Its reads are in the reads TSV below.

**Junction TSV** (`<prefix>.junctions.tsv`), one row per exact junction observed, strongest first within each biomarker. `donor`/`acceptor` are 1-based: the last retained base before the skipped sequence and the first retained base after it. `canonical` is `Y` for the BED row's canonical junction and `N` for a variant accepted by `--junction-tolerance` or by donor/acceptor windows. Each biomarker's rows sum to its totals in the main TSV; biomarkers without supporting reads have no rows.

```
#genome_build: GRCh38
#skipseek_version: 1.0.0
biomarker        gene    chrom  donor      acceptor   canonical  non_dedup_reads  dedup_reads  pass_reads
MET_ex14         MET     chr7   116771654  116774881  Y          40               36           33
MET_ex14         MET     chr7   116771651  116774878  N          2                2            1
EGFRvIII         EGFR    chr7   55019365   55155830   Y          3                2            .
```

This shows which form of an event a sample carries — for CTNNB1, the classic exon 3 skip versus a larger deletion — and helps spot alignment artefacts.

**Reads TSV** (`<prefix>.reads.tsv`), the alignment records behind each junction, for finding them in a genome browser such as IGV (e.g. right-click → *Select by name…*). One row per record; a read's mates and supplementary/secondary records that matched each get a row. Junctions follow the junction TSV's order; within a junction, reads with a passing non-duplicate record come first, then other reads with a non-duplicate record, then duplicates, each by name.

```
#genome_build: GRCh38
#skipseek_version: 1.0.0
biomarker  gene  donor      acceptor   read_name             chrom  pos        flag  mapq  cigar              duplicate  method     left_anchor  right_anchor  mismatches  pass
EGFRvIII   EGFR  55019365   55155830   READ:1:1101:1000:2000 7      55019300   163   255   66M136464N85M      N          ngap       66           85            0           Y
EGFRvIII   EGFR  55019365   55155830   READ:1:1101:1000:2000 7      55155830   83    255   66S85M             N          splitread  66           85            1           Y
```

`donor`/`acceptor` name the junction the read was counted under. `chrom`, `pos` (1-based), `flag`, `mapq` and `cigar` are the record's own, with the BAM's contig names. `duplicate` is `Y` for FLAG `0x400` records, which genome browsers hide by default. `method` is the detection method that matched the record. `left_anchor`/`right_anchor` are the aligned bases on each side of the junction (for a split read, each segment's aligned reference length), `mismatches` the `NM` tag (`.` if absent; summed over both segments of a split read), and `pass` whether the record passes the row's read-quality rule (`Y` when the row has none). At most `--max-review-reads` reads are listed per junction; every junction with fewer reads, which covers every sub-threshold signal at the default, is listed in full.

**JSON** (`<prefix>.json`), an object keyed by biomarker name, with the same junction breakdown:

```json
{
  "genome_build": "GRCh38",
  "skipseek_version": "1.0.0",
  "biomarkers": {
    "MET_ex14": {
      "gene": "MET",
      "non_dedup_reads": 42,
      "dedup_reads": 38,
      "detected": true,
      "call_basis": "total",
      "call_reads": 34,
      "threshold": 5,
      "review": false,
      "junctions": [
        {"chrom": "chr7", "donor": 116771654, "acceptor": 116774881, "canonical": true, "non_dedup_reads": 40, "dedup_reads": 36, "pass_reads": 33},
        {"chrom": "chr7", "donor": 116771651, "acceptor": 116774878, "canonical": false, "non_dedup_reads": 2, "dedup_reads": 2, "pass_reads": 1}
      ],
      "pass_reads": 34,
      "inclusion_reads": 3.5,
      "skip_pct": 90.67,
      "inclusion": [
        {"donor": 116771654, "acceptor": 116771849, "dedup_reads": 4},
        {"donor": 116771989, "acceptor": 116774881, "dedup_reads": 3}
      ]
    }
  }
}
```

`pass_reads`, `inclusion_reads` and `skip_pct` are `null` (and `inclusion` absent) when the row doesn't set them.

A read is attributed to one junction (the first its alignment records matched), so junction counts never double-count a fragment.

## Development

```sh
make build       # or: go build ./...
make test         # or: go test ./...
make vet          # or: go vet ./...
make fmt-check    # or: gofmt -l .
make fmt          # apply gofmt -w .
make check        # everything CI checks: lint, vulnerability scan, tests
make clean        # remove build/dist artifacts
```

Pull requests go to the `test` branch; see [CONTRIBUTING.md](CONTRIBUTING.md). The checks, versioning and release process are described in the [developer guide](DEVELOPER.md).

## License

MIT — see [LICENSE](LICENSE).
