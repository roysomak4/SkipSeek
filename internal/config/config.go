// Package config holds CLI flag parsing and the logic that resolves a run
// configuration (CLI flags combined with BED-row-level overrides) into the
// final settings used by the rest of the pipeline.
package config

import (
	"flag"
	"fmt"
	"runtime"

	"github.com/roysomak4/SkipSeek/internal/bedio"
	"github.com/roysomak4/SkipSeek/internal/genome"
)

// Config is the fully-parsed set of CLI flags for a run.
type Config struct {
	BamPath     string
	BedPath     string
	OutPrefix   string
	MapQCutoff  int
	Threshold   int // default call_read_threshold when a BED row doesn't specify one
	Padding     int // bp to widen the indexed BAM query beyond each region's [Start,End)
	Threads     int
	GenomeBuild genome.Build

	// IgnoreGenomeBuildMismatch downgrades a detected genome build mismatch
	// (see genome.CheckHeader) from a fatal error to a warning. Off by
	// default: a build mismatch silently shifts every coordinate and can
	// produce false positive or false negative calls, so the default is a
	// hard stop rather than a warning a user might not notice.
	IgnoreGenomeBuildMismatch bool

	// MinNGapFraction is the minimum fraction of a region's span that a
	// single CIGAR N op must cover for a spanning read to count via the
	// N-gap method. Exposed as a flag so it can be tuned without a
	// rebuild.
	MinNGapFraction float64

	// SplitReadTolerance is the bp tolerance for the SA-tag split-read
	// fallback method's boundary matching.
	SplitReadTolerance int
}

// Parse parses os.Args[1:]-style arguments into a Config.
func Parse(args []string) (Config, error) {
	fs := flag.NewFlagSet("skipseek", flag.ContinueOnError)

	cfg := Config{}
	fs.StringVar(&cfg.BamPath, "bam", "", "path to sorted+indexed input BAM (required)")
	fs.StringVar(&cfg.BedPath, "bed", "", "path to BED file of candidate breakpoint regions; if omitted, falls back to the app's built-in baseline regions for -genome-build, if one exists")
	fs.StringVar(&cfg.OutPrefix, "out", "skipseek", "output path prefix; writes <prefix>.tsv and <prefix>.json")
	fs.IntVar(&cfg.MapQCutoff, "mapq", 0, "minimum MAPQ to keep a read")
	fs.IntVar(&cfg.Threshold, "threshold", bedio.DefaultThreshold, "default minimum dedup read support to call a region detected; overridden per-region by the BED's call_read_threshold column when present")
	fs.IntVar(&cfg.Padding, "padding", 150, "bp to widen the indexed BAM query window beyond each region's breakpoints, to catch soft-clipped/split reads whose primary alignment starts outside the region")
	fs.IntVar(&cfg.Threads, "threads", runtime.GOMAXPROCS(0), "number of BED regions to scan concurrently")
	fs.IntVar(&cfg.Threads, "j", runtime.GOMAXPROCS(0), "alias for -threads")
	fs.Float64Var(&cfg.MinNGapFraction, "min-ngap-fraction", 0.9, "minimum fraction of a region's span a single CIGAR N op must cover to count as a junction-spanning read; 0 disables the check")
	fs.IntVar(&cfg.SplitReadTolerance, "split-read-tolerance", 5, "bp tolerance for the SA-tag split-read fallback method's breakpoint boundary matching")
	genomeBuildFlag := fs.String("genome-build", "38", "human reference genome build the input BAM is aligned to: 37/GRCh37/hg19 or 38/GRCh38/hg38")
	fs.BoolVar(&cfg.IgnoreGenomeBuildMismatch, "ignore-genome-build-mismatch", false, "downgrade a detected genome build mismatch from a fatal error to a warning; use only if you're certain the mismatch is a false positive")

	if err := fs.Parse(args); err != nil {
		return Config{}, err
	}

	build, err := genome.ParseBuild(*genomeBuildFlag)
	if err != nil {
		return Config{}, err
	}
	cfg.GenomeBuild = build

	if cfg.BamPath == "" {
		return Config{}, fmt.Errorf("config: -bam is required")
	}
	if cfg.BedPath == "" && !bedio.HasBaseline(cfg.GenomeBuild) {
		return Config{}, fmt.Errorf("config: -bed is required (no built-in baseline regions for %s yet)", cfg.GenomeBuild)
	}
	if cfg.Threshold < 0 {
		return Config{}, fmt.Errorf("config: -threshold must be >= 0")
	}
	if cfg.Padding < 0 {
		return Config{}, fmt.Errorf("config: -padding must be >= 0")
	}
	if cfg.Threads < 1 {
		return Config{}, fmt.Errorf("config: -threads must be >= 1")
	}
	if cfg.MinNGapFraction < 0 || cfg.MinNGapFraction > 1 {
		return Config{}, fmt.Errorf("config: -min-ngap-fraction must be between 0 and 1")
	}
	if cfg.SplitReadTolerance < 0 {
		return Config{}, fmt.Errorf("config: -split-read-tolerance must be >= 0")
	}

	return cfg, nil
}

// ResolveThresholds sets each region's resolved Threshold field: the
// region's own BED call_read_threshold if present, else the run's default
// (CLI -threshold, itself defaulted to bedio.DefaultThreshold).
//
// BED value wins per-region because a curator hand-tuning one biomarker's
// sensitivity shouldn't be silently overridden by a blanket CLI flag; the
// CLI default only fills gaps the BED leaves open.
func ResolveThresholds(regions []bedio.Region, defaultThreshold int) {
	for i := range regions {
		if regions[i].ThresholdOverride != nil {
			regions[i].Threshold = *regions[i].ThresholdOverride
		} else {
			regions[i].Threshold = defaultThreshold
		}
	}
}
