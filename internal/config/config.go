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

	// JunctionTolerance is how many bp an observed junction may differ from
	// a region's canonical junction and still count, for both the N-gap and
	// split-read methods. Regions with explicit donor/acceptor windows in
	// the BED ignore it.
	JunctionTolerance int

	// MaxReviewReads caps how many reads per junction <prefix>.reads.tsv
	// lists; 0 lists all.
	MaxReviewReads int
}

// Parse parses os.Args[1:]-style arguments into a Config.
func Parse(args []string) (Config, error) {
	fs := flag.NewFlagSet("skipseek", flag.ContinueOnError)

	cfg := Config{}
	fs.StringVar(&cfg.BamPath, "bam", "", "path to sorted+indexed input BAM (required)")
	fs.StringVar(&cfg.BedPath, "bed", "", "path to BED file of exon-skip junctions; if omitted, falls back to the app's built-in baseline regions for -genome-build, if one exists")
	fs.StringVar(&cfg.OutPrefix, "out", "skipseek", "output path prefix; writes <prefix>.tsv, <prefix>.junctions.tsv, <prefix>.reads.tsv and <prefix>.json")
	fs.IntVar(&cfg.MapQCutoff, "mapq", 1, "minimum MAPQ to keep a read")
	fs.IntVar(&cfg.Threshold, "threshold", bedio.DefaultThreshold, "default minimum dedup read support to call a region detected; overridden per-region by the BED's call_read_threshold column when present")
	fs.IntVar(&cfg.Padding, "padding", 150, "bp to widen the indexed BAM query window beyond each junction, to catch soft-clipped/split reads whose primary alignment lies just outside it")
	fs.IntVar(&cfg.Threads, "threads", runtime.GOMAXPROCS(0), "number of BED regions to scan concurrently")
	fs.IntVar(&cfg.Threads, "j", runtime.GOMAXPROCS(0), "alias for -threads")
	fs.IntVar(&cfg.JunctionTolerance, "junction-tolerance", 5, "bp an observed junction's start or end may differ from a BED row's canonical skip junction and still count (ignored for rows with explicit donor/acceptor windows)")
	fs.IntVar(&cfg.MaxReviewReads, "max-review-reads", 20, "most reads listed per junction in <prefix>.reads.tsv; 0 lists all (counts are never capped)")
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
	if cfg.MapQCutoff < 0 {
		return Config{}, fmt.Errorf("config: -mapq must be >= 0")
	}
	if cfg.JunctionTolerance < 0 {
		return Config{}, fmt.Errorf("config: -junction-tolerance must be >= 0")
	}
	if cfg.MaxReviewReads < 0 {
		return Config{}, fmt.Errorf("config: -max-review-reads must be >= 0")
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
