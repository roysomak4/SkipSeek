// Command skipseek detects exon-skipping events from targeted hybrid-capture
// RNA-seq BAMs against a BED file of exon-skip junctions.
package main

import (
	"errors"
	"fmt"
	"os"
	"sync"

	"github.com/spf13/pflag"

	"github.com/roysomak4/SkipSeek/internal/bamscan"
	"github.com/roysomak4/SkipSeek/internal/bedio"
	"github.com/roysomak4/SkipSeek/internal/config"
	"github.com/roysomak4/SkipSeek/internal/detect"
	"github.com/roysomak4/SkipSeek/internal/genome"
	"github.com/roysomak4/SkipSeek/internal/logx"
	"github.com/roysomak4/SkipSeek/internal/report"
	"github.com/roysomak4/SkipSeek/internal/version"
)

func main() {
	if err := run(os.Args[1:]); err != nil {
		logx.Error("%v", err)
		os.Exit(1)
	}
}

func run(args []string) error {
	cfg, err := config.Parse(args)
	if errors.Is(err, pflag.ErrHelp) {
		return nil
	}
	if errors.Is(err, config.ErrVersion) {
		_, err := fmt.Println("skipseek " + version.Long())
		return err
	}
	if err != nil {
		return err
	}

	if err := checkGenomeBuild(cfg); err != nil {
		return err
	}
	checkDuplicatesMarked(cfg)

	regions, err := loadRegions(cfg)
	if err != nil {
		return err
	}
	if len(regions) == 0 {
		return fmt.Errorf("no regions found in %s", regionsSource(cfg))
	}
	config.ResolveThresholds(regions, cfg.Threshold)

	results, err := scanRegions(cfg, regions)
	if err != nil {
		return err
	}

	aggregated := report.Aggregate(results)
	meta := report.Meta{GenomeBuild: string(cfg.GenomeBuild), Version: version.String()}

	if err := report.WriteTSV(cfg.OutPrefix+".tsv", meta, aggregated); err != nil {
		return err
	}
	if err := report.WriteJSON(cfg.OutPrefix+".json", meta, aggregated); err != nil {
		return err
	}
	if err := report.WriteJunctionsTSV(cfg.OutPrefix+".junctions.tsv", meta, aggregated); err != nil {
		return err
	}

	if err := report.WriteReadsTSV(cfg.OutPrefix+".reads.tsv", meta, aggregated, cfg.MaxReviewReads); err != nil {
		return err
	}

	for _, r := range aggregated {
		if r.NeedsReview() {
			logx.Warn("%s: not detected, but %d dedup read(s) support it (call reads %d < threshold %d); review %s.reads.tsv",
				r.Biomarker, r.DedupReads, r.CallReads, r.Threshold, cfg.OutPrefix)
		}
	}

	p := cfg.OutPrefix
	logx.Info("wrote %s.tsv, %s.junctions.tsv, %s.reads.tsv and %s.json", p, p, p, p)
	return nil
}

// loadRegions returns the run's candidate regions: cfg.BedPath if given,
// otherwise the app's built-in baseline regions for cfg.GenomeBuild.
// config.Parse already guarantees one of those two sources is available.
func loadRegions(cfg config.Config) ([]bedio.Region, error) {
	if cfg.BedPath != "" {
		return bedio.Parse(cfg.BedPath)
	}
	return bedio.Baseline(cfg.GenomeBuild)
}

// regionsSource describes where loadRegions pulled regions from, for error
// messages.
func regionsSource(cfg config.Config) string {
	if cfg.BedPath != "" {
		return cfg.BedPath
	}
	return fmt.Sprintf("the built-in %s baseline", cfg.GenomeBuild)
}

// checkGenomeBuild compares the BAM header's chromosome dictionary against
// cfg.GenomeBuild and, by default, fails the run if it finds a mismatch: a
// wrong genome build silently shifts every coordinate, and can produce
// false positive or false negative calls without any other visible sign
// something's off, so this is a hard stop rather than a warning a user
// might not notice. --ignore-genome-build-mismatch downgrades it to a
// stderr warning instead.
//
// If the BAM's header can't even be read, this returns nil rather than
// erroring - that failure will surface again, fatally and with more
// context, when scanRegions opens its indexed Scanners below.
func checkGenomeBuild(cfg config.Config) error {
	refLengths, err := bamscan.HeaderRefLengths(cfg.BamPath)
	if err != nil {
		return nil
	}

	mismatches := genome.CheckHeader(cfg.GenomeBuild, refLengths)
	if len(mismatches) == 0 {
		return nil
	}

	for _, m := range mismatches {
		logx.Warn("%s", m)
	}
	if cfg.IgnoreGenomeBuildMismatch {
		return nil
	}
	return fmt.Errorf("genome build mismatch: %s does not appear to be aligned against %s (see warnings above); pass --ignore-genome-build-mismatch to run anyway",
		cfg.BamPath, cfg.GenomeBuild)
}

// checkDuplicatesMarked warns when the BAM header shows no duplicate-marking
// step. dedup_reads relies on FLAG 0x400, so on an unmarked BAM it silently
// equals non_dedup_reads and the threshold is applied to raw read counts.
// This is a warning, not an error: an @PG line can be stripped by later
// processing even when duplicates were marked. An unreadable header is left
// for scanRegions to report.
func checkDuplicatesMarked(cfg config.Config) {
	marked, err := bamscan.DuplicatesMarked(cfg.BamPath)
	if err != nil || marked {
		return
	}
	logx.Warn("%s has no duplicate-marking step in its header (@PG); dedup_reads will equal non_dedup_reads unless duplicates are flagged (run e.g. sambamba markdup or Picard MarkDuplicates first)", cfg.BamPath)
}

// scanRegions queries and tallies every region using up to cfg.Threads
// concurrent workers. The BAI index is loaded once and shared; each worker
// opens its own bamscan.Scanner (its own file handle), since bam.Reader
// seeks can't be shared across goroutines. Records stream straight into
// the region's detect.Tallier rather than being collected first.
func scanRegions(cfg config.Config, regions []bedio.Region) ([]detect.RegionResult, error) {
	results := make([]detect.RegionResult, len(regions))

	jobs := make(chan int, len(regions))
	for i := range regions {
		jobs <- i
	}
	close(jobs)

	workers := cfg.Threads
	if workers > len(regions) {
		workers = len(regions)
	}

	var wg sync.WaitGroup
	var mu sync.Mutex
	var firstErr error
	recordErr := func(err error) {
		mu.Lock()
		if firstErr == nil {
			firstErr = err
		}
		mu.Unlock()
	}

	opts := detect.Options{JunctionTolerance: cfg.JunctionTolerance}

	idx, err := bamscan.LoadIndex(cfg.BamPath)
	if err != nil {
		return nil, err
	}

	for w := 0; w < workers; w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()

			scanner, err := bamscan.OpenWithIndex(cfg.BamPath, idx, cfg.MapQCutoff, cfg.Padding)
			if err != nil {
				recordErr(err)
				return
			}
			defer scanner.Close()

			for i := range jobs {
				region := regions[i]
				tallier := detect.NewTallier(region, opts)
				if err := scanner.Scan(region, tallier.Add); err != nil {
					recordErr(fmt.Errorf("region %s: %w", region.Biomarker, err))
					continue
				}
				results[i] = tallier.Result()
			}
		}()
	}
	wg.Wait()

	if firstErr != nil {
		return nil, firstErr
	}
	return results, nil
}
