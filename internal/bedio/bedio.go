// Package bedio parses the BED file describing candidate exon-skip breakpoint
// regions into a slice of Region values.
package bedio

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"
)

// DefaultThreshold is used for a region when neither the BED row nor the CLI
// specify a call_read_threshold.
const DefaultThreshold = 5

// Region is one candidate breakpoint pair read from the BED file.
//
// Start/End are the exact flanking breakpoints of the skip junction (0-based,
// half-open, per BED convention), not a broad search window.
type Region struct {
	Chrom      string
	Start      int
	End        int
	Biomarker  string // BED "name" column
	Gene       string
	Transcript string

	// ThresholdOverride is the region's call_read_threshold column value, if
	// present in the BED row. nil means the row didn't specify one, and the
	// CLI default should be used instead (see config.ResolveThresholds).
	ThresholdOverride *int

	// Threshold is the resolved minimum dedup read support required to call
	// this region detected. It is left unresolved (zero) until
	// config.ResolveThresholds is applied.
	Threshold int
}

// Parse reads a BED file with columns:
//
//	chrom  start  end  name  gene  call_read_threshold
//
// gene is expected in "GENE;TRANSCRIPT" form; call_read_threshold is
// optional and may be omitted from a row entirely. Blank lines and lines
// starting with '#' (comments) or "track"/"browser" (BED header lines) are
// skipped.
func Parse(path string) ([]Region, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, fmt.Errorf("bedio: %w", err)
	}
	defer f.Close()

	regions, err := parse(f)
	if err != nil {
		return nil, fmt.Errorf("bedio: %s: %w", path, err)
	}
	return regions, nil
}

func parse(r io.Reader) ([]Region, error) {
	var regions []Region

	sc := bufio.NewScanner(r)
	lineNo := 0
	for sc.Scan() {
		lineNo++
		line := strings.TrimSpace(sc.Text())
		if line == "" || strings.HasPrefix(line, "#") ||
			strings.HasPrefix(line, "track") || strings.HasPrefix(line, "browser") {
			continue
		}

		fields := strings.Split(line, "\t")
		if len(fields) < 5 {
			return nil, fmt.Errorf("line %d: expected at least 5 tab-separated columns, got %d", lineNo, len(fields))
		}

		start, err := strconv.Atoi(fields[1])
		if err != nil {
			return nil, fmt.Errorf("line %d: invalid start %q: %w", lineNo, fields[1], err)
		}
		end, err := strconv.Atoi(fields[2])
		if err != nil {
			return nil, fmt.Errorf("line %d: invalid end %q: %w", lineNo, fields[2], err)
		}
		if end <= start {
			return nil, fmt.Errorf("line %d: end (%d) must be greater than start (%d)", lineNo, end, start)
		}

		region := Region{
			Chrom:     fields[0],
			Start:     start,
			End:       end,
			Biomarker: fields[3],
			Gene:      fields[4],
		}
		if gene, transcript, ok := strings.Cut(fields[4], ";"); ok {
			region.Gene, region.Transcript = gene, transcript
		}

		if len(fields) >= 6 && strings.TrimSpace(fields[5]) != "" {
			threshold, err := strconv.Atoi(strings.TrimSpace(fields[5]))
			if err != nil {
				return nil, fmt.Errorf("line %d: invalid call_read_threshold %q: %w", lineNo, fields[5], err)
			}
			region.ThresholdOverride = &threshold
		}

		regions = append(regions, region)
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}

	return regions, nil
}

// ChromEqual reports whether a and b name the same chromosome, tolerating a
// "chr" prefix mismatch between the BED and a BAM's reference dictionary
// (e.g. BED says "chr7" but records use rname "7", or vice versa).
func ChromEqual(a, b string) bool {
	if a == b {
		return true
	}
	return strings.TrimPrefix(a, "chr") == strings.TrimPrefix(b, "chr")
}
