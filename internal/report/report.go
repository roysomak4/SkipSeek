// Package report aggregates per-BED-row detection results into one row per
// biomarker and writes the final TSV and JSON reports.
package report

import (
	"encoding/json"
	"fmt"
	"os"
	"text/tabwriter"

	"github.com/roysomak4/SkipSeek/internal/detect"
)

// Aggregate merges results sharing the same Biomarker into a single row:
// read counts are summed, and Detected is recomputed against the merged
// counts rather than OR'd from the individual rows' calls.
//
// Merged rows may carry different resolved thresholds (e.g. one BED row for
// a biomarker overrides call_read_threshold, another doesn't). The merged
// row uses the highest of them - pooling read support from multiple
// candidate breakpoints is a stronger claim than any single one, so it's
// held to the more conservative (or equal) bar rather than the laxest one.
//
// Output order follows each biomarker's first appearance in results.
func Aggregate(results []detect.RegionResult) []detect.RegionResult {
	order := make([]string, 0, len(results))
	merged := make(map[string]*detect.RegionResult, len(results))

	for _, r := range results {
		m, ok := merged[r.Biomarker]
		if !ok {
			cp := r
			merged[r.Biomarker] = &cp
			order = append(order, r.Biomarker)
			continue
		}
		m.NonDedupReads += r.NonDedupReads
		m.DedupReads += r.DedupReads
		if r.Threshold > m.Threshold {
			m.Threshold = r.Threshold
		}
	}

	out := make([]detect.RegionResult, 0, len(order))
	for _, biomarker := range order {
		m := merged[biomarker]
		m.Detected = m.DedupReads >= m.Threshold
		out = append(out, *m)
	}
	return out
}

// WriteTSV writes the fixed-column report:
// biomarker, gene, non_dedup_reads, dedup_reads, detected (Y/N).
//
// genomeBuild is recorded as a leading "#genome_build: <value>" comment
// line, ahead of the column header.
func WriteTSV(path, genomeBuild string, results []detect.RegionResult) error {
	f, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("report: %w", err)
	}
	defer f.Close()

	w := tabwriter.NewWriter(f, 0, 4, 1, ' ', 0)
	fmt.Fprintf(w, "#genome_build: %s\n", genomeBuild)
	fmt.Fprintln(w, "biomarker\tgene\tnon_dedup_reads\tdedup_reads\tdetected")
	for _, r := range results {
		detected := "N"
		if r.Detected {
			detected = "Y"
		}
		fmt.Fprintf(w, "%s\t%s\t%d\t%d\t%s\n", r.Biomarker, r.Gene, r.NonDedupReads, r.DedupReads, detected)
	}
	if err := w.Flush(); err != nil {
		return fmt.Errorf("report: %w", err)
	}
	return nil
}

// jsonEntry is one biomarker's value in the JSON report's "biomarkers" map.
type jsonEntry struct {
	Gene          string `json:"gene"`
	Transcript    string `json:"transcript,omitempty"`
	NonDedupReads int    `json:"non_dedup_reads"`
	DedupReads    int    `json:"dedup_reads"`
	Detected      bool   `json:"detected"`
}

// jsonReport is the top-level shape of the JSON report.
type jsonReport struct {
	GenomeBuild string               `json:"genome_build"`
	Biomarkers  map[string]jsonEntry `json:"biomarkers"`
}

// WriteJSON writes the report as {genome_build, biomarkers: {<name>: {...}}}.
func WriteJSON(path, genomeBuild string, results []detect.RegionResult) error {
	biomarkers := make(map[string]jsonEntry, len(results))
	for _, r := range results {
		biomarkers[r.Biomarker] = jsonEntry{
			Gene:          r.Gene,
			Transcript:    r.Transcript,
			NonDedupReads: r.NonDedupReads,
			DedupReads:    r.DedupReads,
			Detected:      r.Detected,
		}
	}

	f, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("report: %w", err)
	}
	defer f.Close()

	enc := json.NewEncoder(f)
	enc.SetIndent("", "  ")
	if err := enc.Encode(jsonReport{GenomeBuild: genomeBuild, Biomarkers: biomarkers}); err != nil {
		return fmt.Errorf("report: %w", err)
	}
	return nil
}
