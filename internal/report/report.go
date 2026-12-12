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
// Junction counts are merged the same way: the same junction seen via two
// rows is summed into one entry, which is canonical if it was canonical for
// either row.
//
// Output order follows each biomarker's first appearance in results.
func Aggregate(results []detect.RegionResult) []detect.RegionResult {
	order := make([]string, 0, len(results))
	merged := make(map[string]*detect.RegionResult, len(results))
	junctions := make(map[string]map[detect.Junction]*detect.JunctionCount, len(results))

	for _, r := range results {
		m, ok := merged[r.Biomarker]
		if !ok {
			cp := r
			cp.Junctions = nil
			m = &cp
			merged[r.Biomarker] = m
			junctions[r.Biomarker] = make(map[detect.Junction]*detect.JunctionCount)
			order = append(order, r.Biomarker)
		} else {
			m.NonDedupReads += r.NonDedupReads
			m.DedupReads += r.DedupReads
			if r.Threshold > m.Threshold {
				m.Threshold = r.Threshold
			}
		}

		byJunction := junctions[r.Biomarker]
		for _, jc := range r.Junctions {
			acc, ok := byJunction[jc.Junction]
			if !ok {
				acc = &detect.JunctionCount{Junction: jc.Junction}
				byJunction[jc.Junction] = acc
			}
			acc.Canonical = acc.Canonical || jc.Canonical
			acc.NonDedupReads += jc.NonDedupReads
			acc.DedupReads += jc.DedupReads
		}
	}

	out := make([]detect.RegionResult, 0, len(order))
	for _, biomarker := range order {
		m := merged[biomarker]
		m.Detected = m.DedupReads >= m.Threshold
		m.Junctions = make([]detect.JunctionCount, 0, len(junctions[biomarker]))
		for _, jc := range junctions[biomarker] {
			m.Junctions = append(m.Junctions, *jc)
		}
		detect.SortJunctions(m.Junctions)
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

// WriteJunctionsTSV writes the per-junction breakdown, one row per observed
// junction:
// biomarker, gene, chrom, donor, acceptor, canonical (Y/N),
// non_dedup_reads, dedup_reads.
//
// donor/acceptor are 1-based: the last retained base before the skipped
// sequence and the first retained base after it. Biomarkers with no
// supporting reads have no rows. genomeBuild is recorded as in WriteTSV.
func WriteJunctionsTSV(path, genomeBuild string, results []detect.RegionResult) error {
	f, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("report: %w", err)
	}
	defer f.Close()

	w := tabwriter.NewWriter(f, 0, 4, 1, ' ', 0)
	fmt.Fprintf(w, "#genome_build: %s\n", genomeBuild)
	fmt.Fprintln(w, "biomarker\tgene\tchrom\tdonor\tacceptor\tcanonical\tnon_dedup_reads\tdedup_reads")
	for _, r := range results {
		for _, jc := range r.Junctions {
			canonical := "N"
			if jc.Canonical {
				canonical = "Y"
			}
			fmt.Fprintf(w, "%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\n",
				r.Biomarker, r.Gene, jc.Chrom, jc.Donor, jc.Acceptor, canonical, jc.NonDedupReads, jc.DedupReads)
		}
	}
	if err := w.Flush(); err != nil {
		return fmt.Errorf("report: %w", err)
	}
	return nil
}

// jsonEntry is one biomarker's value in the JSON report's "biomarkers" map.
type jsonEntry struct {
	Gene          string         `json:"gene"`
	Transcript    string         `json:"transcript,omitempty"`
	NonDedupReads int            `json:"non_dedup_reads"`
	DedupReads    int            `json:"dedup_reads"`
	Detected      bool           `json:"detected"`
	Junctions     []jsonJunction `json:"junctions"`
}

// jsonJunction is one entry of a biomarker's "junctions" list; see
// WriteJunctionsTSV for the coordinate convention.
type jsonJunction struct {
	Chrom         string `json:"chrom"`
	Donor         int    `json:"donor"`
	Acceptor      int    `json:"acceptor"`
	Canonical     bool   `json:"canonical"`
	NonDedupReads int    `json:"non_dedup_reads"`
	DedupReads    int    `json:"dedup_reads"`
}

// jsonReport is the top-level shape of the JSON report.
type jsonReport struct {
	GenomeBuild string               `json:"genome_build"`
	Biomarkers  map[string]jsonEntry `json:"biomarkers"`
}

// WriteJSON writes the report as {genome_build, biomarkers: {<name>: {...}}}.
// Each biomarker carries its "junctions" list (empty when no reads
// support it).
func WriteJSON(path, genomeBuild string, results []detect.RegionResult) error {
	biomarkers := make(map[string]jsonEntry, len(results))
	for _, r := range results {
		junctions := make([]jsonJunction, 0, len(r.Junctions))
		for _, jc := range r.Junctions {
			junctions = append(junctions, jsonJunction{
				Chrom:         jc.Chrom,
				Donor:         jc.Donor,
				Acceptor:      jc.Acceptor,
				Canonical:     jc.Canonical,
				NonDedupReads: jc.NonDedupReads,
				DedupReads:    jc.DedupReads,
			})
		}
		biomarkers[r.Biomarker] = jsonEntry{
			Gene:          r.Gene,
			Transcript:    r.Transcript,
			NonDedupReads: r.NonDedupReads,
			DedupReads:    r.DedupReads,
			Detected:      r.Detected,
			Junctions:     junctions,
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
