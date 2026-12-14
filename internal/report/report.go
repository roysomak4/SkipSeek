// Package report aggregates per-BED-row detection results into one row per
// biomarker and writes the final TSV and JSON reports.
package report

import (
	"encoding/json"
	"fmt"
	"os"
	"sort"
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
// The merged row calls by its strongest junction if any merged row does,
// using the merged per-junction counts.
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
			cp.Reads = nil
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
			m.CallByJunction = m.CallByJunction || r.CallByJunction
		}

		m.Reads = append(m.Reads, r.Reads...)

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
		m.Junctions = make([]detect.JunctionCount, 0, len(junctions[biomarker]))
		for _, jc := range junctions[biomarker] {
			m.Junctions = append(m.Junctions, *jc)
		}
		detect.SortJunctions(m.Junctions)
		m.Call()
		out = append(out, *m)
	}
	return out
}

// WriteTSV writes the fixed-column report:
// biomarker, gene, non_dedup_reads, dedup_reads, detected (Y/N),
// call_basis (total/junction), call_reads, threshold, review (Y/N).
// detected is call_reads >= threshold, where call_reads is dedup_reads or,
// for call_basis junction, the strongest junction's dedup reads. review is
// Y when detected is N but at least one dedup read supports a junction
// (see detect.RegionResult.NeedsReview).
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
	fmt.Fprintln(w, "biomarker\tgene\tnon_dedup_reads\tdedup_reads\tdetected\tcall_basis\tcall_reads\tthreshold\treview")
	for _, r := range results {
		fmt.Fprintf(w, "%s\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\n",
			r.Biomarker, r.Gene, r.NonDedupReads, r.DedupReads, yn(r.Detected), callBasis(r), r.CallReads, r.Threshold, yn(r.NeedsReview()))
	}
	if err := w.Flush(); err != nil {
		return fmt.Errorf("report: %w", err)
	}
	return nil
}

// yn renders b as Y or N.
func yn(b bool) string {
	if b {
		return "Y"
	}
	return "N"
}

// callBasis names what r's call was decided on.
func callBasis(r detect.RegionResult) string {
	if r.CallByJunction {
		return "junction"
	}
	return "total"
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
			fmt.Fprintf(w, "%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\n",
				r.Biomarker, r.Gene, jc.Chrom, jc.Donor, jc.Acceptor, yn(jc.Canonical), jc.NonDedupReads, jc.DedupReads)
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
	CallBasis     string         `json:"call_basis"`
	CallReads     int            `json:"call_reads"`
	Threshold     int            `json:"threshold"`
	Review        bool           `json:"review"`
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
			CallBasis:     callBasis(r),
			CallReads:     r.CallReads,
			Threshold:     r.Threshold,
			Review:        r.NeedsReview(),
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

// WriteReadsTSV writes the alignment records behind each junction, for
// manual review in a genome browser, one row per record:
// biomarker, gene, donor, acceptor, read_name, chrom, pos, flag, mapq,
// cigar, duplicate (Y/N), method (ngap/splitread).
//
// donor/acceptor name the junction the read was counted under, as in
// WriteJunctionsTSV. chrom/pos/flag/mapq/cigar are the record's own fields
// as the BAM has them (pos 1-based), so chrom:pos can be pasted into a
// genome browser. Junctions follow WriteJunctionsTSV's order; within one,
// reads with a non-duplicate record come first, then by name.
//
// maxPerJunction caps how many reads (QNAMEs, each with all its matching
// records) are listed per junction; 0 lists all. Every junction below the
// cap is listed in full, which covers all sub-threshold signals at the
// default; the cap only trims strongly supported junctions, whose full
// counts stay in the main and junction TSVs. genomeBuild is recorded as in
// WriteTSV.
func WriteReadsTSV(path, genomeBuild string, results []detect.RegionResult, maxPerJunction int) error {
	f, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("report: %w", err)
	}
	defer f.Close()

	w := tabwriter.NewWriter(f, 0, 4, 1, ' ', 0)
	fmt.Fprintf(w, "#genome_build: %s\n", genomeBuild)
	fmt.Fprintln(w, "biomarker\tgene\tdonor\tacceptor\tread_name\tchrom\tpos\tflag\tmapq\tcigar\tduplicate\tmethod")
	for _, r := range results {
		byJunction := make(map[detect.Junction]map[string][]detect.SupportRead)
		for _, rd := range r.Reads {
			names := byJunction[rd.Junction]
			if names == nil {
				names = make(map[string][]detect.SupportRead)
				byJunction[rd.Junction] = names
			}
			names[rd.Name] = append(names[rd.Name], rd)
		}
		for _, jc := range r.Junctions {
			for _, recs := range orderedReads(byJunction[jc.Junction], maxPerJunction) {
				for _, rd := range recs {
					fmt.Fprintf(w, "%s\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\n",
						r.Biomarker, r.Gene, rd.Junction.Donor, rd.Junction.Acceptor, rd.Name,
						rd.Chrom, rd.Pos, int(rd.Flags), rd.MapQ, rd.Cigar, yn(rd.Duplicate()), rd.Method)
				}
			}
		}
	}
	if err := w.Flush(); err != nil {
		return fmt.Errorf("report: %w", err)
	}
	return nil
}

// orderedReads returns one junction's reads grouped by QNAME, each group's
// records in position order: groups with a non-duplicate record first,
// then by name, cut to max groups when max > 0.
func orderedReads(names map[string][]detect.SupportRead, max int) [][]detect.SupportRead {
	groups := make([][]detect.SupportRead, 0, len(names))
	for _, recs := range names {
		sort.Slice(recs, func(i, j int) bool {
			if recs[i].Pos != recs[j].Pos {
				return recs[i].Pos < recs[j].Pos
			}
			return recs[i].Flags < recs[j].Flags
		})
		groups = append(groups, recs)
	}
	allDup := func(recs []detect.SupportRead) bool {
		for _, rd := range recs {
			if !rd.Duplicate() {
				return false
			}
		}
		return true
	}
	sort.Slice(groups, func(i, j int) bool {
		di, dj := allDup(groups[i]), allDup(groups[j])
		if di != dj {
			return !di
		}
		return groups[i][0].Name < groups[j][0].Name
	})
	if max > 0 && len(groups) > max {
		groups = groups[:max]
	}
	return groups
}
