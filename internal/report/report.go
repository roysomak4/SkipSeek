// Package report aggregates per-BED-row detection results into one row per
// biomarker and writes the final TSV and JSON reports.
package report

import (
	"bufio"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"
	"text/tabwriter"

	"github.com/roysomak4/SkipSeek/internal/bedio"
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
// using the merged per-junction counts, and on passing reads if any merged
// row has a read-quality rule. Inclusion junction counts are summed per
// junction, in first-seen order.
//
// Output order follows each biomarker's first appearance in results.
func Aggregate(results []detect.RegionResult) []detect.RegionResult {
	order := make([]string, 0, len(results))
	merged := make(map[string]*detect.RegionResult, len(results))
	junctions := make(map[string]map[detect.Junction]*detect.JunctionCount, len(results))
	inclusion := make(map[string]map[bedio.InclusionJunction]int, len(results))

	for _, r := range results {
		m, ok := merged[r.Biomarker]
		if !ok {
			cp := r
			cp.Junctions = nil
			cp.Reads = nil
			cp.Inclusion = nil
			m = &cp
			merged[r.Biomarker] = m
			junctions[r.Biomarker] = make(map[detect.Junction]*detect.JunctionCount)
			inclusion[r.Biomarker] = make(map[bedio.InclusionJunction]int)
			order = append(order, r.Biomarker)
		} else {
			m.NonDedupReads += r.NonDedupReads
			m.DedupReads += r.DedupReads
			m.PassReads += r.PassReads
			if r.Threshold > m.Threshold {
				m.Threshold = r.Threshold
			}
			m.CallByJunction = m.CallByJunction || r.CallByJunction
			m.Filtered = m.Filtered || r.Filtered
		}

		for _, ic := range r.Inclusion {
			if _, ok := inclusion[r.Biomarker][ic.InclusionJunction]; !ok {
				m.Inclusion = append(m.Inclusion, detect.InclusionCount{InclusionJunction: ic.InclusionJunction})
			}
			inclusion[r.Biomarker][ic.InclusionJunction] += ic.DedupReads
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
			acc.PassReads += jc.PassReads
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
		for i := range m.Inclusion {
			m.Inclusion[i].DedupReads = inclusion[biomarker][m.Inclusion[i].InclusionJunction]
		}
		m.Call()
		out = append(out, *m)
	}
	return out
}

// Meta is the run information recorded in every report.
type Meta struct {
	GenomeBuild string // reference genome build the BAM was scanned against
	Version     string // SkipSeek version that wrote the report
}

// writeFile creates path and fills it with write. It fails if any part of
// the content could not be stored, including errors that only appear on
// close (common on network shares), so a truncated report is never taken
// for a complete one.
func writeFile(path string, write func(io.Writer) error) error {
	f, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("report: %w", err)
	}
	if err := errors.Join(writeBuffered(f, write), f.Close()); err != nil {
		return fmt.Errorf("report: writing %s: %w", path, err)
	}
	return nil
}

// writeBuffered runs write on a bufio.Writer over dst. The bufio.Writer
// keeps the first write error and returns it from Flush, so write itself may
// ignore the errors of individual prints.
func writeBuffered(dst io.Writer, write func(io.Writer) error) error {
	bw := bufio.NewWriter(dst)
	if err := write(bw); err != nil {
		return err
	}
	return bw.Flush()
}

// writeTable writes an aligned table to path: the meta comment lines, then
// whatever rows prints.
func writeTable(path string, meta Meta, rows func(*tabwriter.Writer)) error {
	return writeFile(path, func(out io.Writer) error {
		w := tabwriter.NewWriter(out, 0, 4, 1, ' ', 0)
		fmt.Fprintf(w, "#genome_build: %s\n#skipseek_version: %s\n", meta.GenomeBuild, meta.Version)
		rows(w)
		return w.Flush()
	})
}

// WriteTSV writes the fixed-column report:
// biomarker, gene, non_dedup_reads, dedup_reads, detected (Y/N),
// call_basis (total/junction), call_reads, threshold, review (Y/N),
// pass_reads, inclusion_reads, skip_pct.
// detected is call_reads >= threshold, where call_reads is the total or,
// for call_basis junction, the strongest junction's reads - passing reads
// when the row has a read-quality rule, else dedup reads. review is Y when
// detected is N but at least one such read exists (see
// detect.RegionResult.NeedsReview). pass_reads is the dedup reads passing
// the read-quality rule; inclusion_reads the mean dedup reads over the
// inclusion junctions; skip_pct the skipped isoform's percentage (see
// detect.RegionResult.SkipPercent). Each is "." where not applicable.
//
// meta is recorded as leading "#key: value" comment lines, ahead of the
// column header.
func WriteTSV(path string, meta Meta, results []detect.RegionResult) error {
	return writeTable(path, meta, func(w *tabwriter.Writer) {
		fmt.Fprintln(w, "biomarker\tgene\tnon_dedup_reads\tdedup_reads\tdetected\tcall_basis\tcall_reads\tthreshold\treview\tpass_reads\tinclusion_reads\tskip_pct")
		for _, r := range results {
			inc, pct := naFloat(r.InclusionReads()), naFloat(r.SkipPercent())
			fmt.Fprintf(w, "%s\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\n",
				r.Biomarker, r.Gene, r.NonDedupReads, r.DedupReads, yn(r.Detected), callBasis(r), r.CallReads, r.Threshold, yn(r.NeedsReview()),
				passCol(r.Filtered, r.PassReads), inc, pct)
		}
	})
}

// naFloat renders v with two decimals, or "." when !ok.
func naFloat(v float64, ok bool) string {
	if !ok {
		return "."
	}
	return strconv.FormatFloat(v, 'f', 2, 64)
}

// passCol renders a pass_reads count, or "." without a read-quality rule.
func passCol(filtered bool, n int) string {
	if !filtered {
		return "."
	}
	return strconv.Itoa(n)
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
// non_dedup_reads, dedup_reads, pass_reads ("." without a read-quality
// rule).
//
// donor/acceptor are 1-based: the last retained base before the skipped
// sequence and the first retained base after it. Biomarkers with no
// supporting reads have no rows. meta is recorded as in WriteTSV.
func WriteJunctionsTSV(path string, meta Meta, results []detect.RegionResult) error {
	return writeTable(path, meta, func(w *tabwriter.Writer) {
		fmt.Fprintln(w, "biomarker\tgene\tchrom\tdonor\tacceptor\tcanonical\tnon_dedup_reads\tdedup_reads\tpass_reads")
		for _, r := range results {
			for _, jc := range r.Junctions {
				fmt.Fprintf(w, "%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%s\n",
					r.Biomarker, r.Gene, jc.Chrom, jc.Donor, jc.Acceptor, yn(jc.Canonical), jc.NonDedupReads, jc.DedupReads, passCol(r.Filtered, jc.PassReads))
			}
		}
	})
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

	// Read-quality rule and inclusion results; null when not applicable.
	PassReads      *int            `json:"pass_reads"`
	InclusionReads *float64        `json:"inclusion_reads"`
	SkipPct        *float64        `json:"skip_pct"`
	Inclusion      []jsonInclusion `json:"inclusion,omitempty"`
}

// jsonInclusion is one inclusion junction's support.
type jsonInclusion struct {
	Donor      int `json:"donor"`
	Acceptor   int `json:"acceptor"`
	DedupReads int `json:"dedup_reads"`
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
	PassReads     *int   `json:"pass_reads"`
}

// jsonReport is the top-level shape of the JSON report.
type jsonReport struct {
	GenomeBuild     string               `json:"genome_build"`
	SkipSeekVersion string               `json:"skipseek_version"`
	Biomarkers      map[string]jsonEntry `json:"biomarkers"`
}

// intPtr returns &n, or nil when !ok.
func intPtr(ok bool, n int) *int {
	if !ok {
		return nil
	}
	return &n
}

// floatPtr returns &v rounded to two decimals, or nil when !ok.
func floatPtr(v float64, ok bool) *float64 {
	if !ok {
		return nil
	}
	v, _ = strconv.ParseFloat(strconv.FormatFloat(v, 'f', 2, 64), 64)
	return &v
}

// WriteJSON writes the report as
// {genome_build, skipseek_version, biomarkers: {<name>: {...}}}.
// Each biomarker carries its "junctions" list (empty when no reads
// support it).
func WriteJSON(path string, meta Meta, results []detect.RegionResult) error {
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
				PassReads:     intPtr(r.Filtered, jc.PassReads),
			})
		}
		var inclusion []jsonInclusion
		for _, ic := range r.Inclusion {
			inclusion = append(inclusion, jsonInclusion{Donor: ic.Donor, Acceptor: ic.Acceptor, DedupReads: ic.DedupReads})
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

			PassReads:      intPtr(r.Filtered, r.PassReads),
			InclusionReads: floatPtr(r.InclusionReads()),
			SkipPct:        floatPtr(r.SkipPercent()),
			Inclusion:      inclusion,
		}
	}

	return writeFile(path, func(w io.Writer) error {
		enc := json.NewEncoder(w)
		enc.SetIndent("", "  ")
		return enc.Encode(jsonReport{GenomeBuild: meta.GenomeBuild, SkipSeekVersion: meta.Version, Biomarkers: biomarkers})
	})
}

// WriteReadsTSV writes the alignment records behind each junction, for
// manual review in a genome browser, one row per record:
// biomarker, gene, donor, acceptor, read_name, chrom, pos, flag, mapq,
// cigar, duplicate (Y/N), method (ngap/splitread), left_anchor,
// right_anchor, mismatches, pass (Y/N).
//
// donor/acceptor name the junction the read was counted under, as in
// WriteJunctionsTSV. chrom/pos/flag/mapq/cigar are the record's own fields
// as the BAM has them (pos 1-based), so chrom:pos can be pasted into a
// genome browser. left_anchor/right_anchor are the aligned bases either
// side of the junction, mismatches the NM tag ("." if absent), pass whether
// the record passes the region's read-quality rule (Y without one).
// Junctions follow WriteJunctionsTSV's order; within one, reads with a
// passing non-duplicate record come first, then other reads with a
// non-duplicate record, then duplicates, each by name.
//
// maxPerJunction caps how many reads (QNAMEs, each with all its matching
// records) are listed per junction; 0 lists all. Every junction below the
// cap is listed in full, which covers all sub-threshold signals at the
// default; the cap only trims strongly supported junctions, whose full
// counts stay in the main and junction TSVs. meta is recorded as in
// WriteTSV.
func WriteReadsTSV(path string, meta Meta, results []detect.RegionResult, maxPerJunction int) error {
	return writeTable(path, meta, func(w *tabwriter.Writer) {
		fmt.Fprintln(w, "biomarker\tgene\tdonor\tacceptor\tread_name\tchrom\tpos\tflag\tmapq\tcigar\tduplicate\tmethod\tleft_anchor\tright_anchor\tmismatches\tpass")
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
						nm := "."
						if rd.Mismatches >= 0 {
							nm = strconv.Itoa(rd.Mismatches)
						}
						fmt.Fprintf(w, "%s\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%s\t%s\n",
							r.Biomarker, r.Gene, rd.Junction.Donor, rd.Junction.Acceptor, rd.Name,
							rd.Chrom, rd.Pos, int(rd.Flags), rd.MapQ, rd.Cigar, yn(rd.Duplicate()), rd.Method,
							rd.LeftAnchor, rd.RightAnchor, nm, yn(rd.Pass))
					}
				}
			}
		}
	})
}

// orderedReads returns one junction's reads grouped by QNAME, each group's
// records in position order: groups with a non-duplicate record first,
// ranked as in WriteReadsTSV (passing non-duplicate, other non-duplicate,
// duplicate-only), then by name, cut to max groups when max > 0.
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
	rank := func(recs []detect.SupportRead) int {
		nonDup, pass := false, false
		for _, rd := range recs {
			nonDup = nonDup || !rd.Duplicate()
			pass = pass || rd.Pass
		}
		switch {
		case nonDup && pass:
			return 0
		case nonDup:
			return 1
		}
		return 2
	}
	sort.Slice(groups, func(i, j int) bool {
		ri, rj := rank(groups[i]), rank(groups[j])
		if ri != rj {
			return ri < rj
		}
		return groups[i][0].Name < groups[j][0].Name
	})
	if max > 0 && len(groups) > max {
		groups = groups[:max]
	}
	return groups
}
