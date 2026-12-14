// Package bedio parses the BED file describing candidate exon-skip junctions
// into a slice of Region values.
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

// Window is an inclusive range of 0-based reference positions.
type Window struct {
	Lo, Hi int
}

// Contains reports whether pos lies within w.
func (w Window) Contains(pos int) bool {
	return pos >= w.Lo && pos <= w.Hi
}

// Region is one candidate exon-skip junction read from the BED file.
//
// Start/End are the skipped intron of the canonical skip junction, 0-based
// half-open per BED convention: Start is the first intron base (numerically
// equal to the 1-based last base of the upstream exon, the donor), and End
// is the 0-based first base of the downstream exon (the acceptor).
type Region struct {
	Chrom      string
	Start      int
	End        int
	Biomarker  string // BED "name" column
	Gene       string
	Transcript string

	// IntronStarts/IntronEnds, when set, replace the canonical junction with
	// ranges of accepted junctions: any N op (or split-read gap) whose
	// intron starts within IntronStarts and ends within IntronEnds supports
	// the region. They come from the optional donor_window/acceptor_window
	// BED columns and are stored in the same 0-based intron coordinates as
	// Start/End. nil means only the canonical junction (within the run's
	// junction tolerance) counts - see JunctionWindows.
	IntronStarts *Window
	IntronEnds   *Window

	// MustRemove, when set, requires a supporting junction's skipped
	// sequence to include at least one base of it; ExcludeWithin, when set,
	// rejects a junction whose skipped sequence lies entirely inside it.
	// Both are stored as 0-based inclusive base ranges and come from the
	// optional must_remove/exclude_within BED columns (which need windows).
	// For CTNNB1 they say "the deletion must hit the degron codons 33-45,
	// but a deletion confined to exon 3 is not exon 3 skipping".
	MustRemove    *Window
	ExcludeWithin *Window

	// CallByJunction, from the optional call_by BED column ("junction"),
	// makes the detected call compare the strongest single junction's dedup
	// read support with Threshold, instead of the total across junctions.
	// A real deletion produces one dominant junction, whereas background
	// splicing noise is scattered over many weak ones.
	CallByJunction bool

	// MinAnchor and MaxMismatch, from the options column's min_anchor and
	// max_mismatch keys, are the read-quality rule for supporting reads: a
	// read passes when it has at least MinAnchor aligned bases on each side
	// of the junction and at most *MaxMismatch mismatches (NM tag). When
	// either is set (see HasReadFilter) calls are made on passing reads
	// only. Zero/nil means no limit.
	MinAnchor   int
	MaxMismatch *int

	// Inclusion lists the normal splice junctions of the skipped sequence
	// (e.g. MET exon 13 -> 14 and exon 14 -> 15), from the options column's
	// inclusion key. Their read support measures the included isoform, so
	// the skip can be reported as a fraction of the gene's transcripts.
	Inclusion []InclusionJunction

	// ThresholdOverride is the region's call_read_threshold column value, if
	// present in the BED row. nil means the row didn't specify one, and the
	// CLI default should be used instead (see config.ResolveThresholds).
	ThresholdOverride *int

	// Threshold is the resolved minimum dedup read support required to call
	// this region detected. It is left unresolved (zero) until
	// config.ResolveThresholds is applied.
	Threshold int
}

// InclusionJunction is a normal splice junction of the skipped sequence.
// Donor is the 1-based last base of the upstream exon, Acceptor the 1-based
// first base of the downstream exon (the same convention as the junction
// reports).
type InclusionJunction struct {
	Donor, Acceptor int
}

// HasReadFilter reports whether r sets a read-quality rule (MinAnchor or
// MaxMismatch).
func (r Region) HasReadFilter() bool {
	return r.MinAnchor > 0 || r.MaxMismatch != nil
}

// PassesReadFilter reports whether a supporting read with the given anchors
// (aligned bases either side of the junction) and mismatch count passes r's
// read-quality rule. A negative mismatches means the read carries no NM tag;
// the mismatch limit is then not applied, so a missing tag never drops a
// read.
func (r Region) PassesReadFilter(leftAnchor, rightAnchor, mismatches int) bool {
	if leftAnchor < r.MinAnchor || rightAnchor < r.MinAnchor {
		return false
	}
	if r.MaxMismatch != nil && mismatches >= 0 && mismatches > *r.MaxMismatch {
		return false
	}
	return true
}

// JunctionWindows returns the ranges of intron start and intron end
// positions (0-based, see Region) that support r. Explicit BED windows are
// used as given; otherwise the canonical junction is widened by tolerance bp
// on each side.
func (r Region) JunctionWindows(tolerance int) (starts, ends Window) {
	starts = Window{Lo: r.Start - tolerance, Hi: r.Start + tolerance}
	ends = Window{Lo: r.End - tolerance, Hi: r.End + tolerance}
	if r.IntronStarts != nil {
		starts = *r.IntronStarts
	}
	if r.IntronEnds != nil {
		ends = *r.IntronEnds
	}
	return starts, ends
}

// Supports reports whether a junction whose skipped intron is the 0-based
// half-open [start, end) supports r: both ends inside r's junction windows
// (see JunctionWindows), a non-empty skip, and the MustRemove/ExcludeWithin
// constraints when set. Both detection methods match through it.
func (r Region) Supports(start, end, tolerance int) bool {
	starts, ends := r.JunctionWindows(tolerance)
	if !starts.Contains(start) || !ends.Contains(end) || start >= end {
		return false
	}
	return r.constraintsAllow(start, end)
}

// constraintsAllow applies MustRemove and ExcludeWithin to the skipped
// bases [start, end-1] (0-based inclusive).
func (r Region) constraintsAllow(start, end int) bool {
	last := end - 1
	if m := r.MustRemove; m != nil && (start > m.Hi || last < m.Lo) {
		return false
	}
	if x := r.ExcludeWithin; x != nil && start >= x.Lo && last <= x.Hi {
		return false
	}
	return true
}

// QuerySpan returns the 0-based half-open reference span covering every
// junction r can match (canonical junction plus any explicit windows), for
// the indexed BAM query.
func (r Region) QuerySpan() (beg, end int) {
	beg, end = r.Start, r.End
	if r.IntronStarts != nil {
		beg = min(beg, r.IntronStarts.Lo)
	}
	if r.IntronEnds != nil {
		end = max(end, r.IntronEnds.Hi+1)
	}
	// Inclusion junctions: intron [Donor, Acceptor-1) in 0-based terms.
	for _, j := range r.Inclusion {
		beg = min(beg, j.Donor)
		end = max(end, j.Acceptor-1)
	}
	return beg, end
}

// Parse reads a BED file with columns:
//
//	chrom  start  end  name  gene  [call_read_threshold  [donor_window  acceptor_window  [must_remove  [exclude_within  [call_by  [options]]]]]]
//
// start/end are the skipped intron of the canonical skip junction (see
// Region). gene is expected in "GENE;TRANSCRIPT" form. call_read_threshold
// is optional; leave it empty or "." to omit it while still giving windows.
//
// donor_window and acceptor_window are optional and go together. Each is a
// 1-based inclusive "lo-hi" range, like a samtools region: donor_window
// bounds the last retained base before the skip, acceptor_window the first
// retained base after it. They let one row cover deletions whose breakpoints
// vary from case to case (e.g. CTNNB1 exon 3 deletions that reach into
// exons 2, 4 or 5); the canonical junction must lie inside them. The two
// windows may overlap.
//
// must_remove and exclude_within are optional 1-based inclusive "lo-hi"
// base ranges that further filter junctions accepted by the windows (so
// they need the windows; "." leaves one unset): the skipped sequence must
// include at least one base of must_remove, and must not lie entirely
// within exclude_within. The canonical junction must pass both.
//
// Giving "." for both windows leaves them unset, so a row without windows
// can still reach call_by, which is "total" (default; "." also means it)
// or "junction" - see Region.CallByJunction.
//
// options is an optional ";"-separated list of key=value settings ("."
// for none):
//
//	min_anchor=N      supporting reads need >= N aligned bases each side of the junction
//	max_mismatch=N    supporting reads need <= N mismatches (NM tag)
//	inclusion=D>A,... normal junctions of the skipped sequence, 1-based donor>acceptor
//
// See Region.MinAnchor, Region.MaxMismatch and Region.Inclusion.
//
// Blank lines and lines starting with '#' (comments) or "track"/"browser"
// (BED header lines) are skipped.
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

		if len(fields) >= 6 {
			if raw := strings.TrimSpace(fields[5]); raw != "" && raw != "." {
				threshold, err := strconv.Atoi(raw)
				if err != nil {
					return nil, fmt.Errorf("line %d: invalid call_read_threshold %q: %w", lineNo, fields[5], err)
				}
				region.ThresholdOverride = &threshold
			}
		}

		if len(fields) >= 7 {
			if err := parseWindows(&region, fields[6:]); err != nil {
				return nil, fmt.Errorf("line %d: %w", lineNo, err)
			}
		}

		if len(fields) >= 11 {
			switch raw := strings.TrimSpace(fields[10]); raw {
			case "", ".", "total":
			case "junction":
				region.CallByJunction = true
			default:
				return nil, fmt.Errorf("line %d: invalid call_by %q: want total or junction", lineNo, fields[10])
			}
		}

		if len(fields) >= 12 {
			if err := parseOptions(&region, fields[11]); err != nil {
				return nil, fmt.Errorf("line %d: %w", lineNo, err)
			}
		}
		if len(fields) > 12 {
			return nil, fmt.Errorf("line %d: expected at most 12 columns, got %d", lineNo, len(fields))
		}

		regions = append(regions, region)
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}

	return regions, nil
}

// parseWindows sets region's IntronStarts/IntronEnds from the
// donor_window and acceptor_window columns.
func parseWindows(region *Region, cols []string) error {
	if len(cols) < 2 {
		return fmt.Errorf("donor_window given without acceptor_window")
	}
	if isUnset(cols[0]) && isUnset(cols[1]) {
		for i, name := range constraintCols {
			if len(cols) > 2+i && !isUnset(cols[2+i]) {
				return fmt.Errorf("%s needs donor_window and acceptor_window", name)
			}
		}
		return nil
	}
	donorLo, donorHi, err := parseRange(cols[0])
	if err != nil {
		return fmt.Errorf("invalid donor_window %q: %w", cols[0], err)
	}
	accLo, accHi, err := parseRange(cols[1])
	if err != nil {
		return fmt.Errorf("invalid acceptor_window %q: %w", cols[1], err)
	}

	// 1-based donor d -> 0-based intron start d; 1-based acceptor a ->
	// 0-based exclusive intron end a-1.
	starts := Window{Lo: donorLo, Hi: donorHi}
	ends := Window{Lo: accLo - 1, Hi: accHi - 1}

	if !starts.Contains(region.Start) {
		return fmt.Errorf("donor_window %s does not contain the canonical donor %d", cols[0], region.Start)
	}
	if !ends.Contains(region.End) {
		return fmt.Errorf("acceptor_window %s does not contain the canonical acceptor %d", cols[1], region.End+1)
	}
	region.IntronStarts, region.IntronEnds = &starts, &ends

	// 1-based inclusive base range -> 0-based inclusive.
	for i, dst := range []**Window{&region.MustRemove, &region.ExcludeWithin} {
		if len(cols) <= 2+i {
			break
		}
		if isUnset(cols[2+i]) {
			continue
		}
		raw := strings.TrimSpace(cols[2+i])
		lo, hi, err := parseRange(raw)
		if err != nil {
			return fmt.Errorf("invalid %s %q: %w", constraintCols[i], raw, err)
		}
		*dst = &Window{Lo: lo - 1, Hi: hi - 1}
	}
	if !region.constraintsAllow(region.Start, region.End) {
		return fmt.Errorf("canonical junction %d>%d fails must_remove/exclude_within", region.Start, region.End+1)
	}
	return nil
}

// parseOptions sets region's read filter and inclusion junctions from the
// options column.
func parseOptions(region *Region, col string) error {
	if isUnset(col) {
		return nil
	}
	seen := make(map[string]bool)
	for _, item := range strings.Split(strings.TrimSpace(col), ";") {
		if strings.TrimSpace(item) == "" {
			continue
		}
		key, val, ok := strings.Cut(item, "=")
		key, val = strings.TrimSpace(key), strings.TrimSpace(val)
		if !ok || val == "" {
			return fmt.Errorf("invalid option %q: want key=value", item)
		}
		if seen[key] {
			return fmt.Errorf("option %s given twice", key)
		}
		seen[key] = true
		switch key {
		case "min_anchor", "max_mismatch":
			n, err := strconv.Atoi(val)
			if err != nil || n < 0 {
				return fmt.Errorf("invalid %s %q: want an integer >= 0", key, val)
			}
			if key == "min_anchor" {
				region.MinAnchor = n
			} else {
				region.MaxMismatch = &n
			}
		case "inclusion":
			for _, j := range strings.Split(val, ",") {
				d, a, ok := strings.Cut(strings.TrimSpace(j), ">")
				donor, err1 := strconv.Atoi(d)
				acceptor, err2 := strconv.Atoi(a)
				if !ok || err1 != nil || err2 != nil || donor < 1 || acceptor <= donor+1 {
					return fmt.Errorf("invalid inclusion junction %q: want donor>acceptor, 1-based, acceptor > donor+1", j)
				}
				region.Inclusion = append(region.Inclusion, InclusionJunction{Donor: donor, Acceptor: acceptor})
			}
		default:
			return fmt.Errorf("unknown option %q: want min_anchor, max_mismatch or inclusion", key)
		}
	}
	return nil
}

var constraintCols = [...]string{"must_remove", "exclude_within"}

// isUnset reports whether an optional BED column was left empty or ".".
func isUnset(col string) bool {
	col = strings.TrimSpace(col)
	return col == "" || col == "."
}

// parseRange parses a 1-based inclusive "lo-hi" range.
func parseRange(raw string) (lo, hi int, err error) {
	a, b, ok := strings.Cut(strings.TrimSpace(raw), "-")
	if !ok {
		return 0, 0, fmt.Errorf("expected lo-hi")
	}
	if lo, err = strconv.Atoi(a); err != nil {
		return 0, 0, err
	}
	if hi, err = strconv.Atoi(b); err != nil {
		return 0, 0, err
	}
	if lo < 1 || hi < lo {
		return 0, 0, fmt.Errorf("need 1 <= lo <= hi")
	}
	return lo, hi, nil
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
