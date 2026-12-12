// Package detect is pure logic over already-parsed alignment records: given
// a Region and the primary alignment records bamscan fetched for it, decide
// which reads support the exon-skip junction and tally read support. It does
// no I/O, which keeps it easy to unit test with synthetic sam.Records.
package detect

import (
	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
)

// RegionResult is one row of the final report: read support and the
// detected call for a single (aggregated) biomarker region.
type RegionResult struct {
	Biomarker     string
	Gene          string
	Transcript    string
	NonDedupReads int
	DedupReads    int
	Detected      bool

	// Threshold is the resolved call_read_threshold used to compute
	// Detected. Carried through so report.Aggregate can recompute a
	// merged Detected call after summing counts across multiple BED rows
	// that share a Biomarker.
	Threshold int
}

// Options tunes junction matching for both detection methods.
type Options struct {
	// JunctionTolerance is how many bp an observed junction's intron start
	// or end may differ from a region's canonical junction and still count.
	// It is not applied to regions with explicit donor/acceptor windows.
	JunctionTolerance int
}

// MatchesNGap reports whether rec supports region's skip junction via the
// primary CIGAR N-gap method: rec must contain a single N op whose intron
// starts and ends within region's junction windows (see
// bedio.Region.JunctionWindows).
//
// Requiring both ends of one N op to land on the junction - rather than
// the read merely spanning it - rejects reads that STAR aligns with a short
// anchor and a huge spurious intron reaching across the whole locus, and
// reads that span the region through normal splicing of the skipped exon.
// N op positions are tracked over reference-consuming ops only, so
// insertions and soft clips never shift them.
func MatchesNGap(rec *sam.Record, region bedio.Region, tolerance int) bool {
	starts, ends := region.JunctionWindows(tolerance)
	pos := rec.Pos
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped && starts.Contains(pos) && ends.Contains(pos+co.Len()) {
			return true
		}
		if co.Type().Consumes().Reference > 0 {
			pos += co.Len()
		}
	}
	return false
}

// matches reports whether rec supports region's junction under either
// detection method: CIGAR N-gap (primary) or SA-tag split-read (fallback).
func matches(rec *sam.Record, region bedio.Region, opts Options) bool {
	if MatchesNGap(rec, region, opts.JunctionTolerance) {
		return true
	}
	return MatchesSplitRead(rec, region, opts.JunctionTolerance)
}

// Tally scans records (already filtered by bamscan to primary, mapped,
// MAPQ-passing alignments) and produces the read-support counts and
// detected call for region.
//
// Matching reads are deduped by QNAME before counting so
// a read that happens to match via more than one method, or whose mate also
// independently spans the junction, isn't double-counted. A QNAME group
// counts toward DedupReads if at least one of its matching records isn't
// FLAG 0x400-marked - i.e. the group has a non-duplicate representative.
func Tally(region bedio.Region, records []*sam.Record, opts Options) RegionResult {
	type readState struct {
		matched bool
		nonDup  bool
	}
	seen := make(map[string]readState)

	for _, rec := range records {
		if !matches(rec, region, opts) {
			continue
		}
		st := seen[rec.Name]
		st.matched = true
		if rec.Flags&sam.Duplicate == 0 {
			st.nonDup = true
		}
		seen[rec.Name] = st
	}

	result := RegionResult{
		Biomarker:  region.Biomarker,
		Gene:       region.Gene,
		Transcript: region.Transcript,
		Threshold:  region.Threshold,
	}
	for _, st := range seen {
		if !st.matched {
			continue
		}
		result.NonDedupReads++
		if st.nonDup {
			result.DedupReads++
		}
	}
	result.Detected = result.DedupReads >= region.Threshold

	return result
}
