// Package detect is pure logic over already-parsed alignment records: given
// a Region and the primary alignment records bamscan fetched for it, decide
// which reads support the exon-skip junction and tally read support. It does
// no I/O, which keeps it easy to unit test with synthetic sam.Records.
package detect

import (
	"math"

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

// Options tunes the matching thresholds of the two detection methods.
type Options struct {
	// MinNGapFraction is the minimum fraction of (Region.End-Region.Start)
	// a single CIGAR N op must span for a spanning read to count via the
	// N-gap method. A value <= 0 disables the refinement, falling back to
	// span containment alone.
	MinNGapFraction float64

	// SplitReadTolerance is how many bp a segment boundary may fall short
	// of region.Start/region.End and still count as "at-or-before"/
	// "at-or-after" for the SA-tag split-read fallback method.
	SplitReadTolerance int
}

// MatchesNGap reports whether rec is an on-target, junction-spanning read
// for region via the primary CIGAR N-gap method.
//
// rec.Start()/rec.End() already reflect only reference-consuming CIGAR ops
// (github.com/biogo/hts computes this correctly), so insertions and soft
// clips never inflate a read's reference span.
func MatchesNGap(rec *sam.Record, region bedio.Region, minNGapFraction float64) bool {
	if rec.Start() > region.Start || rec.End() < region.End {
		return false
	}
	if minNGapFraction <= 0 {
		return true
	}

	required := int(math.Ceil(minNGapFraction * float64(region.End-region.Start)))
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped && co.Len() >= required {
			return true
		}
	}
	return false
}

// matches reports whether rec supports region's junction under either
// detection method: CIGAR N-gap (primary) or SA-tag split-read (fallback).
func matches(rec *sam.Record, region bedio.Region, opts Options) bool {
	if MatchesNGap(rec, region, opts.MinNGapFraction) {
		return true
	}
	return MatchesSplitRead(rec, region, opts.SplitReadTolerance)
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
