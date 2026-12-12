// Package detect is pure logic over already-parsed alignment records: given
// a Region and the primary alignment records bamscan fetched for it, decide
// which reads support the exon-skip junction and tally read support. It does
// no I/O, which keeps it easy to unit test with synthetic sam.Records.
package detect

import (
	"sort"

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

	// Junctions breaks the read support down by the exact junction each
	// read used, sorted by SortJunctions. Its counts sum to NonDedupReads
	// and DedupReads.
	Junctions []JunctionCount
}

// Junction is an observed skip junction. Donor is the 1-based last
// retained base before the skipped sequence, Acceptor the 1-based first
// retained base after it. Chrom is the region's chromosome name as written
// in the BED.
type Junction struct {
	Chrom    string
	Donor    int
	Acceptor int
}

// JunctionCount is the read support for one observed junction.
type JunctionCount struct {
	Junction

	// Canonical reports whether the junction is exactly the BED row's
	// canonical skip junction, as opposed to a nearby variant accepted by
	// the junction tolerance or by explicit donor/acceptor windows.
	Canonical bool

	NonDedupReads int
	DedupReads    int
}

// SortJunctions orders junctions by dedup read support, then non-dedup
// support (both descending), then position, so the strongest junction
// comes first and output is deterministic.
func SortJunctions(js []JunctionCount) {
	sort.Slice(js, func(i, j int) bool {
		a, b := js[i], js[j]
		if a.DedupReads != b.DedupReads {
			return a.DedupReads > b.DedupReads
		}
		if a.NonDedupReads != b.NonDedupReads {
			return a.NonDedupReads > b.NonDedupReads
		}
		if a.Donor != b.Donor {
			return a.Donor < b.Donor
		}
		return a.Acceptor < b.Acceptor
	})
}

// canonicalJunction returns region's canonical skip junction.
func canonicalJunction(region bedio.Region) Junction {
	return Junction{Chrom: region.Chrom, Donor: region.Start, Acceptor: region.End + 1}
}

// junctionFromIntron converts a 0-based half-open intron [start, end) to a
// Junction: the donor's 1-based position equals start, and the acceptor's
// 1-based position is end + 1.
func junctionFromIntron(chrom string, start, end int) Junction {
	return Junction{Chrom: chrom, Donor: start, Acceptor: end + 1}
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
	_, ok := nGapJunction(rec, region, tolerance)
	return ok
}

// nGapJunction is MatchesNGap, also returning the matched junction.
func nGapJunction(rec *sam.Record, region bedio.Region, tolerance int) (Junction, bool) {
	starts, ends := region.JunctionWindows(tolerance)
	pos := rec.Pos
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped && starts.Contains(pos) && ends.Contains(pos+co.Len()) {
			return junctionFromIntron(region.Chrom, pos, pos+co.Len()), true
		}
		if co.Type().Consumes().Reference > 0 {
			pos += co.Len()
		}
	}
	return Junction{}, false
}

// match reports whether rec supports region's junction under either
// detection method - CIGAR N-gap (primary) or SA-tag split-read (fallback) -
// and which junction it used.
func match(rec *sam.Record, region bedio.Region, opts Options) (Junction, bool) {
	if j, ok := nGapJunction(rec, region, opts.JunctionTolerance); ok {
		return j, true
	}
	return splitReadJunction(rec, region, opts.JunctionTolerance)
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
//
// Each QNAME group is attributed to the junction its first matching record
// used (mates of a real skip read carry the same junction), so the
// per-junction counts sum to the totals.
func Tally(region bedio.Region, records []*sam.Record, opts Options) RegionResult {
	type readState struct {
		junction Junction
		nonDup   bool
	}
	seen := make(map[string]*readState)

	for _, rec := range records {
		j, ok := match(rec, region, opts)
		if !ok {
			continue
		}
		st, ok := seen[rec.Name]
		if !ok {
			st = &readState{junction: j}
			seen[rec.Name] = st
		}
		if rec.Flags&sam.Duplicate == 0 {
			st.nonDup = true
		}
	}

	result := RegionResult{
		Biomarker:  region.Biomarker,
		Gene:       region.Gene,
		Transcript: region.Transcript,
		Threshold:  region.Threshold,
	}
	canonical := canonicalJunction(region)
	byJunction := make(map[Junction]*JunctionCount)
	for _, st := range seen {
		jc, ok := byJunction[st.junction]
		if !ok {
			jc = &JunctionCount{Junction: st.junction, Canonical: st.junction == canonical}
			byJunction[st.junction] = jc
		}
		jc.NonDedupReads++
		result.NonDedupReads++
		if st.nonDup {
			jc.DedupReads++
			result.DedupReads++
		}
	}
	result.Detected = result.DedupReads >= region.Threshold

	result.Junctions = make([]JunctionCount, 0, len(byJunction))
	for _, jc := range byJunction {
		result.Junctions = append(result.Junctions, *jc)
	}
	SortJunctions(result.Junctions)

	return result
}
