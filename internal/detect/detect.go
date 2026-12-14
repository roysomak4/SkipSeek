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

	// CallByJunction says Detected was decided on the strongest single
	// junction's dedup reads rather than DedupReads (see
	// bedio.Region.CallByJunction); CallReads is the support it was
	// decided on.
	CallByJunction bool
	CallReads      int

	// Junctions breaks the read support down by the exact junction each
	// read used, sorted by SortJunctions. Its counts sum to NonDedupReads
	// and DedupReads.
	Junctions []JunctionCount

	// Reads lists every alignment record that supported a junction, so a
	// reviewer can find them in a genome browser. Unordered; writers sort.
	Reads []SupportRead
}

// SupportRead is one alignment record that supported a skip junction.
type SupportRead struct {
	Name string

	// Junction is the junction the read's QNAME group was counted under
	// (the one its first matching record used), so reads tie back to
	// RegionResult.Junctions.
	Junction Junction

	// Chrom, Pos (1-based leftmost reference base), Flags, MapQ and Cigar
	// describe the record as it sits in the BAM.
	Chrom string
	Pos   int
	Flags sam.Flags
	MapQ  byte
	Cigar string

	// Method is the detection method that matched it: MethodNGap or
	// MethodSplitRead.
	Method string
}

// Duplicate reports whether the record is FLAG 0x400 duplicate-marked.
func (r SupportRead) Duplicate() bool { return r.Flags&sam.Duplicate != 0 }

// Detection method names reported in SupportRead.Method.
const (
	MethodNGap      = "ngap"
	MethodSplitRead = "splitread"
)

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

// Call sets r.CallReads and r.Detected from r's counts: the strongest
// junction's dedup reads when r.CallByJunction, else r.DedupReads,
// compared with r.Threshold.
func (r *RegionResult) Call() {
	r.CallReads = r.DedupReads
	if r.CallByJunction {
		r.CallReads = 0
		for _, jc := range r.Junctions {
			r.CallReads = max(r.CallReads, jc.DedupReads)
		}
	}
	r.Detected = r.CallReads >= r.Threshold
}

// NeedsReview reports whether r is not called but has at least one
// supporting dedup read: a sub-threshold signal a reviewer should look at
// rather than have silently dropped.
func (r RegionResult) NeedsReview() bool {
	return !r.Detected && r.DedupReads > 0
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
// starts and ends within region's junction windows and passes its
// must_remove/exclude_within constraints (see bedio.Region.Supports).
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
	pos := rec.Pos
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped && region.Supports(pos, pos+co.Len(), tolerance) {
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
// which junction it used, and which method matched.
func match(rec *sam.Record, region bedio.Region, opts Options) (Junction, string, bool) {
	if j, ok := nGapJunction(rec, region, opts.JunctionTolerance); ok {
		return j, MethodNGap, true
	}
	j, ok := splitReadJunction(rec, region, opts.JunctionTolerance)
	return j, MethodSplitRead, ok
}

// Tally scans records (already filtered by bamscan to primary, mapped,
// MAPQ-passing alignments) and produces the read-support counts and
// detected call for region. It is a Tallier fed every record; use a
// Tallier directly to count records as they stream in.
func Tally(region bedio.Region, records []*sam.Record, opts Options) RegionResult {
	t := NewTallier(region, opts)
	for _, rec := range records {
		t.Add(rec)
	}
	return t.Result()
}

// Tallier counts one region's junction support record by record, keeping
// only what it needs from each matching record, so a region's records
// never have to be held in memory together.
//
// Matching reads are deduped by QNAME before counting so a read that
// happens to match via more than one method, or whose mate also
// independently spans the junction, isn't double-counted. A QNAME group
// counts toward DedupReads if at least one of its matching records isn't
// FLAG 0x400-marked - i.e. the group has a non-duplicate representative.
//
// Each QNAME group is attributed to the junction its first matching record
// used (mates of a real skip read carry the same junction), so the
// per-junction counts sum to the totals.
type Tallier struct {
	region bedio.Region
	opts   Options
	seen   map[string]*readState
	reads  []SupportRead
}

// readState is what a Tallier tracks per QNAME.
type readState struct {
	junction Junction
	nonDup   bool
}

// NewTallier returns an empty Tallier for region.
func NewTallier(region bedio.Region, opts Options) *Tallier {
	return &Tallier{region: region, opts: opts, seen: make(map[string]*readState)}
}

// Add counts rec if it supports the region's junction. rec is not retained.
func (t *Tallier) Add(rec *sam.Record) {
	j, method, ok := match(rec, t.region, t.opts)
	if !ok {
		return
	}
	st, ok := t.seen[rec.Name]
	if !ok {
		st = &readState{junction: j}
		t.seen[rec.Name] = st
	}
	if rec.Flags&sam.Duplicate == 0 {
		st.nonDup = true
	}
	t.reads = append(t.reads, SupportRead{
		Name:     rec.Name,
		Junction: st.junction,
		Chrom:    refName(rec),
		Pos:      rec.Pos + 1,
		Flags:    rec.Flags,
		MapQ:     rec.MapQ,
		Cigar:    rec.Cigar.String(),
		Method:   method,
	})
}

// Result returns the counts and call for every record added so far.
func (t *Tallier) Result() RegionResult {
	region := t.region
	result := RegionResult{
		Biomarker:  region.Biomarker,
		Gene:       region.Gene,
		Transcript: region.Transcript,
		Threshold:  region.Threshold,

		CallByJunction: region.CallByJunction,
		Reads:          t.reads,
	}
	canonical := canonicalJunction(region)
	byJunction := make(map[Junction]*JunctionCount)
	for _, st := range t.seen {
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
	result.Junctions = make([]JunctionCount, 0, len(byJunction))
	for _, jc := range byJunction {
		result.Junctions = append(result.Junctions, *jc)
	}
	SortJunctions(result.Junctions)
	result.Call()

	return result
}

// refName is rec's reference name as the BAM spells it, or "*" if unset.
func refName(rec *sam.Record) string {
	if rec.Ref == nil {
		return "*"
	}
	return rec.Ref.Name()
}
