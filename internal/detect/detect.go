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

	// Filtered says the region has a read-quality rule
	// (bedio.Region.HasReadFilter); PassReads is then the dedup reads with
	// a record passing it, and the call is made on passing reads.
	Filtered  bool
	PassReads int

	// Inclusion is the dedup read support of each of the region's
	// inclusion junctions (bedio.Region.Inclusion), in BED order.
	Inclusion []InclusionCount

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

	// LeftAnchor and RightAnchor are the aligned bases on each side of the
	// junction, Mismatches the record's NM (-1 if absent), and Pass whether
	// they pass the region's read-quality rule (always true without one).
	LeftAnchor, RightAnchor int
	Mismatches              int
	Pass                    bool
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

	// PassReads is the dedup reads passing the region's read-quality rule
	// (see RegionResult.Filtered).
	PassReads int
}

// InclusionCount is the dedup read support of one inclusion junction.
type InclusionCount struct {
	bedio.InclusionJunction
	DedupReads int
}

// SkipReads is the skip read support calls and the skip fraction use: the
// passing reads when r is Filtered, else all dedup reads.
func (r RegionResult) SkipReads() int {
	if r.Filtered {
		return r.PassReads
	}
	return r.DedupReads
}

// InclusionReads is the mean dedup support of r's inclusion junctions; ok
// is false when r has none.
func (r RegionResult) InclusionReads() (mean float64, ok bool) {
	if len(r.Inclusion) == 0 {
		return 0, false
	}
	sum := 0
	for _, ic := range r.Inclusion {
		sum += ic.DedupReads
	}
	return float64(sum) / float64(len(r.Inclusion)), true
}

// SkipPercent is the skipped isoform's share of the gene's transcripts
// across the event, 100 * skip / (skip + inclusion), where skip is
// SkipReads and inclusion is InclusionReads. ok is false when r has no
// inclusion junctions or no reads on either side.
func (r RegionResult) SkipPercent() (pct float64, ok bool) {
	inc, ok := r.InclusionReads()
	skip := float64(r.SkipReads())
	if !ok || skip+inc == 0 {
		return 0, false
	}
	return 100 * skip / (skip + inc), true
}

// Call sets r.CallReads and r.Detected from r's counts: the strongest
// junction's reads when r.CallByJunction, else the total, compared with
// r.Threshold. Reads are passing reads when r.Filtered, else dedup reads
// (see SkipReads).
func (r *RegionResult) Call() {
	r.CallReads = r.SkipReads()
	if r.CallByJunction {
		r.CallReads = 0
		for _, jc := range r.Junctions {
			n := jc.DedupReads
			if r.Filtered {
				n = jc.PassReads
			}
			r.CallReads = max(r.CallReads, n)
		}
	}
	r.Detected = r.CallReads >= r.Threshold
}

// NeedsReview reports whether r is not called but has at least one read of
// the kind it is called on (SkipReads): a sub-threshold signal a reviewer
// should look at rather than have silently dropped. Reads failing a
// read-quality rule don't raise it; they stay listed in the reads report.
func (r RegionResult) NeedsReview() bool {
	return !r.Detected && r.SkipReads() > 0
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

// matchInfo describes how a record supports a region: the junction, the
// method that found it, and the read-quality measures (see SupportRead).
type matchInfo struct {
	junction                Junction
	method                  string
	leftAnchor, rightAnchor int
	mismatches              int
}

// nGapJunction is MatchesNGap, also returning the match.
func nGapJunction(rec *sam.Record, region bedio.Region, tolerance int) (matchInfo, bool) {
	pos := rec.Pos
	for i, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped && region.Supports(pos, pos+co.Len(), tolerance) {
			return matchInfo{
				junction:    junctionFromIntron(region.Chrom, pos, pos+co.Len()),
				method:      MethodNGap,
				leftAnchor:  anchor(rec.Cigar[:i], true),
				rightAnchor: anchor(rec.Cigar[i+1:], false),
				mismatches:  mismatches(rec),
			}, true
		}
		if co.Type().Consumes().Reference > 0 {
			pos += co.Len()
		}
	}
	return matchInfo{}, false
}

// anchor counts the aligned (M, =, X) bases next to a junction: walking
// ops outward from it (from the end of ops when backward), skipping
// insertions, until a deletion, another skip, a clip or the end of the
// read. Soft-clipped bases never count: they did not align.
func anchor(ops sam.Cigar, backward bool) int {
	n := 0
	for k := range ops {
		co := ops[k]
		if backward {
			co = ops[len(ops)-1-k]
		}
		switch co.Type() {
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch:
			n += co.Len()
		case sam.CigarInsertion:
		default:
			return n
		}
	}
	return n
}

var nmTag = sam.NewTag("NM")

// mismatches returns rec's NM tag value, or -1 if it has none.
func mismatches(rec *sam.Record) int {
	aux, ok := rec.Tag(nmTag[:])
	if !ok {
		return -1
	}
	switch v := aux.Value().(type) {
	case int8:
		return int(v)
	case uint8:
		return int(v)
	case int16:
		return int(v)
	case uint16:
		return int(v)
	case int32:
		return int(v)
	case uint32:
		return int(v)
	}
	return -1
}

// match reports whether rec supports region's junction under either
// detection method - CIGAR N-gap (primary) or SA-tag split-read (fallback) -
// which junction it used, and which method matched.
func match(rec *sam.Record, region bedio.Region, opts Options) (matchInfo, bool) {
	if m, ok := nGapJunction(rec, region, opts.JunctionTolerance); ok {
		return m, true
	}
	return splitReadJunction(rec, region, opts.JunctionTolerance)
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

	// inclusion[i] maps QNAME -> has a non-duplicate record, for
	// region.Inclusion[i].
	inclusion []map[string]bool
}

// readState is what a Tallier tracks per QNAME.
type readState struct {
	junction Junction
	nonDup   bool
	pass     bool // some matching record passes the read-quality rule
}

// NewTallier returns an empty Tallier for region.
func NewTallier(region bedio.Region, opts Options) *Tallier {
	t := &Tallier{region: region, opts: opts, seen: make(map[string]*readState)}
	for range region.Inclusion {
		t.inclusion = append(t.inclusion, make(map[string]bool))
	}
	return t
}

// Add counts rec if it supports the region's junction or one of its
// inclusion junctions. rec is not retained.
func (t *Tallier) Add(rec *sam.Record) {
	t.addInclusion(rec)

	m, ok := match(rec, t.region, t.opts)
	if !ok {
		return
	}
	st, ok := t.seen[rec.Name]
	if !ok {
		st = &readState{junction: m.junction}
		t.seen[rec.Name] = st
	}
	if rec.Flags&sam.Duplicate == 0 {
		st.nonDup = true
	}
	pass := t.region.PassesReadFilter(m.leftAnchor, m.rightAnchor, m.mismatches)
	st.pass = st.pass || pass
	t.reads = append(t.reads, SupportRead{
		Name:        rec.Name,
		Junction:    st.junction,
		Chrom:       refName(rec),
		Pos:         rec.Pos + 1,
		Flags:       rec.Flags,
		MapQ:        rec.MapQ,
		Cigar:       rec.Cigar.String(),
		Method:      m.method,
		LeftAnchor:  m.leftAnchor,
		RightAnchor: m.rightAnchor,
		Mismatches:  m.mismatches,
		Pass:        pass,
	})
}

// addInclusion records rec against every inclusion junction one of its N
// ops lands on exactly: normal splicing is precise, so no tolerance.
func (t *Tallier) addInclusion(rec *sam.Record) {
	if len(t.inclusion) == 0 {
		return
	}
	pos := rec.Pos
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSkipped {
			// 0-based intron [pos, pos+len) = 1-based donor pos, acceptor pos+len+1.
			for i, j := range t.region.Inclusion {
				if j.Donor == pos && j.Acceptor == pos+co.Len()+1 {
					t.inclusion[i][rec.Name] = t.inclusion[i][rec.Name] || rec.Flags&sam.Duplicate == 0
				}
			}
		}
		if co.Type().Consumes().Reference > 0 {
			pos += co.Len()
		}
	}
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
		Filtered:       region.HasReadFilter(),
	}
	for i, j := range region.Inclusion {
		ic := InclusionCount{InclusionJunction: j}
		for _, nonDup := range t.inclusion[i] {
			if nonDup {
				ic.DedupReads++
			}
		}
		result.Inclusion = append(result.Inclusion, ic)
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
			if st.pass && result.Filtered {
				jc.PassReads++
				result.PassReads++
			}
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
