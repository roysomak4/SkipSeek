package detect

import (
	"testing"

	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
)

func rec(name string, pos int, flags sam.Flags, ops ...sam.CigarOp) *sam.Record {
	return &sam.Record{Name: name, Pos: pos, Flags: flags, Cigar: sam.Cigar(ops)}
}

func TestMatchesNGap(t *testing.T) {
	// Canonical skip junction: intron [100, 200).
	region := bedio.Region{Start: 100, End: 200}

	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }

	tests := []struct {
		name      string
		rec       *sam.Record
		tolerance int
		want      bool
	}{
		{
			name: "read without an N op does not match",
			rec:  rec("r1", 90, 0, m(50)),
			want: false,
		},
		{
			name: "N op exactly on the skip junction matches",
			rec:  rec("r2", 90, 0, m(10), n(100), m(10)),
			want: true,
		},
		{
			name:      "N op a few bp off matches within tolerance",
			rec:       rec("r3", 92, 0, m(10), n(101), m(10)), // intron [102, 203)
			tolerance: 5,
			want:      true,
		},
		{
			name: "N op a few bp off does not match at zero tolerance",
			rec:  rec("r3b", 92, 0, m(10), n(101), m(10)),
			want: false,
		},
		{
			name: "huge spurious intron spanning the whole locus does not match",
			// Short anchor far upstream, intron [10, 1010) covers the region.
			rec:       rec("r4", 0, 0, m(10), n(1000), m(50)),
			tolerance: 5,
			want:      false,
		},
		{
			name: "normal splicing through the skipped exon does not match",
			// Introns [100,150) and [170,200): spans the junction, but no
			// single N op skips the exon.
			rec:       rec("r5", 90, 0, m(10), n(50), m(20), n(30), m(10)),
			tolerance: 5,
			want:      false,
		},
		{
			name:      "deletion across the junction does not match",
			rec:       rec("r6", 90, 0, m(10), sam.NewCigarOp(sam.CigarDeletion, 100), m(10)),
			tolerance: 5,
			want:      false,
		},
		{
			name: "insertions and soft clips do not shift the N op position",
			// Only the 10M consumes reference before the N, so the intron
			// still starts at 100. Counting the 5S/3I would push it to 108.
			rec: rec("r7", 90, 0,
				sam.NewCigarOp(sam.CigarSoftClipped, 5),
				m(10),
				sam.NewCigarOp(sam.CigarInsertion, 3),
				n(100),
				m(10),
			),
			want: true,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got := MatchesNGap(tt.rec, region, tt.tolerance)
			if got != tt.want {
				t.Errorf("MatchesNGap() = %v, want %v", got, tt.want)
			}
		})
	}
}

func TestMatchesNGapWindows(t *testing.T) {
	// Variable-breakpoint region: intron may start in [90, 110] and end in
	// [190, 250]. Tolerance is ignored.
	region := bedio.Region{
		Start: 100, End: 200,
		IntronStarts: &bedio.Window{Lo: 90, Hi: 110},
		IntronEnds:   &bedio.Window{Lo: 190, Hi: 250},
	}
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }

	if !MatchesNGap(rec("in", 85, 0, m(10), n(145), m(10)), region, 0) { // intron [95, 240)
		t.Error("junction inside both windows should match")
	}
	if MatchesNGap(rec("short", 85, 0, m(10), n(90), m(10)), region, 100) { // intron [95, 185)
		t.Error("junction ending before the acceptor window should not match, whatever the tolerance")
	}
}

func TestMatchesNGapConstraints(t *testing.T) {
	// Overlapping windows [50, 300]; the skip must remove 0-based base 150
	// and must not lie within [120, 180].
	region := bedio.Region{
		Start: 100, End: 200,
		IntronStarts:  &bedio.Window{Lo: 50, Hi: 300},
		IntronEnds:    &bedio.Window{Lo: 50, Hi: 300},
		MustRemove:    &bedio.Window{Lo: 150, Hi: 150},
		ExcludeWithin: &bedio.Window{Lo: 120, Hi: 180},
	}
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }

	// First N op [60, 100) misses base 150; the second, [110, 210), hits it.
	j, ok := nGapJunction(rec("second", 50, 0, m(10), n(40), m(10), n(100), m(10)), region, 0)
	if !ok || j.junction.Donor != 110 || j.junction.Acceptor != 211 || j.leftAnchor != 10 || j.rightAnchor != 10 {
		t.Errorf("nGapJunction = %+v, %v; want the second N op (110>211)", j, ok)
	}
	if MatchesNGap(rec("miss", 50, 0, m(10), n(40), m(10)), region, 0) { // [60, 100)
		t.Error("N op not removing must_remove base should not match")
	}
	if MatchesNGap(rec("inner", 120, 0, m(10), n(40), m(10)), region, 0) { // [130, 170)
		t.Error("N op confined to exclude_within should not match")
	}
}

func spanningRecord(name string, flags sam.Flags) *sam.Record {
	return rec(name, 90, flags,
		sam.NewCigarOp(sam.CigarMatch, 10),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	)
}

func TestTallyDedupCounting(t *testing.T) {
	region := bedio.Region{Start: 100, End: 200, Biomarker: "METex14", Gene: "MET", Threshold: 2}
	opts := Options{JunctionTolerance: 5}

	t.Run("distinct QNAMEs count independently", func(t *testing.T) {
		records := []*sam.Record{
			spanningRecord("q1", 0),
			spanningRecord("q2", 0),
			spanningRecord("q3", sam.Duplicate),
		}
		got := Tally(region, records, opts)
		if got.NonDedupReads != 3 {
			t.Errorf("NonDedupReads = %d, want 3", got.NonDedupReads)
		}
		if got.DedupReads != 2 {
			t.Errorf("DedupReads = %d, want 2", got.DedupReads)
		}
		if !got.Detected {
			t.Errorf("Detected = false, want true (dedup=2 >= threshold=2)")
		}
	})

	t.Run("same QNAME with one non-duplicate representative counts once as non-dup", func(t *testing.T) {
		records := []*sam.Record{
			spanningRecord("q1", sam.Duplicate),
			spanningRecord("q1", 0),
		}
		got := Tally(region, records, opts)
		if got.NonDedupReads != 1 {
			t.Errorf("NonDedupReads = %d, want 1 (deduped by QNAME)", got.NonDedupReads)
		}
		if got.DedupReads != 1 {
			t.Errorf("DedupReads = %d, want 1", got.DedupReads)
		}
	})

	t.Run("non-matching reads are not counted", func(t *testing.T) {
		records := []*sam.Record{
			rec("q1", 120, 0, sam.NewCigarOp(sam.CigarMatch, 50)),
		}
		got := Tally(region, records, opts)
		if got.NonDedupReads != 0 || got.DedupReads != 0 {
			t.Errorf("got %+v, want zero counts", got)
		}
		if got.Detected {
			t.Errorf("Detected = true, want false")
		}
	})

	t.Run("below threshold is not detected", func(t *testing.T) {
		strict := bedio.Region{Start: 100, End: 200, Threshold: 5}
		records := []*sam.Record{spanningRecord("q1", 0)}
		got := Tally(strict, records, opts)
		if got.Detected {
			t.Errorf("Detected = true, want false (dedup=1 < threshold=5)")
		}
	})
}

func TestTallyJunctions(t *testing.T) {
	// Canonical junction intron [100, 200): donor 100, acceptor 201 (1-based).
	region := bedio.Region{Chrom: "chr3", Start: 100, End: 200, Threshold: 1}
	opts := Options{JunctionTolerance: 5}

	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }

	records := []*sam.Record{
		rec("canon1", 90, 0, m(10), n(100), m(10)),
		rec("canon1", 95, 0, m(5), n(100), m(20)), // mate, same junction: one fragment
		rec("canon2", 90, sam.Duplicate, m(10), n(100), m(10)),
		rec("canon3", 90, 0, m(10), n(100), m(10)),
		rec("variant", 92, 0, m(10), n(101), m(10)), // intron [102, 203)
	}
	got := Tally(region, records, opts)

	want := []JunctionCount{
		{Junction: Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}, Canonical: true, NonDedupReads: 3, DedupReads: 2},
		{Junction: Junction{Chrom: "chr3", Donor: 102, Acceptor: 204}, Canonical: false, NonDedupReads: 1, DedupReads: 1},
	}
	if len(got.Junctions) != len(want) {
		t.Fatalf("Junctions = %+v, want %+v", got.Junctions, want)
	}
	for i := range want {
		if got.Junctions[i] != want[i] {
			t.Errorf("Junctions[%d] = %+v, want %+v", i, got.Junctions[i], want[i])
		}
	}

	sumNon, sumDedup := 0, 0
	for _, jc := range got.Junctions {
		sumNon += jc.NonDedupReads
		sumDedup += jc.DedupReads
	}
	if sumNon != got.NonDedupReads || sumDedup != got.DedupReads {
		t.Errorf("junction counts %d/%d don't sum to totals %d/%d", sumNon, sumDedup, got.NonDedupReads, got.DedupReads)
	}
}

func TestTallyNoMatchesHasEmptyJunctions(t *testing.T) {
	got := Tally(bedio.Region{Start: 100, End: 200}, nil, Options{})
	if got.Junctions == nil || len(got.Junctions) != 0 {
		t.Errorf("Junctions = %#v, want empty non-nil slice", got.Junctions)
	}
}

func TestTallyCallByJunction(t *testing.T) {
	// Windows accept intron starts in [90, 110] and ends in [190, 210]:
	// three reads on one junction, one read each on two others.
	region := bedio.Region{
		Chrom: "chr3", Start: 100, End: 200, Threshold: 3,
		IntronStarts: &bedio.Window{Lo: 90, Hi: 110},
		IntronEnds:   &bedio.Window{Lo: 190, Hi: 210},
	}
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }
	records := []*sam.Record{
		rec("a", 90, 0, m(10), n(100), m(10)), // [100, 200)
		rec("b", 90, 0, m(10), n(100), m(10)),
		rec("c", 90, 0, m(10), n(100), m(10)),
		rec("d", 90, 0, m(5), n(100), m(10)),  // [95, 195)
		rec("e", 90, 0, m(15), n(100), m(10)), // [105, 205)
	}

	total := Tally(region, records, Options{})
	if total.CallByJunction || total.CallReads != 5 || !total.Detected {
		t.Errorf("total basis: CallByJunction=%v CallReads=%d Detected=%v, want false/5/true",
			total.CallByJunction, total.CallReads, total.Detected)
	}

	region.CallByJunction = true
	got := Tally(region, records, Options{})
	if got.DedupReads != 5 || got.CallReads != 3 || !got.Detected {
		t.Errorf("junction basis at threshold 3: DedupReads=%d CallReads=%d Detected=%v, want 5/3/true",
			got.DedupReads, got.CallReads, got.Detected)
	}

	region.Threshold = 4 // total (5) would pass; strongest junction (3) does not
	if got := Tally(region, records, Options{}); got.Detected {
		t.Errorf("junction basis at threshold 4: Detected = true, want false (strongest junction has 3)")
	}
}

func TestTallyReads(t *testing.T) {
	region := bedio.Region{Chrom: "chr3", Start: 100, End: 200, Threshold: 5}
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }
	records := []*sam.Record{
		rec("r1", 90, 0, m(10), n(100), m(10)),
		rec("r1", 95, sam.Duplicate, m(5), n(100), m(20)),
		rec("other", 90, 0, m(50)), // does not match: not listed
	}
	got := Tally(region, records, Options{JunctionTolerance: 5})

	if len(got.Reads) != 2 {
		t.Fatalf("Reads = %+v, want the 2 matching records", got.Reads)
	}
	r := got.Reads[0]
	want := Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}
	if r.Name != "r1" || r.Pos != 91 || r.Cigar != "10M100N10M" || r.Method != MethodNGap || r.Junction != want || r.Duplicate() {
		t.Errorf("Reads[0] = %+v", r)
	}
	if !got.Reads[1].Duplicate() {
		t.Errorf("Reads[1].Duplicate() = false, want true")
	}

	// One supporting read below threshold 5: not detected, but flagged.
	if got.Detected || !got.NeedsReview() {
		t.Errorf("Detected=%v NeedsReview=%v, want false/true", got.Detected, got.NeedsReview())
	}
	if none := Tally(region, records[2:], Options{}); none.NeedsReview() {
		t.Errorf("NeedsReview() = true with no supporting reads")
	}
	region.Threshold = 1
	if called := Tally(region, records, Options{}); !called.Detected || called.NeedsReview() {
		t.Errorf("called region: Detected=%v NeedsReview=%v, want true/false", called.Detected, called.NeedsReview())
	}
}

func TestAnchor(t *testing.T) {
	op := sam.NewCigarOp
	c := sam.Cigar{op(sam.CigarSoftClipped, 9), op(sam.CigarMatch, 4), op(sam.CigarSkipped, 3226),
		op(sam.CigarMatch, 100), op(sam.CigarInsertion, 2), op(sam.CigarMatch, 30), op(sam.CigarDeletion, 1), op(sam.CigarMatch, 10)}
	if got := anchor(c[:2], true); got != 4 {
		t.Errorf("left anchor = %d, want 4 (soft clip does not count)", got)
	}
	if got := anchor(c[3:], false); got != 130 {
		t.Errorf("right anchor = %d, want 130 (insertion skipped, stops at the deletion)", got)
	}
}

func TestTallierReadFilterAndInclusion(t *testing.T) {
	// Skip intron [100, 300); inclusion junctions 100>151 and 200>301
	// (1-based), i.e. introns [100, 150) and [200, 300).
	three := 3
	region := bedio.Region{
		Chrom: "chr7", Start: 100, End: 300, Threshold: 2,
		MinAnchor: 10, MaxMismatch: &three,
		Inclusion: []bedio.InclusionJunction{{Donor: 100, Acceptor: 151}, {Donor: 200, Acceptor: 301}},
	}
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	n := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSkipped, n) }
	s := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarSoftClipped, n) }
	withNM := func(r *sam.Record, nm int) *sam.Record {
		aux, err := sam.NewAux(sam.NewTag("NM"), uint8(nm))
		if err != nil {
			t.Fatal(err)
		}
		r.AuxFields = append(r.AuxFields, aux)
		return r
	}
	records := []*sam.Record{
		withNM(rec("good", 80, 0, m(20), n(200), m(30)), 0),
		withNM(rec("artifact", 96, 0, s(9), m(4), n(200), m(140)), 0), // 4 bp anchor
		withNM(rec("noisy", 80, 0, m(20), n(200), m(30)), 6),          // too many mismatches
		rec("nonm", 85, 0, m(15), n(200), m(30)),                      // no NM: passes
		withNM(rec("dupgood", 80, sam.Duplicate, m(20), n(200), m(30)), 0),
		rec("inc1", 80, 0, m(20), n(50), m(30)),                  // 100>151
		rec("inc1", 140, 0, m(10), n(0+50), m(5)),                // mate, other junction shape: ignored
		rec("inc2", 170, 0, m(30), n(100), m(20)),                // 200>301
		rec("inc2dup", 170, sam.Duplicate, m(30), n(100), m(20)), // duplicate: not counted
		rec("inc3", 170, 0, m(30), n(100), m(20)),
	}
	got := Tally(region, records, Options{})

	if got.DedupReads != 4 || got.PassReads != 2 || !got.Filtered {
		t.Errorf("DedupReads=%d PassReads=%d Filtered=%v, want 4/2/true", got.DedupReads, got.PassReads, got.Filtered)
	}
	if got.CallReads != 2 || !got.Detected {
		t.Errorf("CallReads=%d Detected=%v, want the 2 passing reads to make the call", got.CallReads, got.Detected)
	}
	if len(got.Junctions) != 1 || got.Junctions[0].PassReads != 2 {
		t.Errorf("Junctions = %+v, want one with PassReads 2", got.Junctions)
	}
	if len(got.Inclusion) != 2 || got.Inclusion[0].DedupReads != 1 || got.Inclusion[1].DedupReads != 2 {
		t.Errorf("Inclusion = %+v, want 1 and 2 dedup reads", got.Inclusion)
	}
	if inc, ok := got.InclusionReads(); !ok || inc != 1.5 {
		t.Errorf("InclusionReads = %v, %v; want 1.5", inc, ok)
	}
	if pct, ok := got.SkipPercent(); !ok || pct < 57.14 || pct > 57.15 { // 2 / (2 + 1.5)
		t.Errorf("SkipPercent = %v, %v; want 57.14", pct, ok)
	}
	pass := map[string]bool{}
	for _, rd := range got.Reads {
		pass[rd.Name] = rd.Pass
	}
	if !pass["good"] || pass["artifact"] || pass["noisy"] || !pass["nonm"] {
		t.Errorf("per-read pass = %v", pass)
	}

	// Only failing reads: not detected and, since none pass, not flagged
	// for review either.
	region.Threshold = 1
	if r := Tally(region, []*sam.Record{records[1], records[2]}, Options{}); r.Detected || r.NeedsReview() || r.DedupReads != 2 {
		t.Errorf("failing reads only: Detected=%v NeedsReview=%v DedupReads=%d", r.Detected, r.NeedsReview(), r.DedupReads)
	}
}

func TestSkipPercentUnavailable(t *testing.T) {
	if _, ok := (RegionResult{DedupReads: 3}).SkipPercent(); ok {
		t.Error("SkipPercent without inclusion junctions should be unavailable")
	}
	r := RegionResult{Inclusion: []InclusionCount{{DedupReads: 0}}}
	if _, ok := r.SkipPercent(); ok {
		t.Error("SkipPercent with no reads either side should be unavailable")
	}
	r.DedupReads = 4 // unfiltered: all dedup reads count as skip reads
	if pct, ok := r.SkipPercent(); !ok || pct != 100 {
		t.Errorf("SkipPercent = %v, %v; want 100", pct, ok)
	}
}
