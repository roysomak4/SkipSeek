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
