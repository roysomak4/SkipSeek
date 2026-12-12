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
	region := bedio.Region{Start: 100, End: 200} // span 100

	tests := []struct {
		name        string
		rec         *sam.Record
		minNGapFrac float64
		want        bool
	}{
		{
			name: "read fully inside region does not match",
			// 120-170, never reaches region.Start (100) from at-or-before.
			rec:         rec("r1", 120, 0, sam.NewCigarOp(sam.CigarMatch, 50)),
			minNGapFrac: 0.9,
			want:        false,
		},
		{
			name: "clean N-gap spanning the region matches",
			// 90-110 (M), 110-200 (N, len 90), 200-210 (M) => spans [90,210).
			rec: rec("r2", 90, 0,
				sam.NewCigarOp(sam.CigarMatch, 20),
				sam.NewCigarOp(sam.CigarSkipped, 90),
				sam.NewCigarOp(sam.CigarMatch, 10),
			),
			minNGapFrac: 0.9,
			want:        true,
		},
		{
			name: "long deletion spanning the region is excluded by the N-op refinement",
			// Same reference span as the N-gap case above, but via D not N.
			rec: rec("r3", 90, 0,
				sam.NewCigarOp(sam.CigarMatch, 20),
				sam.NewCigarOp(sam.CigarDeletion, 90),
				sam.NewCigarOp(sam.CigarMatch, 10),
			),
			minNGapFrac: 0.9,
			want:        false,
		},
		{
			name: "long deletion spanning the region matches when refinement disabled",
			rec: rec("r3b", 90, 0,
				sam.NewCigarOp(sam.CigarMatch, 20),
				sam.NewCigarOp(sam.CigarDeletion, 90),
				sam.NewCigarOp(sam.CigarMatch, 10),
			),
			minNGapFrac: 0,
			want:        true,
		},
		{
			name: "insertions and soft clips must not count as reference span",
			// Reference-consuming span is only 20+80+5=105, ending at 195 -
			// short of region.End (200). A buggy rpos that also summed the
			// 50bp insertion and 5bp soft clip would wrongly reach 250.
			rec: rec("r4", 90, 0,
				sam.NewCigarOp(sam.CigarMatch, 20),
				sam.NewCigarOp(sam.CigarSkipped, 80),
				sam.NewCigarOp(sam.CigarMatch, 5),
				sam.NewCigarOp(sam.CigarInsertion, 50),
				sam.NewCigarOp(sam.CigarSoftClipped, 5),
			),
			minNGapFrac: 0.9,
			want:        false,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got := MatchesNGap(tt.rec, region, tt.minNGapFrac)
			if got != tt.want {
				t.Errorf("MatchesNGap() = %v, want %v", got, tt.want)
			}
		})
	}
}

func spanningRecord(name string, flags sam.Flags) *sam.Record {
	return rec(name, 90, flags,
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 90),
		sam.NewCigarOp(sam.CigarMatch, 10),
	)
}

func TestTallyDedupCounting(t *testing.T) {
	region := bedio.Region{Start: 100, End: 200, Biomarker: "METex14", Gene: "MET", Threshold: 2}
	opts := Options{MinNGapFraction: 0.9}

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
