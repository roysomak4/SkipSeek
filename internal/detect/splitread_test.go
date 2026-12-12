package detect

import (
	"testing"

	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
)

func recWithSA(t *testing.T, name string, pos int, ops []sam.CigarOp, sa string) *sam.Record {
	t.Helper()
	aux, err := sam.NewAux(sam.NewTag("SA"), sa)
	if err != nil {
		t.Fatalf("sam.NewAux() error = %v", err)
	}
	r := rec(name, pos, 0, ops...)
	r.AuxFields = sam.AuxFields{aux}
	return r
}

func TestMatchesSplitRead(t *testing.T) {
	// Region spans [100, 200). A read soft-clipped at the left breakpoint,
	// with its SA entry picking up past the right breakpoint, should match.
	region := bedio.Region{Chrom: "chr7", Start: 100, End: 200}

	t.Run("soft-clipped primary + SA entry spanning the far side matches", func(t *testing.T) {
		// Primary: aligned 50-100 (M), then 50S covers the skipped exons.
		// SA entry: starts at pos 201 (1-based) -> 0-based 200, covering
		// past region.End via "5S45M" (45bp reference span, 200-245).
		r := recWithSA(t, "split1", 50, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 50),
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
		}, "chr7,201,+,5S45M,60,0;")

		if !MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = false, want true")
		}
	})

	t.Run("no SA tag does not match", func(t *testing.T) {
		r := rec("nosa", 50, 0,
			sam.NewCigarOp(sam.CigarMatch, 50),
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
		)
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (no SA tag)")
		}
	})

	t.Run("not soft-clipped does not match even with SA tag", func(t *testing.T) {
		r := recWithSA(t, "nosc", 50, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 50),
		}, "chr7,201,+,5S45M,60,0;")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (not soft-clipped)")
		}
	})

	t.Run("SA entry on a different chromosome is ignored", func(t *testing.T) {
		r := recWithSA(t, "otherchrom", 50, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 50),
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
		}, "chr9,201,+,5S45M,60,0;")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (SA entry off-target chromosome)")
		}
	})

	t.Run("boundary short of the tolerance does not match", func(t *testing.T) {
		// SA segment ends at 190 (0-based), 10bp short of region.End=200.
		r := recWithSA(t, "short", 50, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 50),
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
		}, "chr7,181,+,10M,60,0;")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (short of region.End, zero tolerance)")
		}
		if !MatchesSplitRead(r, region, 10) {
			t.Errorf("MatchesSplitRead() = false, want true with tolerance=10")
		}
	})

	t.Run("malformed SA tag does not match", func(t *testing.T) {
		r := recWithSA(t, "malformed", 50, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 50),
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
		}, "not,enough,fields")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (malformed SA tag)")
		}
	})
}

func TestTallyUsesSplitReadFallback(t *testing.T) {
	region := bedio.Region{Chrom: "chr7", Start: 100, End: 200, Biomarker: "CTNNB1ex3", Threshold: 1}
	opts := Options{MinNGapFraction: 0.9, SplitReadTolerance: 0}

	splitRec := recWithSA(t, "split1", 50, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 50),
		sam.NewCigarOp(sam.CigarSoftClipped, 50),
	}, "chr7,201,+,5S45M,60,0;")

	got := Tally(region, []*sam.Record{splitRec}, opts)
	if got.NonDedupReads != 1 || got.DedupReads != 1 {
		t.Errorf("got %+v, want a single matched read via split-read fallback", got)
	}
	if !got.Detected {
		t.Errorf("Detected = false, want true")
	}
}
