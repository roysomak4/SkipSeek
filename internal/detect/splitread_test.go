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
	// Canonical skip junction: intron [100, 200). A read whose primary
	// alignment ends at 100 (soft-clipped after) and whose SA segment starts
	// at 200 reconstructs that junction.
	region := bedio.Region{Chrom: "chr7", Start: 100, End: 200}
	clippedLeft := []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 50),
		sam.NewCigarOp(sam.CigarSoftClipped, 50),
	}

	t.Run("primary ending at the donor + SA starting at the acceptor matches", func(t *testing.T) {
		// Primary [50,100); SA pos 201 (1-based) -> [200,245).
		r := recWithSA(t, "split1", 50, clippedLeft, "chr7,201,+,5S45M,60,0;")
		if !MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = false, want true")
		}
	})

	t.Run("primary on the acceptor side + SA on the donor side matches", func(t *testing.T) {
		r := recWithSA(t, "split2", 200, []sam.CigarOp{
			sam.NewCigarOp(sam.CigarSoftClipped, 50),
			sam.NewCigarOp(sam.CigarMatch, 50),
		}, "chr7,51,+,50M50S,60,0;")
		if !MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = false, want true")
		}
	})

	t.Run("no SA tag does not match", func(t *testing.T) {
		r := rec("nosa", 50, 0, clippedLeft...)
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
		r := recWithSA(t, "otherchrom", 50, clippedLeft, "chr9,201,+,5S45M,60,0;")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (SA entry off-target chromosome)")
		}
	})

	t.Run("SA entry on the opposite strand is ignored", func(t *testing.T) {
		r := recWithSA(t, "otherstrand", 50, clippedLeft, "chr7,201,-,5S45M,60,0;")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (SA entry on opposite strand)")
		}
	})

	t.Run("segments spanning the junction without meeting it do not match", func(t *testing.T) {
		// SA segment starts at 300, well past the acceptor.
		r := recWithSA(t, "far", 50, clippedLeft, "chr7,301,+,50M,60,0;")
		if MatchesSplitRead(r, region, 5) {
			t.Errorf("MatchesSplitRead() = true, want false (SA segment not at the acceptor)")
		}
	})

	t.Run("acceptor off by 10bp needs tolerance 10", func(t *testing.T) {
		r := recWithSA(t, "off", 50, clippedLeft, "chr7,211,+,40M,60,0;")
		if MatchesSplitRead(r, region, 5) {
			t.Errorf("MatchesSplitRead() = true, want false with tolerance=5")
		}
		if !MatchesSplitRead(r, region, 10) {
			t.Errorf("MatchesSplitRead() = false, want true with tolerance=10")
		}
	})

	t.Run("malformed SA tag does not match", func(t *testing.T) {
		r := recWithSA(t, "malformed", 50, clippedLeft, "not,enough,fields")
		if MatchesSplitRead(r, region, 0) {
			t.Errorf("MatchesSplitRead() = true, want false (malformed SA tag)")
		}
	})
}

func TestTallyUsesSplitReadFallback(t *testing.T) {
	region := bedio.Region{Chrom: "chr7", Start: 100, End: 200, Biomarker: "CTNNB1ex3", Threshold: 1}
	opts := Options{JunctionTolerance: 0}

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

func TestSplitReadJunction(t *testing.T) {
	// SA segment starts 3bp past the canonical acceptor: the reported
	// junction is the observed one, not the canonical one.
	region := bedio.Region{Chrom: "chr7", Start: 100, End: 200}
	r := recWithSA(t, "split1", 50, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 50),
		sam.NewCigarOp(sam.CigarSoftClipped, 50),
	}, "chr7,204,+,50M,60,0;")

	j, ok := splitReadJunction(r, region, 5)
	if !ok {
		t.Fatal("splitReadJunction() matched = false, want true")
	}
	if want := (Junction{Chrom: "chr7", Donor: 100, Acceptor: 204}); j.junction != want {
		t.Errorf("junction = %+v, want %+v", j.junction, want)
	}
	// Anchors are each segment's reference span; the primary has no NM tag,
	// so the summed mismatches are unknown.
	if j.method != MethodSplitRead || j.leftAnchor != 50 || j.rightAnchor != 50 || j.mismatches != -1 {
		t.Errorf("match = %+v, want splitread, anchors 50/50, mismatches -1", j)
	}
}
