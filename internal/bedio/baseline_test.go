package bedio

import (
	"testing"

	"github.com/roysomak4/SkipSeek/internal/genome"
)

func TestHasBaseline(t *testing.T) {
	if !HasBaseline(genome.GRCh38) {
		t.Error("HasBaseline(GRCh38) = false, want true")
	}
	if HasBaseline(genome.GRCh37) {
		t.Error("HasBaseline(GRCh37) = true, want false (no GRCh37 baseline yet)")
	}
}

func TestBaselineGRCh38(t *testing.T) {
	regions, err := Baseline(genome.GRCh38)
	if err != nil {
		t.Fatalf("Baseline(GRCh38) error = %v", err)
	}

	want := map[string]struct {
		chrom      string
		start, end int
		gene       string
	}{
		"CTNNB1_ex3_skip": {"chr3", 41224081, 41224953, "CTNNB1"},
		"EGFRvIII":        {"chr7", 55019365, 55155829, "EGFR"},
		"MET_ex14":        {"chr7", 116771654, 116774880, "MET"},
	}
	if len(regions) != len(want) {
		t.Fatalf("got %d regions, want %d", len(regions), len(want))
	}

	for _, r := range regions {
		w, ok := want[r.Biomarker]
		if !ok {
			t.Errorf("unexpected biomarker %q in baseline", r.Biomarker)
			continue
		}
		if r.Chrom != w.chrom || r.Start != w.start || r.End != w.end || r.Gene != w.gene {
			t.Errorf("%s = %+v, want chrom=%s start=%d end=%d gene=%s", r.Biomarker, r, w.chrom, w.start, w.end, w.gene)
		}
		if r.ThresholdOverride == nil || *r.ThresholdOverride != 5 {
			t.Errorf("%s ThresholdOverride = %v, want 5", r.Biomarker, r.ThresholdOverride)
		}
		if r.CallByJunction != (r.Biomarker == "CTNNB1_ex3_skip") {
			t.Errorf("%s CallByJunction = %v, want true only for CTNNB1", r.Biomarker, r.CallByJunction)
		}
		isMET := r.Biomarker == "MET_ex14"
		if r.HasReadFilter() != isMET {
			t.Errorf("%s HasReadFilter = %v, want true only for MET", r.Biomarker, r.HasReadFilter())
		}
		if isMET {
			// Exon 13 -> 14 and exon 14 -> 15 (exon 14 = 116771849-116771989,
			// 141 bp), sharing the skip junction's donor and acceptor.
			want := []InclusionJunction{{Donor: 116771654, Acceptor: 116771849}, {Donor: 116771989, Acceptor: 116774881}}
			if r.MinAnchor != 10 || r.MaxMismatch == nil || *r.MaxMismatch != 3 ||
				len(r.Inclusion) != 2 || r.Inclusion[0] != want[0] || r.Inclusion[1] != want[1] {
				t.Errorf("MET options = anchor %d, mismatch %v, inclusion %+v", r.MinAnchor, r.MaxMismatch, r.Inclusion)
			}
			if r.Inclusion[0].Donor != r.Start || r.Inclusion[1].Acceptor != r.End+1 ||
				r.Inclusion[1].Donor-r.Inclusion[0].Acceptor+1 != 141 {
				t.Errorf("MET inclusion junctions don't frame the 141 bp exon 14 between the skip junction's ends")
			}
		}
	}

	for _, r := range regions {
		if r.Biomarker != "EGFRvIII" {
			continue
		}
		// Exon 1 -> 2, sharing the skip junction's donor.
		want := InclusionJunction{Donor: 55019365, Acceptor: 55142286}
		if len(r.Inclusion) != 1 || r.Inclusion[0] != want {
			t.Errorf("EGFRvIII inclusion = %+v, want [%+v]", r.Inclusion, want)
		} else if r.Inclusion[0].Donor != r.Start || r.Inclusion[0].Acceptor > r.End {
			t.Errorf("EGFRvIII inclusion junction doesn't start at the skip donor and end inside the skipped sequence")
		}
	}

	for _, r := range regions {
		wantWindows := r.Biomarker == "CTNNB1_ex3_skip"
		if (r.IntronStarts != nil) != wantWindows || (r.IntronEnds != nil) != wantWindows {
			t.Errorf("%s windows = %v/%v, want windows only for CTNNB1", r.Biomarker, r.IntronStarts, r.IntronEnds)
		}
	}

	// AR is intentionally not yet included - coordinates pending.
	for _, r := range regions {
		if r.Gene == "AR" {
			t.Errorf("baseline unexpectedly includes AR: %+v", r)
		}
	}
}

// TestBaselineCTNNB1Junctions checks the built-in CTNNB1 row against the
// junction shapes seen in real data (donor > acceptor, 1-based).
func TestBaselineCTNNB1Junctions(t *testing.T) {
	regions, err := Baseline(genome.GRCh38)
	if err != nil {
		t.Fatalf("Baseline(GRCh38) error = %v", err)
	}
	var ctnnb1 Region
	for _, r := range regions {
		if r.Biomarker == "CTNNB1_ex3_skip" {
			ctnnb1 = r
		}
	}

	tests := []struct {
		name            string
		donor, acceptor int
		want            bool
	}{
		{"canonical exon 2 -> exon 4", 41224081, 41224954, true},
		{"exon 2 -> mid exon 4", 41224081, 41225103, true},
		{"exon 2 -> exon 5 edge", 41224081, 41225572, true},
		{"exon 2 -> past exon 5 edge", 41224081, 41225573, false},
		{"intron 2 -> exon 4", 41224321, 41224954, true},
		{"exon 2 -> mid exon 3, removes S33-T41", 41224081, 41224640, true},
		{"exon 2 -> late exon 3", 41224077, 41224714, true},
		{"early exon 3 -> mid exon 4", 41224530, 41225127, true},
		{"exon 3 just before S45 -> exon 4", 41224645, 41225164, true},
		{"intron 2 -> exon 3 upstream of the degron", 41224184, 41224596, false},
		{"exon 3 after the degron -> exon 4", 41224698, 41225441, false},
		{"normal exon 2 -> exon 3", 41224081, 41224526, false},
		{"normal exon 3 -> exon 4", 41224753, 41224954, false},
		{"exon 3 -> alternative exon 4 acceptor", 41224753, 41225103, false},
		{"STAR giant intron into exon 3", 41155786, 41224662, false},
		{"deletion confined to exon 3", 41224600, 41224700, false},
		{"deletion of exon 3 start through the degron", 41224525, 41224700, false},
		{"same, plus the last intron 2 base", 41224524, 41224700, true},
	}
	for _, tt := range tests {
		// 1-based donor d -> intron start d; acceptor a -> intron end a-1.
		if got := ctnnb1.Supports(tt.donor, tt.acceptor-1, 0); got != tt.want {
			t.Errorf("%s (%d>%d): Supports = %v, want %v", tt.name, tt.donor, tt.acceptor, got, tt.want)
		}
	}
}

func TestBaselineNoGRCh37Yet(t *testing.T) {
	if _, err := Baseline(genome.GRCh37); err == nil {
		t.Error("Baseline(GRCh37) succeeded, want error (no GRCh37 baseline yet)")
	}
}
