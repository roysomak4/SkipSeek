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

func TestBaselineNoGRCh37Yet(t *testing.T) {
	if _, err := Baseline(genome.GRCh37); err == nil {
		t.Error("Baseline(GRCh37) succeeded, want error (no GRCh37 baseline yet)")
	}
}
