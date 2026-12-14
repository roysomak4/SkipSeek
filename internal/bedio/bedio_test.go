package bedio

import (
	"strings"
	"testing"
)

func TestParse(t *testing.T) {
	input := `# comment line, should be skipped
track name=example
chr7	116771654	116774881	METex14	MET;NM_000245.4	5
chrX	66765158	66950461	ARv7	AR;NM_000044.6

chr3	41224611	41224612	CTNNB1ex3	CTNNB1;NM_001904.4
`
	regions, err := parse(strings.NewReader(input))
	if err != nil {
		t.Fatalf("parse() error = %v", err)
	}
	if len(regions) != 3 {
		t.Fatalf("got %d regions, want 3", len(regions))
	}

	met := regions[0]
	if met.Chrom != "chr7" || met.Start != 116771654 || met.End != 116774881 {
		t.Errorf("METex14 coords = %+v", met)
	}
	if met.Biomarker != "METex14" || met.Gene != "MET" || met.Transcript != "NM_000245.4" {
		t.Errorf("METex14 fields = %+v", met)
	}
	if met.ThresholdOverride == nil || *met.ThresholdOverride != 5 {
		t.Errorf("METex14 ThresholdOverride = %v, want 5", met.ThresholdOverride)
	}

	ar := regions[1]
	if ar.ThresholdOverride != nil {
		t.Errorf("ARv7 ThresholdOverride = %v, want nil (column omitted)", *ar.ThresholdOverride)
	}

	ctnnb1 := regions[2]
	if ctnnb1.Biomarker != "CTNNB1ex3" {
		t.Errorf("expected blank lines to be skipped, got %+v as third region", ctnnb1)
	}
}

func TestParseErrors(t *testing.T) {
	tests := []struct {
		name  string
		input string
	}{
		{"too few columns", "chr7\t100\t200\tname\n"},
		{"non-numeric start", "chr7\tabc\t200\tname\tGENE;NM_1\n"},
		{"non-numeric end", "chr7\t100\txyz\tname\tGENE;NM_1\n"},
		{"end not greater than start", "chr7\t200\t100\tname\tGENE;NM_1\n"},
		{"non-numeric threshold", "chr7\t100\t200\tname\tGENE;NM_1\tfive\n"},
		{"donor window without acceptor window", "chr7\t100\t200\tname\tGENE\t5\t90-110\n"},
		{"malformed window", "chr7\t100\t200\tname\tGENE\t5\t90:110\t190-210\n"},
		{"window not containing canonical donor", "chr7\t100\t200\tname\tGENE\t5\t50-60\t190-210\n"},
		{"window not containing canonical acceptor", "chr7\t100\t200\tname\tGENE\t5\t90-110\t300-310\n"},
		{"malformed must_remove", "chr7\t100\t200\tname\tGENE\t5\t90-210\t90-210\t150:160\n"},
		{"malformed exclude_within", "chr7\t100\t200\tname\tGENE\t5\t90-210\t90-210\t.\t95-\n"},
		// Canonical intron [100,200) skips 1-based bases 101-200.
		{"canonical junction misses must_remove", "chr7\t100\t200\tname\tGENE\t5\t90-210\t90-210\t250-260\n"},
		{"invalid call_by", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\tmax\n"},
		{"must_remove without windows", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t150-160\n"},
		{"only one window unset", "chr7\t100\t200\tname\tGENE\t5\t.\t190-210\n"},
		{"canonical junction inside exclude_within", "chr7\t100\t200\tname\tGENE\t5\t90-210\t90-210\t150-160\t95-205\n"},
		{"unknown option", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmin_anchr=10\n"},
		{"option without value", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmin_anchor=\n"},
		{"negative min_anchor", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmin_anchor=-1\n"},
		{"non-numeric max_mismatch", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmax_mismatch=three\n"},
		{"repeated option", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmin_anchor=10;min_anchor=8\n"},
		{"malformed inclusion", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tinclusion=100-150\n"},
		{"inclusion acceptor before donor", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tinclusion=150>100\n"},
		{"too many columns", "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\t.\textra\n"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := parse(strings.NewReader(tt.input)); err == nil {
				t.Errorf("parse(%q) succeeded, want error", tt.input)
			}
		})
	}
}

func TestParseWindows(t *testing.T) {
	// Canonical junction: donor 1-based 100, acceptor 1-based 201 -> intron
	// [100, 200). Windows: donor 1-based 90-110, acceptor 1-based 191-251.
	input := "chr3\t100\t200\tCTNNB1ex3\tCTNNB1\t.\t90-110\t191-251\n"
	regions, err := parse(strings.NewReader(input))
	if err != nil {
		t.Fatalf("parse() error = %v", err)
	}
	r := regions[0]
	if r.ThresholdOverride != nil {
		t.Errorf("ThresholdOverride = %v, want nil for \".\"", *r.ThresholdOverride)
	}
	if r.IntronStarts == nil || *r.IntronStarts != (Window{Lo: 90, Hi: 110}) {
		t.Errorf("IntronStarts = %v, want {90 110}", r.IntronStarts)
	}
	if r.IntronEnds == nil || *r.IntronEnds != (Window{Lo: 190, Hi: 250}) {
		t.Errorf("IntronEnds = %v, want {190 250}", r.IntronEnds)
	}

	starts, ends := r.JunctionWindows(5)
	if starts != *r.IntronStarts || ends != *r.IntronEnds {
		t.Errorf("JunctionWindows ignored explicit windows: %v %v", starts, ends)
	}
	if beg, end := r.QuerySpan(); beg != 90 || end != 251 {
		t.Errorf("QuerySpan() = %d,%d, want 90,251", beg, end)
	}
}

func TestJunctionWindowsTolerance(t *testing.T) {
	r := Region{Start: 100, End: 200}
	starts, ends := r.JunctionWindows(5)
	if starts != (Window{Lo: 95, Hi: 105}) || ends != (Window{Lo: 195, Hi: 205}) {
		t.Errorf("JunctionWindows(5) = %v %v", starts, ends)
	}
	if beg, end := r.QuerySpan(); beg != 100 || end != 200 {
		t.Errorf("QuerySpan() = %d,%d, want 100,200", beg, end)
	}
}

func TestParseConstraints(t *testing.T) {
	// Overlapping windows are allowed; must_remove/exclude_within are 1-based
	// inclusive and stored 0-based.
	input := "chr3\t100\t200\tname\tGENE\t5\t90-210\t90-210\t150-160\t120-180\n" +
		"chr3\t100\t200\tname2\tGENE\t5\t90-210\t90-210\t.\t120-180\n"
	regions, err := parse(strings.NewReader(input))
	if err != nil {
		t.Fatalf("parse() error = %v", err)
	}
	r := regions[0]
	if r.MustRemove == nil || *r.MustRemove != (Window{Lo: 149, Hi: 159}) {
		t.Errorf("MustRemove = %v, want {149 159}", r.MustRemove)
	}
	if r.ExcludeWithin == nil || *r.ExcludeWithin != (Window{Lo: 119, Hi: 179}) {
		t.Errorf("ExcludeWithin = %v, want {119 179}", r.ExcludeWithin)
	}
	if r2 := regions[1]; r2.MustRemove != nil || r2.ExcludeWithin == nil {
		t.Errorf("\".\" must_remove: got MustRemove=%v ExcludeWithin=%v", r2.MustRemove, r2.ExcludeWithin)
	}
}

func TestSupportsConstraints(t *testing.T) {
	// Windows allow intron starts/ends in [90, 210]; the skip must remove a
	// base of 1-based 150-160 and must not lie entirely within 1-based
	// 120-180 (0-based 119-179).
	r := Region{
		Start: 100, End: 200,
		IntronStarts:  &Window{Lo: 90, Hi: 210},
		IntronEnds:    &Window{Lo: 90, Hi: 210},
		MustRemove:    &Window{Lo: 149, Hi: 159},
		ExcludeWithin: &Window{Lo: 119, Hi: 179},
	}
	tests := []struct {
		name       string
		start, end int // 0-based half-open intron
		want       bool
	}{
		{"canonical", 100, 200, true},
		{"overlaps must_remove at its last base", 159, 200, true},
		{"overlaps must_remove at its first base", 100, 150, true},
		{"ends just before must_remove", 100, 149, false},
		{"starts just after must_remove", 160, 200, false},
		{"confined to exclude_within", 130, 170, false},
		{"exactly exclude_within", 119, 180, false},
		{"one base past exclude_within", 118, 180, true},
		{"donor outside window", 80, 200, false},
		{"empty skip", 150, 150, false},
		{"reversed (split-read segments out of order)", 170, 140, false},
	}
	for _, tt := range tests {
		if got := r.Supports(tt.start, tt.end, 0); got != tt.want {
			t.Errorf("%s: Supports(%d, %d) = %v, want %v", tt.name, tt.start, tt.end, got, tt.want)
		}
	}
}

func TestParseCallBy(t *testing.T) {
	input := "chr7\t100\t200\tjunc\tGENE\t10\t.\t.\t.\t.\tjunction\n" +
		"chr7\t100\t200\ttotal\tGENE\t10\t.\t.\t.\t.\ttotal\n" +
		"chr7\t100\t200\tdefault\tGENE\t10\n" +
		"chr3\t100\t200\twindowed\tGENE\t10\t90-210\t90-210\t150-160\t.\tjunction\n"
	regions, err := parse(strings.NewReader(input))
	if err != nil {
		t.Fatalf("parse() error = %v", err)
	}
	want := map[string]bool{"junc": true, "total": false, "default": false, "windowed": true}
	for _, r := range regions {
		if r.CallByJunction != want[r.Biomarker] {
			t.Errorf("%s CallByJunction = %v, want %v", r.Biomarker, r.CallByJunction, want[r.Biomarker])
		}
	}
	if r := regions[0]; r.IntronStarts != nil || r.IntronEnds != nil {
		t.Errorf("\".\" windows should leave them unset, got %v %v", r.IntronStarts, r.IntronEnds)
	}
	if r := regions[3]; r.IntronStarts == nil || r.MustRemove == nil || r.ExcludeWithin != nil {
		t.Errorf("windowed row: starts=%v must_remove=%v exclude_within=%v", r.IntronStarts, r.MustRemove, r.ExcludeWithin)
	}
}

func TestParseOptions(t *testing.T) {
	input := "chr7\t100\t200\tname\tGENE\t5\t.\t.\t.\t.\t.\tmin_anchor=10; max_mismatch=3 ;inclusion=100>150,170>201\n" +
		"chr7\t100\t200\tplain\tGENE\t5\t.\t.\t.\t.\t.\t.\n"
	regions, err := parse(strings.NewReader(input))
	if err != nil {
		t.Fatalf("parse() error = %v", err)
	}
	r := regions[0]
	if r.MinAnchor != 10 || r.MaxMismatch == nil || *r.MaxMismatch != 3 || !r.HasReadFilter() {
		t.Errorf("read filter = %d/%v, want 10/3", r.MinAnchor, r.MaxMismatch)
	}
	want := []InclusionJunction{{Donor: 100, Acceptor: 150}, {Donor: 170, Acceptor: 201}}
	if len(r.Inclusion) != 2 || r.Inclusion[0] != want[0] || r.Inclusion[1] != want[1] {
		t.Errorf("Inclusion = %+v, want %+v", r.Inclusion, want)
	}
	// The query must reach every inclusion junction: intron [170, 200).
	if beg, end := r.QuerySpan(); beg != 100 || end != 200 {
		t.Errorf("QuerySpan = %d-%d, want 100-200", beg, end)
	}
	if p := regions[1]; p.HasReadFilter() || p.Inclusion != nil {
		t.Errorf("'.' options: filter=%v inclusion=%v, want none", p.HasReadFilter(), p.Inclusion)
	}
}

func TestPassesReadFilter(t *testing.T) {
	three := 3
	r := Region{MinAnchor: 10, MaxMismatch: &three}
	tests := []struct {
		left, right, nm int
		want            bool
	}{
		{10, 140, 0, true},
		{4, 140, 0, false},  // short exon 13 side
		{140, 9, 0, false},  // short exon 15 side
		{20, 130, 3, true},  // at the mismatch limit
		{20, 130, 6, false}, // over it
		{20, 130, -1, true}, // no NM tag: the mismatch limit is not applied
	}
	for _, tt := range tests {
		if got := r.PassesReadFilter(tt.left, tt.right, tt.nm); got != tt.want {
			t.Errorf("PassesReadFilter(%d, %d, %d) = %v, want %v", tt.left, tt.right, tt.nm, got, tt.want)
		}
	}
	if !(Region{}).PassesReadFilter(1, 1, 50) {
		t.Error("a region without a read rule must pass every read")
	}
}
