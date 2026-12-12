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
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if _, err := parse(strings.NewReader(tt.input)); err == nil {
				t.Errorf("parse(%q) succeeded, want error", tt.input)
			}
		})
	}
}
