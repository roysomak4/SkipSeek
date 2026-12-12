package genome

import "testing"

func TestParseBuild(t *testing.T) {
	tests := []struct {
		in      string
		want    Build
		wantErr bool
	}{
		{"37", GRCh37, false},
		{"GRCh37", GRCh37, false},
		{"grch37", GRCh37, false},
		{"hg19", GRCh37, false},
		{"38", GRCh38, false},
		{"GRCh38", GRCh38, false},
		{"hg38", GRCh38, false},
		{" 38 ", GRCh38, false},
		{"39", "", true},
		{"", "", true},
	}
	for _, tt := range tests {
		t.Run(tt.in, func(t *testing.T) {
			got, err := ParseBuild(tt.in)
			if (err != nil) != tt.wantErr {
				t.Fatalf("ParseBuild(%q) error = %v, wantErr %v", tt.in, err, tt.wantErr)
			}
			if got != tt.want {
				t.Errorf("ParseBuild(%q) = %q, want %q", tt.in, got, tt.want)
			}
		})
	}
}

func TestCheckHeader(t *testing.T) {
	t.Run("matching build produces no mismatches", func(t *testing.T) {
		// chr7/chrX/chr3 cover the biomarkers this tool actually targets
		// (MET/EGFR on 7, AR on X, CTNNB1 on 3).
		refs := map[string]int{
			"chr1": 248_956_422, "chr3": 198_295_559, "chr7": 159_345_973, "chrX": 156_040_895,
		}
		if got := CheckHeader(GRCh38, refs); len(got) != 0 {
			t.Errorf("CheckHeader() = %v, want no mismatches", got)
		}
	})

	t.Run("build mismatch on chr1 is reported", func(t *testing.T) {
		// GRCh37 chr1 length, but claiming GRCh38.
		refs := map[string]int{"chr1": 249_250_621}
		got := CheckHeader(GRCh38, refs)
		if len(got) != 1 {
			t.Fatalf("CheckHeader() = %v, want exactly 1 mismatch", got)
		}
	})

	t.Run("build mismatch on chr7 (MET/EGFR) is reported", func(t *testing.T) {
		// GRCh38 chr7 length, but claiming GRCh37.
		refs := map[string]int{"chr7": 159_345_973}
		got := CheckHeader(GRCh37, refs)
		if len(got) != 1 {
			t.Fatalf("CheckHeader() = %v, want exactly 1 mismatch", got)
		}
	})

	t.Run("chr prefix is tolerated", func(t *testing.T) {
		refs := map[string]int{"1": 249_250_621, "X": 155_270_560}
		if got := CheckHeader(GRCh37, refs); len(got) != 0 {
			t.Errorf("CheckHeader() = %v, want no mismatches (naming should be tolerated)", got)
		}
	})

	t.Run("missing contigs produce no mismatches", func(t *testing.T) {
		refs := map[string]int{"someCustomContig": 12345}
		if got := CheckHeader(GRCh38, refs); len(got) != 0 {
			t.Errorf("CheckHeader() = %v, want no mismatches when nothing recognizable is present", got)
		}
	})
}
