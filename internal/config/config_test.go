package config

import (
	"testing"

	"github.com/roysomak4/SkipSeek/internal/bedio"
	"github.com/roysomak4/SkipSeek/internal/genome"
)

func TestParseRequiredFlags(t *testing.T) {
	tests := []struct {
		name    string
		args    []string
		wantErr bool
	}{
		{"missing both", nil, true},
		{"missing bed falls back to the GRCh38 baseline", []string{"-bam", "a.bam"}, false},
		{"missing bed with no baseline for the build errors", []string{"-bam", "a.bam", "-genome-build", "37"}, true},
		{"missing bam", []string{"-bed", "a.bed"}, true},
		{"both present", []string{"-bam", "a.bam", "-bed", "a.bed"}, false},
		{"negative threshold rejected", []string{"-bam", "a.bam", "-bed", "a.bed", "-threshold", "-1"}, true},
		{"negative junction tolerance rejected", []string{"-bam", "a.bam", "-bed", "a.bed", "-junction-tolerance", "-1"}, true},
		{"negative mapq rejected", []string{"-bam", "a.bam", "-bed", "a.bed", "-mapq", "-1"}, true},
		{"invalid genome build rejected", []string{"-bam", "a.bam", "-bed", "a.bed", "-genome-build", "39"}, true},
		{"genome build 37 accepted", []string{"-bam", "a.bam", "-bed", "a.bed", "-genome-build", "37"}, false},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			_, err := Parse(tt.args)
			if (err != nil) != tt.wantErr {
				t.Errorf("Parse(%v) error = %v, wantErr %v", tt.args, err, tt.wantErr)
			}
		})
	}
}

func TestParseDefaults(t *testing.T) {
	cfg, err := Parse([]string{"-bam", "a.bam", "-bed", "a.bed"})
	if err != nil {
		t.Fatalf("Parse() error = %v", err)
	}
	if cfg.Threshold != bedio.DefaultThreshold {
		t.Errorf("Threshold default = %d, want %d", cfg.Threshold, bedio.DefaultThreshold)
	}
	if cfg.OutPrefix != "skipseek" {
		t.Errorf("OutPrefix default = %q, want %q", cfg.OutPrefix, "skipseek")
	}
	if cfg.MapQCutoff != 1 {
		t.Errorf("MapQCutoff default = %d, want 1", cfg.MapQCutoff)
	}
	if cfg.JunctionTolerance != 5 {
		t.Errorf("JunctionTolerance default = %d, want 5", cfg.JunctionTolerance)
	}
	if cfg.GenomeBuild != genome.GRCh38 {
		t.Errorf("GenomeBuild default = %q, want %q", cfg.GenomeBuild, genome.GRCh38)
	}
}

func TestParseGenomeBuild(t *testing.T) {
	tests := []struct {
		flag string
		want genome.Build
	}{
		{"37", genome.GRCh37},
		{"hg19", genome.GRCh37},
		{"38", genome.GRCh38},
		{"GRCh38", genome.GRCh38},
	}
	for _, tt := range tests {
		t.Run(tt.flag, func(t *testing.T) {
			cfg, err := Parse([]string{"-bam", "a.bam", "-bed", "a.bed", "-genome-build", tt.flag})
			if err != nil {
				t.Fatalf("Parse() error = %v", err)
			}
			if cfg.GenomeBuild != tt.want {
				t.Errorf("GenomeBuild = %q, want %q", cfg.GenomeBuild, tt.want)
			}
		})
	}
}

func TestResolveThresholds(t *testing.T) {
	override := 20
	regions := []bedio.Region{
		{Biomarker: "METex14", ThresholdOverride: &override},
		{Biomarker: "ARv7"},
	}
	ResolveThresholds(regions, 5)

	if regions[0].Threshold != 20 {
		t.Errorf("METex14 Threshold = %d, want 20 (BED override wins)", regions[0].Threshold)
	}
	if regions[1].Threshold != 5 {
		t.Errorf("ARv7 Threshold = %d, want 5 (CLI default fallback)", regions[1].Threshold)
	}
}
