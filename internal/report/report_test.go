package report

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/roysomak4/SkipSeek/internal/detect"
)

func TestAggregate(t *testing.T) {
	t.Run("multiple BED rows for one biomarker are summed and re-evaluated", func(t *testing.T) {
		in := []detect.RegionResult{
			{Biomarker: "CTNNB1ex3", Gene: "CTNNB1", NonDedupReads: 3, DedupReads: 2, Threshold: 5},
			{Biomarker: "CTNNB1ex3", Gene: "CTNNB1", NonDedupReads: 4, DedupReads: 3, Threshold: 3},
		}
		out := Aggregate(in)
		if len(out) != 1 {
			t.Fatalf("got %d rows, want 1", len(out))
		}
		got := out[0]
		if got.NonDedupReads != 7 || got.DedupReads != 5 {
			t.Errorf("counts = %+v, want NonDedupReads=7 DedupReads=5", got)
		}
		if got.Threshold != 5 {
			t.Errorf("Threshold = %d, want 5 (max of merged rows)", got.Threshold)
		}
		if !got.Detected {
			t.Errorf("Detected = false, want true (dedup=5 >= threshold=5)")
		}
	})

	t.Run("distinct biomarkers stay separate and keep first-seen order", func(t *testing.T) {
		in := []detect.RegionResult{
			{Biomarker: "AR", DedupReads: 1, Threshold: 5},
			{Biomarker: "MET", DedupReads: 10, Threshold: 5},
		}
		out := Aggregate(in)
		if len(out) != 2 || out[0].Biomarker != "AR" || out[1].Biomarker != "MET" {
			t.Errorf("got %+v", out)
		}
	})

	t.Run("summed counts can fall below threshold even if individual rows would not have", func(t *testing.T) {
		in := []detect.RegionResult{
			{Biomarker: "CTNNB1ex3", DedupReads: 1, Threshold: 1},
			{Biomarker: "CTNNB1ex3", DedupReads: 1, Threshold: 10},
		}
		out := Aggregate(in)
		if out[0].Detected {
			t.Errorf("Detected = true, want false (merged dedup=2 < merged threshold=10)")
		}
	})
}

func TestWriteTSVAndJSON(t *testing.T) {
	dir := t.TempDir()
	results := []detect.RegionResult{
		{Biomarker: "METex14", Gene: "MET", Transcript: "NM_000245.4", NonDedupReads: 12, DedupReads: 10, Detected: true},
		{Biomarker: "ARv7", Gene: "AR", NonDedupReads: 1, DedupReads: 0, Detected: false},
	}

	tsvPath := filepath.Join(dir, "out.tsv")
	if err := WriteTSV(tsvPath, "GRCh38", results); err != nil {
		t.Fatalf("WriteTSV() error = %v", err)
	}
	tsvBytes, err := os.ReadFile(tsvPath)
	if err != nil {
		t.Fatalf("reading tsv: %v", err)
	}
	tsv := string(tsvBytes)
	if !strings.Contains(tsv, "#genome_build: GRCh38") {
		t.Errorf("tsv missing genome_build comment line: %s", tsv)
	}
	if !strings.Contains(tsv, "biomarker") || !strings.Contains(tsv, "detected") {
		t.Errorf("tsv missing expected header: %s", tsv)
	}
	if !strings.Contains(tsv, "METex14") || !strings.Contains(tsv, "Y") {
		t.Errorf("tsv missing detected METex14 row: %s", tsv)
	}
	if !strings.Contains(tsv, "ARv7") || !strings.Contains(tsv, "N") {
		t.Errorf("tsv missing undetected ARv7 row: %s", tsv)
	}

	jsonPath := filepath.Join(dir, "out.json")
	if err := WriteJSON(jsonPath, "GRCh38", results); err != nil {
		t.Fatalf("WriteJSON() error = %v", err)
	}
	jsonBytes, err := os.ReadFile(jsonPath)
	if err != nil {
		t.Fatalf("reading json: %v", err)
	}

	var parsed jsonReport
	if err := json.Unmarshal(jsonBytes, &parsed); err != nil {
		t.Fatalf("json.Unmarshal() error = %v", err)
	}
	if parsed.GenomeBuild != "GRCh38" {
		t.Errorf("GenomeBuild = %q, want GRCh38", parsed.GenomeBuild)
	}
	met, ok := parsed.Biomarkers["METex14"]
	if !ok {
		t.Fatalf("json missing METex14 key: %s", jsonBytes)
	}
	if met.Gene != "MET" || met.Transcript != "NM_000245.4" || met.DedupReads != 10 || !met.Detected {
		t.Errorf("METex14 entry = %+v", met)
	}
}
