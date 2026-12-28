package report

import (
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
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
	if err := WriteTSV(tsvPath, testMeta, results); err != nil {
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
	if lines := strings.Split(tsv, "\n"); len(lines) < 2 ||
		strings.Join(strings.Fields(lines[2]), ",") != "biomarker,gene,non_dedup_reads,dedup_reads,detected,call_basis,call_reads,threshold,review,pass_reads,inclusion_reads,skip_pct" {
		t.Errorf("tsv header = %q", lines[2])
	}
	if !strings.Contains(tsv, "METex14") || !strings.Contains(tsv, "Y") {
		t.Errorf("tsv missing detected METex14 row: %s", tsv)
	}
	if !strings.Contains(tsv, "ARv7") || !strings.Contains(tsv, "N") {
		t.Errorf("tsv missing undetected ARv7 row: %s", tsv)
	}

	jsonPath := filepath.Join(dir, "out.json")
	if err := WriteJSON(jsonPath, testMeta, results); err != nil {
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

func TestAggregateMergesJunctions(t *testing.T) {
	classic := detect.Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}
	variant := detect.Junction{Chrom: "chr3", Donor: 100, Acceptor: 350}
	in := []detect.RegionResult{
		{Biomarker: "CTNNB1ex3", NonDedupReads: 5, DedupReads: 4, Threshold: 1, Junctions: []detect.JunctionCount{
			{Junction: classic, Canonical: true, NonDedupReads: 4, DedupReads: 3},
			{Junction: variant, NonDedupReads: 1, DedupReads: 1},
		}},
		{Biomarker: "CTNNB1ex3", NonDedupReads: 7, DedupReads: 7, Threshold: 1, Junctions: []detect.JunctionCount{
			{Junction: variant, Canonical: true, NonDedupReads: 7, DedupReads: 7},
		}},
	}
	out := Aggregate(in)
	if len(out) != 1 {
		t.Fatalf("got %d rows, want 1", len(out))
	}
	want := []detect.JunctionCount{
		{Junction: variant, Canonical: true, NonDedupReads: 8, DedupReads: 8},
		{Junction: classic, Canonical: true, NonDedupReads: 4, DedupReads: 3},
	}
	got := out[0].Junctions
	if len(got) != len(want) {
		t.Fatalf("Junctions = %+v, want %+v", got, want)
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("Junctions[%d] = %+v, want %+v", i, got[i], want[i])
		}
	}
}

func TestWriteJunctionReports(t *testing.T) {
	dir := t.TempDir()
	results := []detect.RegionResult{
		{Biomarker: "CTNNB1ex3", Gene: "CTNNB1", NonDedupReads: 12, DedupReads: 10, Detected: true, Junctions: []detect.JunctionCount{
			{Junction: detect.Junction{Chrom: "chr3", Donor: 41224081, Acceptor: 41224954}, Canonical: true, NonDedupReads: 11, DedupReads: 9},
			{Junction: detect.Junction{Chrom: "chr3", Donor: 41224081, Acceptor: 41225103}, NonDedupReads: 1, DedupReads: 1},
		}},
		{Biomarker: "EGFRvIII", Gene: "EGFR", Junctions: []detect.JunctionCount{}},
	}

	path := filepath.Join(dir, "out.junctions.tsv")
	if err := WriteJunctionsTSV(path, testMeta, results); err != nil {
		t.Fatalf("WriteJunctionsTSV() error = %v", err)
	}
	raw, err := os.ReadFile(path)
	if err != nil {
		t.Fatalf("reading junctions tsv: %v", err)
	}
	lines := strings.Split(strings.TrimSpace(string(raw)), "\n")
	if len(lines) != 5 { // 2 comment lines, header, 2 junction rows
		t.Fatalf("got %d lines, want 5:\n%s", len(lines), raw)
	}
	if got := strings.Fields(lines[2]); strings.Join(got, ",") != "biomarker,gene,chrom,donor,acceptor,canonical,non_dedup_reads,dedup_reads,pass_reads" {
		t.Errorf("header = %v", got)
	}
	if got := strings.Join(strings.Fields(lines[3]), ","); got != "CTNNB1ex3,CTNNB1,chr3,41224081,41224954,Y,11,9,." {
		t.Errorf("first row = %s", got)
	}
	if got := strings.Join(strings.Fields(lines[4]), ","); got != "CTNNB1ex3,CTNNB1,chr3,41224081,41225103,N,1,1,." {
		t.Errorf("second row = %s", got)
	}

	jsonPath := filepath.Join(dir, "out.json")
	if err := WriteJSON(jsonPath, testMeta, results); err != nil {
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
	ctnnb1 := parsed.Biomarkers["CTNNB1ex3"]
	if len(ctnnb1.Junctions) != 2 || ctnnb1.Junctions[0] != (jsonJunction{Chrom: "chr3", Donor: 41224081, Acceptor: 41224954, Canonical: true, NonDedupReads: 11, DedupReads: 9}) {
		t.Errorf("CTNNB1ex3 junctions = %+v", ctnnb1.Junctions)
	}
	if !strings.Contains(string(jsonBytes), `"junctions": []`) {
		t.Errorf("expected EGFRvIII to carry an empty junctions list, got:\n%s", jsonBytes)
	}
}

func TestAggregateCallByJunction(t *testing.T) {
	// Two rows for one biomarker; one calls by junction. The merged call
	// uses the merged per-junction counts: junction X gets 3 + 2 = 5.
	x := detect.Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}
	y := detect.Junction{Chrom: "chr3", Donor: 105, Acceptor: 206}
	out := Aggregate([]detect.RegionResult{
		{Biomarker: "CTNNB1ex3", DedupReads: 4, Threshold: 5, CallByJunction: true, Junctions: []detect.JunctionCount{
			{Junction: x, DedupReads: 3}, {Junction: y, DedupReads: 1},
		}},
		{Biomarker: "CTNNB1ex3", DedupReads: 2, Threshold: 5, Junctions: []detect.JunctionCount{
			{Junction: x, DedupReads: 2},
		}},
	})
	got := out[0]
	if !got.CallByJunction || got.CallReads != 5 || !got.Detected {
		t.Errorf("merged: CallByJunction=%v CallReads=%d Detected=%v, want true/5/true",
			got.CallByJunction, got.CallReads, got.Detected)
	}
}

func TestWriteReadsTSV(t *testing.T) {
	j1 := detect.Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}
	j2 := detect.Junction{Chrom: "chr3", Donor: 110, Acceptor: 205}
	read := func(name string, j detect.Junction, pos int, flags sam.Flags) detect.SupportRead {
		return detect.SupportRead{Name: name, Junction: j, Chrom: "3", Pos: pos, Flags: flags, MapQ: 255, Cigar: "10M100N10M", Method: detect.MethodNGap}
	}
	results := []detect.RegionResult{{
		Biomarker: "CTNNB1ex3", Gene: "CTNNB1",
		Junctions: []detect.JunctionCount{
			{Junction: j1, NonDedupReads: 3, DedupReads: 2},
			{Junction: j2, NonDedupReads: 1, DedupReads: 1},
		},
		Reads: []detect.SupportRead{
			read("zeta", j2, 50, 0),
			read("dupe", j1, 40, sam.Duplicate),
			read("bravo", j1, 60, 0),
			read("alpha", j1, 70, 0),
			read("alpha", j1, 30, 0), // mate listed first: lower pos
		},
	}}

	rows := func(max int) []string {
		path := filepath.Join(t.TempDir(), "out.reads.tsv")
		if err := WriteReadsTSV(path, testMeta, results, max); err != nil {
			t.Fatalf("WriteReadsTSV() error = %v", err)
		}
		b, err := os.ReadFile(path)
		if err != nil {
			t.Fatal(err)
		}
		lines := strings.Split(strings.TrimSpace(string(b)), "\n")
		if got := strings.Join(strings.Fields(lines[2]), ","); got != "biomarker,gene,donor,acceptor,read_name,chrom,pos,flag,mapq,cigar,duplicate,method,left_anchor,right_anchor,mismatches,pass" {
			t.Errorf("header = %q", got)
		}
		var out []string
		for _, l := range lines[3:] {
			f := strings.Fields(l)
			out = append(out, f[2]+">"+f[3]+":"+f[4]+"@"+f[6]+":"+f[10])
		}
		return out
	}

	// Strongest junction first; non-duplicate reads before all-duplicate
	// ones, then by name; a read's records in position order.
	want := []string{"100>201:alpha@30:N", "100>201:alpha@70:N", "100>201:bravo@60:N", "100>201:dupe@40:Y", "110>205:zeta@50:N"}
	if got := rows(0); strings.Join(got, " ") != strings.Join(want, " ") {
		t.Errorf("rows = %v, want %v", got, want)
	}
	want = []string{"100>201:alpha@30:N", "100>201:alpha@70:N", "110>205:zeta@50:N"}
	if got := rows(1); strings.Join(got, " ") != strings.Join(want, " ") {
		t.Errorf("rows with cap 1 = %v, want %v", got, want)
	}
}

func TestAggregateKeepsReadsAndReview(t *testing.T) {
	j := detect.Junction{Chrom: "chr3", Donor: 100, Acceptor: 201}
	in := []detect.RegionResult{
		{Biomarker: "B", Gene: "G", DedupReads: 1, NonDedupReads: 1, Threshold: 5,
			Junctions: []detect.JunctionCount{{Junction: j, NonDedupReads: 1, DedupReads: 1}},
			Reads:     []detect.SupportRead{{Name: "a", Junction: j}}},
		{Biomarker: "B", Gene: "G", DedupReads: 1, NonDedupReads: 1, Threshold: 5,
			Junctions: []detect.JunctionCount{{Junction: j, NonDedupReads: 1, DedupReads: 1}},
			Reads:     []detect.SupportRead{{Name: "b", Junction: j}}},
	}
	out := Aggregate(in)
	if len(out[0].Reads) != 2 {
		t.Errorf("Reads = %+v, want both rows' reads", out[0].Reads)
	}
	if out[0].Detected || !out[0].NeedsReview() {
		t.Errorf("Detected=%v NeedsReview=%v, want false/true", out[0].Detected, out[0].NeedsReview())
	}

	path := filepath.Join(t.TempDir(), "out.tsv")
	if err := WriteTSV(path, testMeta, out); err != nil {
		t.Fatal(err)
	}
	b, _ := os.ReadFile(path)
	lines := strings.Split(strings.TrimSpace(string(b)), "\n")
	if f := strings.Fields(lines[3]); f[4] != "N" || f[8] != "Y" {
		t.Errorf("row = %q, want detected N and review Y", lines[3])
	}
}

func TestAggregateAndWriteSkipFraction(t *testing.T) {
	inc := func(d, a, n int) detect.InclusionCount {
		return detect.InclusionCount{InclusionJunction: bedio.InclusionJunction{Donor: d, Acceptor: a}, DedupReads: n}
	}
	in := []detect.RegionResult{
		{Biomarker: "MET_ex14", Gene: "MET", DedupReads: 19, PassReads: 1, Filtered: true, Threshold: 5,
			Inclusion: []detect.InclusionCount{inc(10, 20, 3000), inc(30, 40, 2000)}},
		{Biomarker: "MET_ex14", Gene: "MET", DedupReads: 1, PassReads: 1, Filtered: true, Threshold: 5,
			Inclusion: []detect.InclusionCount{inc(30, 40, 10)}},
		{Biomarker: "EGFRvIII", Gene: "EGFR", DedupReads: 7, Threshold: 5},
	}
	out := Aggregate(in)
	met := out[0]
	if met.PassReads != 2 || met.CallReads != 2 || met.Detected || !met.NeedsReview() {
		t.Errorf("MET: PassReads=%d CallReads=%d Detected=%v Review=%v, want 2/2/false/true", met.PassReads, met.CallReads, met.Detected, met.NeedsReview())
	}
	if len(met.Inclusion) != 2 || met.Inclusion[0].DedupReads != 3000 || met.Inclusion[1].DedupReads != 2010 {
		t.Errorf("merged Inclusion = %+v", met.Inclusion)
	}

	dir := t.TempDir()
	if err := WriteTSV(filepath.Join(dir, "o.tsv"), testMeta, out); err != nil {
		t.Fatal(err)
	}
	b, _ := os.ReadFile(filepath.Join(dir, "o.tsv"))
	lines := strings.Split(strings.TrimSpace(string(b)), "\n")
	// 2 / (2 + 2505) = 0.0798%
	if f := strings.Fields(lines[3]); strings.Join(f[9:], ",") != "2,2505.00,0.08" {
		t.Errorf("MET tail = %v, want pass 2, inclusion 2505.00, skip 0.08", f[9:])
	}
	if f := strings.Fields(lines[4]); strings.Join(f[9:], ",") != ".,.,." {
		t.Errorf("EGFRvIII tail = %v, want all '.'", f[9:])
	}

	if err := WriteJSON(filepath.Join(dir, "o.json"), testMeta, out); err != nil {
		t.Fatal(err)
	}
	var rep struct {
		Biomarkers map[string]struct {
			PassReads *int     `json:"pass_reads"`
			SkipPct   *float64 `json:"skip_pct"`
			Inclusion []struct {
				DedupReads int `json:"dedup_reads"`
			} `json:"inclusion"`
		} `json:"biomarkers"`
	}
	b, _ = os.ReadFile(filepath.Join(dir, "o.json"))
	if err := json.Unmarshal(b, &rep); err != nil {
		t.Fatal(err)
	}
	m, e := rep.Biomarkers["MET_ex14"], rep.Biomarkers["EGFRvIII"]
	if m.PassReads == nil || *m.PassReads != 2 || m.SkipPct == nil || *m.SkipPct != 0.08 || len(m.Inclusion) != 2 {
		t.Errorf("MET json = %+v", m)
	}
	if e.PassReads != nil || e.SkipPct != nil || e.Inclusion != nil {
		t.Errorf("EGFRvIII json = %+v, want nulls", e)
	}
}

// testMeta is the run information used throughout these tests.
var testMeta = Meta{GenomeBuild: "GRCh38", Version: "1.2.3"}

func TestReportsRecordVersion(t *testing.T) {
	dir := t.TempDir()
	p := filepath.Join(dir, "r")
	for name, write := range map[string]func(string) error{
		"tsv":       func(p string) error { return WriteTSV(p, testMeta, nil) },
		"junctions": func(p string) error { return WriteJunctionsTSV(p, testMeta, nil) },
		"reads":     func(p string) error { return WriteReadsTSV(p, testMeta, nil, 0) },
		"json":      func(p string) error { return WriteJSON(p, testMeta, nil) },
	} {
		if err := write(p); err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		b, err := os.ReadFile(p)
		if err != nil {
			t.Fatal(err)
		}
		want := "#genome_build: GRCh38\n#skipseek_version: 1.2.3\nbiomarker"
		if name == "json" {
			want = `"skipseek_version": "1.2.3"`
		}
		if !strings.Contains(string(b), want) {
			t.Errorf("%s = %q, want it to contain %q", name, b, want)
		}
	}
}

// failOnce fails its first write and accepts the rest, like a share that
// drops out briefly.
type failOnce struct{ failed bool }

func (f *failOnce) Write(p []byte) (int, error) {
	if !f.failed {
		f.failed = true
		return 0, errors.New("disk full")
	}
	return len(p), nil
}

func TestWriteErrorsAreReported(t *testing.T) {
	err := writeBuffered(&failOnce{}, func(w io.Writer) error {
		for range 10000 {
			_, _ = fmt.Fprintln(w, "a row whose write error is ignored")
		}
		return nil
	})
	if err == nil {
		t.Error("writeBuffered() = nil after a failed write, want an error")
	}
}
