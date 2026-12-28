package main

import (
	"errors"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/biogo/hts/bam"
	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/genome"
)

// chr7Len and chr3Len return each build's real chromosome length, so tests
// that exercise the genome-build hard-stop check see a BAM that genuinely
// looks like the claimed build (or genuinely doesn't, for mismatch tests).
func chr7Len(build genome.Build) int {
	if build == genome.GRCh37 {
		return 159_138_663
	}
	return 159_345_973
}

func chr3Len(build genome.Build) int {
	if build == genome.GRCh37 {
		return 198_022_430
	}
	return 198_295_559
}

// buildTestBAM writes a small coordinate-sorted BAM+BAI covering two
// references, chr7 (MET) and chr3 (CTNNB1), with chromosome lengths for the
// given build, and returns the BAM path.
func buildTestBAM(t *testing.T, dir string, build genome.Build) string {
	t.Helper()

	chr7, err := sam.NewReference("chr7", "", "", chr7Len(build), nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference(chr7) error = %v", err)
	}
	chr3, err := sam.NewReference("chr3", "", "", chr3Len(build), nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference(chr3) error = %v", err)
	}
	header, err := sam.NewHeader(nil, []*sam.Reference{chr7, chr3})
	if err != nil {
		t.Fatalf("sam.NewHeader() error = %v", err)
	}
	header.SortOrder = sam.Coordinate

	mkRecord := func(name string, ref *sam.Reference, pos int, flags sam.Flags, ops []sam.CigarOp) *sam.Record {
		queryLen := 0
		for _, co := range ops {
			queryLen += co.Len() * co.Type().Consumes().Query
		}
		seq := make([]byte, queryLen)
		qual := make([]byte, queryLen)
		for i := range seq {
			seq[i] = 'A'
			qual[i] = 30
		}
		r, err := sam.NewRecord(name, ref, nil, pos, -1, 0, 60, ops, seq, qual, nil)
		if err != nil {
			t.Fatalf("sam.NewRecord(%s) error = %v", name, err)
		}
		r.Flags = flags
		return r
	}

	spanOps := []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	}

	var recs []*sam.Record
	// chr7: 6 independent junction-spanning reads for METex14 - above the
	// BED's threshold of 5 for this region.
	for i := 0; i < 6; i++ {
		recs = append(recs, mkRecord("met-"+string(rune('a'+i)), chr7, 100, 0, spanOps))
	}
	// chr3: only 2 junction-spanning reads for CTNNB1ex3 - below its
	// threshold of 5.
	for i := 0; i < 2; i++ {
		recs = append(recs, mkRecord("ctnnb1-"+string(rune('a'+i)), chr3, 100, 0, spanOps))
	}

	bamPath := filepath.Join(dir, "test.bam")
	f, err := os.Create(bamPath)
	if err != nil {
		t.Fatalf("os.Create() error = %v", err)
	}
	w, err := bam.NewWriter(f, header, 1)
	if err != nil {
		t.Fatalf("bam.NewWriter() error = %v", err)
	}
	for _, r := range recs {
		if err := w.Write(r); err != nil {
			t.Fatalf("Write() error = %v", err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatalf("Writer.Close() error = %v", err)
	}
	if err := f.Close(); err != nil {
		t.Fatalf("closing bam: %v", err)
	}

	rf, err := os.Open(bamPath)
	if err != nil {
		t.Fatalf("os.Open() error = %v", err)
	}
	defer rf.Close()
	br, err := bam.NewReader(rf, 1)
	if err != nil {
		t.Fatalf("bam.NewReader() error = %v", err)
	}
	var idx bam.Index
	for {
		r, err := br.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			t.Fatalf("Read() error = %v", err)
		}
		if err := idx.Add(r, br.LastChunk()); err != nil {
			t.Fatalf("Index.Add() error = %v", err)
		}
	}
	idxFile, err := os.Create(bamPath + ".bai")
	if err != nil {
		t.Fatalf("os.Create() error = %v", err)
	}
	defer idxFile.Close()
	if err := bam.WriteIndex(idxFile, &idx); err != nil {
		t.Fatalf("bam.WriteIndex() error = %v", err)
	}

	return bamPath
}

func TestRunEndToEnd(t *testing.T) {
	dir := t.TempDir()
	bamPath := buildTestBAM(t, dir, genome.GRCh38)

	bedPath := filepath.Join(dir, "regions.bed")
	bedContent := "chr7\t120\t220\tMETex14\tMET;NM_000245.4\t5\n" +
		"chr3\t120\t220\tCTNNB1ex3\tCTNNB1;NM_001904.4\t5\n"
	if err := os.WriteFile(bedPath, []byte(bedContent), 0o644); err != nil {
		t.Fatalf("WriteFile() error = %v", err)
	}

	outPrefix := filepath.Join(dir, "out")
	err := run([]string{
		"--bam", bamPath,
		"--bed", bedPath,
		"--out", outPrefix,
		"--threads", "2",
	})
	if err != nil {
		t.Fatalf("run() error = %v", err)
	}

	tsv, err := os.ReadFile(outPrefix + ".tsv")
	if err != nil {
		t.Fatalf("reading tsv: %v", err)
	}
	tsvStr := string(tsv)

	wantRow := func(fields ...string) bool {
		for _, line := range strings.Split(tsvStr, "\n") {
			ok := true
			for _, f := range fields {
				if !strings.Contains(line, f) {
					ok = false
					break
				}
			}
			if ok {
				return true
			}
		}
		return false
	}

	if !wantRow("METex14", "MET", "6", "Y") {
		t.Errorf("expected METex14 detected row (6/6, Y), got:\n%s", tsvStr)
	}
	if !wantRow("CTNNB1ex3", "CTNNB1", "2", "N") {
		t.Errorf("expected CTNNB1ex3 undetected row (2/2, N), got:\n%s", tsvStr)
	}
	if !strings.Contains(tsvStr, "#genome_build: GRCh38") {
		t.Errorf("expected default genome build GRCh38 in tsv, got:\n%s", tsvStr)
	}

	jsonBytes, err := os.ReadFile(outPrefix + ".json")
	if err != nil {
		t.Fatalf("reading json: %v", err)
	}
	if !strings.Contains(string(jsonBytes), `"METex14"`) {
		t.Errorf("json missing METex14 key:\n%s", jsonBytes)
	}
	if !strings.Contains(string(jsonBytes), `"genome_build": "GRCh38"`) {
		t.Errorf("expected default genome build GRCh38 in json, got:\n%s", jsonBytes)
	}
}

func TestRunGenomeBuildFlag(t *testing.T) {
	dir := t.TempDir()
	bamPath := buildTestBAM(t, dir, genome.GRCh37)

	bedPath := filepath.Join(dir, "regions.bed")
	if err := os.WriteFile(bedPath, []byte("chr7\t120\t220\tMETex14\tMET;NM_000245.4\t5\n"), 0o644); err != nil {
		t.Fatalf("WriteFile() error = %v", err)
	}

	outPrefix := filepath.Join(dir, "out")
	err := run([]string{
		"--bam", bamPath,
		"--bed", bedPath,
		"--out", outPrefix,
		"--genome-build", "37",
	})
	if err != nil {
		t.Fatalf("run() error = %v", err)
	}

	jsonBytes, err := os.ReadFile(outPrefix + ".json")
	if err != nil {
		t.Fatalf("reading json: %v", err)
	}
	if !strings.Contains(string(jsonBytes), `"genome_build": "GRCh37"`) {
		t.Errorf("expected genome build GRCh37 in json, got:\n%s", jsonBytes)
	}
}

// buildBaselineShapedBAM writes a GRCh38-shaped BAM+BAI with 6 independent
// reads carrying the real MET_ex14 baseline skip junction (intron
// chr7:116771654-116774880, from internal/bedio/baseline/grch38.bed), and
// no reads anywhere near the CTNNB1/EGFR baseline junctions.
func buildBaselineShapedBAM(t *testing.T, dir string) string {
	t.Helper()

	chr7, err := sam.NewReference("chr7", "", "", chr7Len(genome.GRCh38), nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference(chr7) error = %v", err)
	}
	chr3, err := sam.NewReference("chr3", "", "", chr3Len(genome.GRCh38), nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference(chr3) error = %v", err)
	}
	header, err := sam.NewHeader(nil, []*sam.Reference{chr7, chr3})
	if err != nil {
		t.Fatalf("sam.NewHeader() error = %v", err)
	}
	header.SortOrder = sam.Coordinate

	const (
		intronStart = 116771654
		intronEnd   = 116774880
		metPos      = intronStart - 20 // 20bp of exon 13 before the junction
	)

	var recs []*sam.Record

	// A plain, non-junction read comes first in MET's 16kb BAI window.
	// bam.Index.Add records each window's linear-index offset as that of
	// the window's second record rather than its first, so region queries
	// against an index built here skip the first record in every window (a
	// real `samtools index` of the same BAM does not). This sacrificial read
	// absorbs that, keeping all 6 junction reads visible.
	anchor, err := sam.NewRecord("anchor", chr7, nil, metPos-100, -1, 0, 60,
		[]sam.CigarOp{sam.NewCigarOp(sam.CigarMatch, 30)}, make([]byte, 30), make([]byte, 30), nil)
	if err != nil {
		t.Fatalf("sam.NewRecord(anchor) error = %v", err)
	}
	recs = append(recs, anchor)

	for i := 0; i < 6; i++ {
		spanOps := []sam.CigarOp{
			sam.NewCigarOp(sam.CigarMatch, 20),
			sam.NewCigarOp(sam.CigarSkipped, intronEnd-intronStart),
			sam.NewCigarOp(sam.CigarMatch, 10),
		}

		queryLen := 0
		for _, co := range spanOps {
			queryLen += co.Len() * co.Type().Consumes().Query
		}
		seq := make([]byte, queryLen)
		qual := make([]byte, queryLen)
		for j := range seq {
			seq[j] = 'A'
			qual[j] = 30
		}
		r, err := sam.NewRecord("met-"+string(rune('a'+i)), chr7, nil, metPos, -1, 0, 60, spanOps, seq, qual, nil)
		if err != nil {
			t.Fatalf("sam.NewRecord() error = %v", err)
		}
		recs = append(recs, r)
	}

	bamPath := filepath.Join(dir, "baseline.bam")
	f, err := os.Create(bamPath)
	if err != nil {
		t.Fatalf("os.Create() error = %v", err)
	}
	w, err := bam.NewWriter(f, header, 1)
	if err != nil {
		t.Fatalf("bam.NewWriter() error = %v", err)
	}
	for _, r := range recs {
		if err := w.Write(r); err != nil {
			t.Fatalf("Write() error = %v", err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatalf("Writer.Close() error = %v", err)
	}
	if err := f.Close(); err != nil {
		t.Fatalf("closing bam: %v", err)
	}

	rf, err := os.Open(bamPath)
	if err != nil {
		t.Fatalf("os.Open() error = %v", err)
	}
	defer rf.Close()
	br, err := bam.NewReader(rf, 1)
	if err != nil {
		t.Fatalf("bam.NewReader() error = %v", err)
	}
	var idx bam.Index
	for {
		r, err := br.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			t.Fatalf("Read() error = %v", err)
		}
		if err := idx.Add(r, br.LastChunk()); err != nil {
			t.Fatalf("Index.Add() error = %v", err)
		}
	}
	idxFile, err := os.Create(bamPath + ".bai")
	if err != nil {
		t.Fatalf("os.Create() error = %v", err)
	}
	defer idxFile.Close()
	if err := bam.WriteIndex(idxFile, &idx); err != nil {
		t.Fatalf("bam.WriteIndex() error = %v", err)
	}

	return bamPath
}

func TestRunUsesBaselineWhenBedOmitted(t *testing.T) {
	dir := t.TempDir()
	bamPath := buildBaselineShapedBAM(t, dir)
	outPrefix := filepath.Join(dir, "out")

	// No --bed: should fall back to the built-in GRCh38 baseline.
	err := run([]string{"--bam", bamPath, "--out", outPrefix})
	if err != nil {
		t.Fatalf("run() error = %v", err)
	}

	jsonBytes, err := os.ReadFile(outPrefix + ".json")
	if err != nil {
		t.Fatalf("reading json: %v", err)
	}
	jsonStr := string(jsonBytes)

	for _, biomarker := range []string{"MET_ex14", "EGFRvIII", "CTNNB1_ex3_skip"} {
		if !strings.Contains(jsonStr, `"`+biomarker+`"`) {
			t.Errorf("baseline output missing biomarker %q:\n%s", biomarker, jsonStr)
		}
	}
	if strings.Contains(jsonStr, `"AR"`) {
		t.Errorf("baseline output unexpectedly includes AR:\n%s", jsonStr)
	}
	if !strings.Contains(jsonStr, `"dedup_reads": 6`) {
		t.Errorf("expected MET_ex14 to have 6 dedup reads from the baseline junction, got:\n%s", jsonStr)
	}

	// The junction breakdown reports the canonical MET exon 13 -> exon 15
	// junction in 1-based coordinates.
	junctions, err := os.ReadFile(outPrefix + ".junctions.tsv")
	if err != nil {
		t.Fatalf("reading junctions tsv: %v", err)
	}
	var rows []string
	for _, line := range strings.Split(strings.TrimSpace(string(junctions)), "\n")[3:] {
		rows = append(rows, strings.Join(strings.Fields(line), ","))
	}
	if len(rows) != 1 || rows[0] != "MET_ex14,MET,chr7,116771654,116774881,Y,6,6,6" {
		t.Errorf("junction rows = %v, want the single canonical MET junction, all 6 reads passing MET's read rule (20/10 bp anchors, no NM tag)", rows)
	}

	// The reads file lists the records behind that junction, in the BAM's
	// own contig naming.
	reads, err := os.ReadFile(outPrefix + ".reads.tsv")
	if err != nil {
		t.Fatalf("reading reads tsv: %v", err)
	}
	readRows := strings.Split(strings.TrimSpace(string(reads)), "\n")[3:]
	if len(readRows) < 6 {
		t.Errorf("reads tsv has %d rows, want at least the 6 supporting reads:\n%s", len(readRows), reads)
	}
	for _, row := range readRows {
		if f := strings.Fields(row); f[0] != "MET_ex14" || f[2] != "116771654" || f[3] != "116774881" {
			t.Errorf("unexpected reads row %q", row)
		}
	}
}

func TestRunGenomeBuildMismatchIsFatal(t *testing.T) {
	dir := t.TempDir()
	// BAM is really GRCh38-shaped, but we tell the tool it's GRCh37.
	bamPath := buildTestBAM(t, dir, genome.GRCh38)

	bedPath := filepath.Join(dir, "regions.bed")
	if err := os.WriteFile(bedPath, []byte("chr7\t120\t220\tMETex14\tMET;NM_000245.4\t5\n"), 0o644); err != nil {
		t.Fatalf("WriteFile() error = %v", err)
	}
	outPrefix := filepath.Join(dir, "out")

	err := run([]string{"--bam", bamPath, "--bed", bedPath, "--out", outPrefix, "--genome-build", "37"})
	if err == nil {
		t.Fatal("run() with mismatched genome build succeeded, want a fatal error")
	}
	if !strings.Contains(err.Error(), "genome build mismatch") {
		t.Errorf("run() error = %v, want it to mention a genome build mismatch", err)
	}
	if _, statErr := os.Stat(outPrefix + ".tsv"); statErr == nil {
		t.Error("expected no report to be written when the genome build check fails")
	}

	// --ignore-genome-build-mismatch should downgrade this to a warning and
	// let the run complete.
	err = run([]string{
		"--bam", bamPath, "--bed", bedPath, "--out", outPrefix,
		"--genome-build", "37", "--ignore-genome-build-mismatch",
	})
	if err != nil {
		t.Errorf("run() with --ignore-genome-build-mismatch error = %v, want nil", err)
	}
}
