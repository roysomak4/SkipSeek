package bamscan_test

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"sync"
	"testing"

	"github.com/biogo/hts/bam"
	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bamscan"
	"github.com/roysomak4/SkipSeek/internal/bedio"
)

// buildBAM writes recs (must already be in coordinate-sorted order) to a
// BAM+BAI pair under dir and returns the BAM path. header must already
// reference the same *sam.Reference values used to build recs (see
// newHeader), since sam.Reference IDs are only assigned once a reference is
// attached to a Header.
func buildBAM(t *testing.T, dir string, header *sam.Header, recs []*sam.Record) string {
	t.Helper()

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
		t.Fatalf("closing bam file: %v", err)
	}

	// Re-read the BAM we just wrote to build its BAI index, mirroring
	// bam.ExampleIndex_Add.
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

// newHeader builds a single-reference header, assigning ref its reference
// ID as a side effect so it can then be used to build sam.Records.
func newHeader(t *testing.T, ref *sam.Reference) *sam.Header {
	t.Helper()
	header, err := sam.NewHeader(nil, []*sam.Reference{ref})
	if err != nil {
		t.Fatalf("sam.NewHeader() error = %v", err)
	}
	header.SortOrder = sam.Coordinate
	return header
}

func mustRecord(t *testing.T, name string, ref *sam.Reference, pos int, mapq byte, flags sam.Flags, ops []sam.CigarOp) *sam.Record {
	t.Helper()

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

	r, err := sam.NewRecord(name, ref, nil, pos, -1, 0, mapq, ops, seq, qual, nil)
	if err != nil {
		t.Fatalf("sam.NewRecord(%s) error = %v", name, err)
	}
	r.Flags = flags
	return r
}

func TestScannerQuery(t *testing.T) {
	ref, err := sam.NewReference("chr7", "", "", 1_000_000, nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference() error = %v", err)
	}
	header := newHeader(t, ref)

	// Junction-spanning read: 100-120 (M), 120-220 (N, len 100), 220-230 (M).
	spanning := mustRecord(t, "spanning", ref, 100, 60, 0, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	})
	// Duplicate-flagged copy of the same junction-spanning read.
	spanningDup := mustRecord(t, "spanning-dup", ref, 100, 60, sam.Duplicate, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	})
	// Low MAPQ copy - should be filtered out by the mapq cutoff.
	lowMapQ := mustRecord(t, "lowmapq", ref, 100, 1, 0, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	})
	// Supplementary alignment - should always be filtered out.
	supplementary := mustRecord(t, "supp", ref, 100, 60, sam.Supplementary, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 20),
		sam.NewCigarOp(sam.CigarSkipped, 100),
		sam.NewCigarOp(sam.CigarMatch, 10),
	})
	// Unrelated read far from the region - shouldn't be fetched at all.
	distant := mustRecord(t, "distant", ref, 500_000, 60, 0, []sam.CigarOp{
		sam.NewCigarOp(sam.CigarMatch, 50),
	})

	recs := []*sam.Record{spanning, spanningDup, lowMapQ, supplementary, distant}

	dir := t.TempDir()
	bamPath := buildBAM(t, dir, header, recs)

	scanner, err := bamscan.Open(bamPath, 30, 50)
	if err != nil {
		t.Fatalf("bamscan.Open() error = %v", err)
	}
	defer scanner.Close()

	region := bedio.Region{Chrom: "chr7", Start: 120, End: 220, Biomarker: "METex14", Threshold: 1}
	got, err := scanner.Query(region)
	if err != nil {
		t.Fatalf("Query() error = %v", err)
	}

	names := make(map[string]bool, len(got))
	for _, r := range got {
		names[r.Name] = true
	}

	for _, want := range []string{"spanning", "spanning-dup"} {
		if !names[want] {
			t.Errorf("Query() missing expected record %q; got %v", want, names)
		}
	}
	for _, unwanted := range []string{"lowmapq", "supp"} {
		if names[unwanted] {
			t.Errorf("Query() unexpectedly returned filtered-out record %q", unwanted)
		}
	}
	if len(got) != 2 {
		t.Errorf("Query() returned %d records, want 2 (got %v)", len(got), names)
	}
}

func TestScannerQueryUnknownChrom(t *testing.T) {
	ref, err := sam.NewReference("chr7", "", "", 1_000_000, nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference() error = %v", err)
	}
	header := newHeader(t, ref)
	dir := t.TempDir()
	bamPath := buildBAM(t, dir, header, nil)

	scanner, err := bamscan.Open(bamPath, 0, 0)
	if err != nil {
		t.Fatalf("bamscan.Open() error = %v", err)
	}
	defer scanner.Close()

	_, err = scanner.Query(bedio.Region{Chrom: "chrZZ", Start: 0, End: 10})
	if err == nil {
		t.Error("Query() with unknown chromosome, want error, got nil")
	}
}

func TestDuplicatesMarked(t *testing.T) {
	tests := []struct {
		name   string
		header string
		want   bool
	}{
		{"no @PG lines", "@HD\tVN:1.6\tSO:coordinate\n", false},
		{"aligner and sort only", "@HD\tVN:1.6\tSO:coordinate\n@PG\tID:STAR\tPN:STAR\n@PG\tID:samtools\tPN:samtools\tPP:STAR\tCL:samtools sort\n", false},
		{"sambamba markdup (no PN)", "@HD\tVN:1.6\tSO:coordinate\n@PG\tID:sambamba\tCL:markdup -t 8 in.bam out.bam\n", true},
		{"Picard MarkDuplicates", "@HD\tVN:1.6\tSO:coordinate\n@PG\tID:MarkDuplicates\tPN:MarkDuplicates\n", true},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			// A Reference can belong to only one Header.
			chr7, err := sam.NewReference("chr7", "", "", 1_000_000, nil, nil)
			if err != nil {
				t.Fatalf("sam.NewReference() error = %v", err)
			}
			header, err := sam.NewHeader([]byte(tt.header), []*sam.Reference{chr7})
			if err != nil {
				t.Fatalf("sam.NewHeader() error = %v", err)
			}
			bamPath := buildBAM(t, t.TempDir(), header, nil)

			got, err := bamscan.DuplicatesMarked(bamPath)
			if err != nil {
				t.Fatalf("DuplicatesMarked() error = %v", err)
			}
			if got != tt.want {
				t.Errorf("DuplicatesMarked() = %v, want %v", got, tt.want)
			}
		})
	}
}

// TestSharedIndexConcurrentScans runs Scan from several Scanners sharing one
// Index at once (run with -race to check the sharing) and checks each sees
// what Query sees.
func TestSharedIndexConcurrentScans(t *testing.T) {
	ref, err := sam.NewReference("chr7", "", "", 1_000_000, nil, nil)
	if err != nil {
		t.Fatalf("sam.NewReference() error = %v", err)
	}
	header := newHeader(t, ref)
	m := func(n int) sam.CigarOp { return sam.NewCigarOp(sam.CigarMatch, n) }
	var recs []*sam.Record
	for i, pos := range []int{100, 110, 120, 200_000, 200_010, 400_000} {
		recs = append(recs, mustRecord(t, fmt.Sprintf("r%d", i), ref, pos, 60, 0, []sam.CigarOp{m(50)}))
	}
	bamPath := buildBAM(t, t.TempDir(), header, recs)

	idx, err := bamscan.LoadIndex(bamPath)
	if err != nil {
		t.Fatalf("LoadIndex() error = %v", err)
	}
	regions := []bedio.Region{
		{Chrom: "chr7", Start: 100, End: 200},
		{Chrom: "chr7", Start: 200_000, End: 200_100},
		{Chrom: "chr7", Start: 400_000, End: 400_100},
		{Chrom: "chr7", Start: 700_000, End: 700_100},
	}

	ref0, err := bamscan.Open(bamPath, 0, 50)
	if err != nil {
		t.Fatalf("Open() error = %v", err)
	}
	defer ref0.Close()
	want := make([]int, len(regions))
	for i, r := range regions {
		got, err := ref0.Query(r)
		if err != nil {
			t.Fatalf("Query() error = %v", err)
		}
		want[i] = len(got)
	}

	// Open every Scanner first, then release them together, so their first
	// queries overlap.
	scanners := make([]*bamscan.Scanner, 4)
	for w := range scanners {
		s, err := bamscan.OpenWithIndex(bamPath, idx, 0, 50)
		if err != nil {
			t.Fatalf("OpenWithIndex() error = %v", err)
		}
		defer s.Close()
		scanners[w] = s
	}
	start := make(chan struct{})
	var wg sync.WaitGroup
	for _, s := range scanners {
		wg.Add(1)
		go func() {
			defer wg.Done()
			<-start
			for i, r := range regions {
				n := 0
				if err := s.Scan(r, func(*sam.Record) { n++ }); err != nil {
					t.Errorf("Scan() error = %v", err)
					return
				}
				if n != want[i] {
					t.Errorf("region %d: Scan saw %d records, Query %d", i, n, want[i])
				}
			}
		}()
	}
	close(start)
	wg.Wait()
}
