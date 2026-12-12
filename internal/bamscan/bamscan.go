// Package bamscan owns all interaction with the BAM/BAI library: opening an
// indexed BAM, running region queries, and applying the read-level filters
// (unmapped, secondary/supplementary, MAPQ) that both detection methods in
// package detect share before any CIGAR/SA-tag logic runs.
package bamscan

import (
	"errors"
	"fmt"
	"os"
	"strings"

	"github.com/biogo/hts/bam"
	"github.com/biogo/hts/bgzf/index"
	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
)

// Scanner performs indexed region queries against a single BAM file.
//
// A Scanner is not safe for concurrent use: the underlying bam.Reader seeks
// on every query. Callers that want to scan regions concurrently should open
// one Scanner per goroutine (see internal/config's -threads flag) rather
// than share one.
type Scanner struct {
	f          *os.File
	reader     *bam.Reader
	idx        *bam.Index
	mapqCutoff int
	padding    int
}

// Open opens bamPath and its companion BAI index (bamPath+".bai", or
// bamPath with its ".bam" suffix replaced by ".bai") for indexed queries.
func Open(bamPath string, mapqCutoff, padding int) (*Scanner, error) {
	f, err := os.Open(bamPath)
	if err != nil {
		return nil, fmt.Errorf("bamscan: %w", err)
	}

	reader, err := bam.NewReader(f, 1)
	if err != nil {
		f.Close()
		return nil, fmt.Errorf("bamscan: %s: %w", bamPath, err)
	}

	idxPath := findIndex(bamPath)
	if idxPath == "" {
		f.Close()
		return nil, fmt.Errorf("bamscan: %s: no .bai index found (looked for %s.bai and *.bai alongside the BAM)", bamPath, bamPath)
	}
	idxFile, err := os.Open(idxPath)
	if err != nil {
		f.Close()
		return nil, fmt.Errorf("bamscan: %w", err)
	}
	defer idxFile.Close()

	idx, err := bam.ReadIndex(idxFile)
	if err != nil {
		f.Close()
		return nil, fmt.Errorf("bamscan: reading index %s: %w", idxPath, err)
	}

	return &Scanner{f: f, reader: reader, idx: idx, mapqCutoff: mapqCutoff, padding: padding}, nil
}

func findIndex(bamPath string) string {
	candidates := []string{
		bamPath + ".bai",
		strings.TrimSuffix(bamPath, ".bam") + ".bai",
	}
	for _, c := range candidates {
		if _, err := os.Stat(c); err == nil {
			return c
		}
	}
	return ""
}

// Close releases the Scanner's file handles.
func (s *Scanner) Close() error {
	return s.f.Close()
}

// HeaderRefLengths opens bamPath just far enough to read its header and
// returns a map of reference contig name to length. Unlike Open, this does
// not require a BAI index - it's used for the genome.CheckHeader advisory
// build sanity check, which should run once up front regardless of how
// many BED regions are being scanned.
func HeaderRefLengths(bamPath string) (map[string]int, error) {
	f, err := os.Open(bamPath)
	if err != nil {
		return nil, fmt.Errorf("bamscan: %w", err)
	}
	defer f.Close()

	reader, err := bam.NewReader(f, 1)
	if err != nil {
		return nil, fmt.Errorf("bamscan: %s: %w", bamPath, err)
	}

	refs := reader.Header().Refs()
	lengths := make(map[string]int, len(refs))
	for _, ref := range refs {
		lengths[ref.Name()] = ref.Len()
	}
	return lengths, nil
}

// DuplicatesMarked reports whether bamPath's header records a
// duplicate-marking step (an @PG line from Picard/GATK MarkDuplicates,
// sambamba or samtools markdup, biobambam bammarkduplicates, or similar).
// Without one, no read carries FLAG 0x400 and dedup counts silently equal
// non-dedup counts. Like HeaderRefLengths, it needs no BAI index.
func DuplicatesMarked(bamPath string) (bool, error) {
	f, err := os.Open(bamPath)
	if err != nil {
		return false, fmt.Errorf("bamscan: %w", err)
	}
	defer f.Close()

	reader, err := bam.NewReader(f, 1)
	if err != nil {
		return false, fmt.Errorf("bamscan: %s: %w", bamPath, err)
	}

	for _, p := range reader.Header().Progs() {
		text := strings.ToLower(p.UID() + " " + p.Name() + " " + p.Command())
		if strings.Contains(text, "markdup") || strings.Contains(text, "markduplicates") {
			return true, nil
		}
	}
	return false, nil
}

// Query returns the primary, mapped, MAPQ-passing alignment records
// overlapping region's junction span (see bedio.Region.QuerySpan), widened by the Scanner's padding on each side.
//
// Secondary and supplementary alignments are always excluded: both
// detection methods in package detect (CIGAR N-gap and SA-tag split-read)
// operate on the primary record only, using its SA optional field to reason
// about the other segment of a chimeric alignment without needing to fetch
// the supplementary record itself.
func (s *Scanner) Query(region bedio.Region) ([]*sam.Record, error) {
	ref, err := s.findReference(region.Chrom)
	if err != nil {
		return nil, err
	}

	spanBeg, spanEnd := region.QuerySpan()
	beg := spanBeg - s.padding
	if beg < 0 {
		beg = 0
	}
	end := spanEnd + s.padding

	chunks, err := s.idx.Chunks(ref, beg, end)
	if err != nil {
		if errors.Is(err, index.ErrInvalid) || errors.Is(err, index.ErrNoReference) {
			// No reads indexed anywhere near this reference/region -
			// unremarkable for a sparse, targeted hybrid-capture BAM.
			return nil, nil
		}
		return nil, fmt.Errorf("bamscan: querying %s:%d-%d: %w", region.Chrom, beg, end, err)
	}
	if len(chunks) == 0 {
		// NewIterator treats an empty (but non-nil-typed) chunk list as
		// "no bound, read from wherever the reader currently is" - not
		// "zero records" - so we must short-circuit here ourselves rather
		// than let it fall through to NewIterator.
		return nil, nil
	}

	it, err := bam.NewIterator(s.reader, chunks)
	if err != nil {
		return nil, fmt.Errorf("bamscan: %w", err)
	}
	defer it.Close()

	var records []*sam.Record
	for it.Next() {
		rec := it.Record()
		if rec.Flags&sam.Unmapped != 0 {
			continue
		}
		if rec.Flags&(sam.Secondary|sam.Supplementary) != 0 {
			continue
		}
		if int(rec.MapQ) < s.mapqCutoff {
			continue
		}
		records = append(records, rec)
	}
	if err := it.Error(); err != nil {
		return nil, fmt.Errorf("bamscan: reading %s:%d-%d: %w", region.Chrom, beg, end, err)
	}

	return records, nil
}

// findReference looks up chrom in the BAM header (see bedio.ChromEqual for
// the chr-prefix tolerance applied).
func (s *Scanner) findReference(chrom string) (*sam.Reference, error) {
	for _, r := range s.reader.Header().Refs() {
		if bedio.ChromEqual(r.Name(), chrom) {
			return r, nil
		}
	}
	return nil, fmt.Errorf("bamscan: reference %q not found in BAM header", chrom)
}
