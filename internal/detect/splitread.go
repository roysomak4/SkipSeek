package detect

import (
	"fmt"
	"strconv"
	"strings"

	"github.com/biogo/hts/sam"

	"github.com/roysomak4/SkipSeek/internal/bedio"
)

var saTagName = []byte("SA")

// saSegment is one aligned segment of a chimeric read: either the primary
// record's own aligned portion, or one entry from its SA optional tag.
type saSegment struct {
	rname      string
	reverse    bool
	start, end int // reference coordinates, 0-based half-open
}

// MatchesSplitRead reports whether rec supports region's skip junction via
// the soft-clip + SA-tag split-read fallback method, used when STAR
// soft-clips a read at the skip junction instead of emitting a single
// spliced (N) CIGAR op.
//
// It requires two distinct segments among {rec's own alignment} ∪ {rec's SA
// entries}, on region's chromosome and the same strand: one ending where the
// skip's intron starts and another starting where it ends, both within
// region's junction windows (see bedio.Region.JunctionWindows). That is the
// same junction an N op would have recorded, reconstructed from the split.
func MatchesSplitRead(rec *sam.Record, region bedio.Region, tolerance int) bool {
	_, ok := splitReadJunction(rec, region, tolerance)
	return ok
}

// splitReadJunction is MatchesSplitRead, also returning the reconstructed
// junction.
func splitReadJunction(rec *sam.Record, region bedio.Region, tolerance int) (Junction, bool) {
	if !isSoftClipped(rec) {
		return Junction{}, false
	}

	aux, ok := rec.Tag(saTagName)
	if !ok {
		return Junction{}, false
	}
	raw, ok := aux.Value().(string)
	if !ok {
		return Junction{}, false
	}

	saSegs, err := parseSA(raw)
	if err != nil || len(saSegs) == 0 {
		return Junction{}, false
	}

	primary := saSegment{
		rname:   region.Chrom,
		reverse: rec.Flags&sam.Reverse != 0,
		start:   rec.Start(),
		end:     rec.End(),
	}
	segments := make([]saSegment, 0, len(saSegs)+1)
	segments = append(segments, primary)
	for _, s := range saSegs {
		if bedio.ChromEqual(s.rname, region.Chrom) && s.reverse == primary.reverse {
			segments = append(segments, s)
		}
	}

	starts, ends := region.JunctionWindows(tolerance)
	for i, upstream := range segments {
		for j, downstream := range segments {
			if i != j && starts.Contains(upstream.end) && ends.Contains(downstream.start) {
				return junctionFromIntron(region.Chrom, upstream.end, downstream.start), true
			}
		}
	}
	return Junction{}, false
}

func isSoftClipped(rec *sam.Record) bool {
	for _, co := range rec.Cigar {
		if co.Type() == sam.CigarSoftClipped {
			return true
		}
	}
	return false
}

// parseSA parses a BAM SA optional tag value:
//
//	(rname,pos,strand,CIGAR,mapQ,NM;)+
//
// pos is 1-based per the SAM spec's SA tag convention; parseSA converts it
// to the 0-based coordinates used throughout this package.
func parseSA(raw string) ([]saSegment, error) {
	raw = strings.TrimSuffix(strings.TrimSpace(raw), ";")
	if raw == "" {
		return nil, nil
	}

	entries := strings.Split(raw, ";")
	segs := make([]saSegment, 0, len(entries))
	for _, entry := range entries {
		if entry == "" {
			continue
		}
		fields := strings.Split(entry, ",")
		if len(fields) < 6 {
			return nil, fmt.Errorf("detect: malformed SA entry %q", entry)
		}

		pos, err := strconv.Atoi(fields[1])
		if err != nil {
			return nil, fmt.Errorf("detect: invalid SA pos %q: %w", fields[1], err)
		}
		cigar, err := sam.ParseCigar([]byte(fields[3]))
		if err != nil {
			return nil, fmt.Errorf("detect: invalid SA cigar %q: %w", fields[3], err)
		}
		refLen, _ := cigar.Lengths()

		segs = append(segs, saSegment{
			rname:   fields[0],
			reverse: fields[2] == "-",
			start:   pos - 1,
			end:     pos - 1 + refLen,
		})
	}
	return segs, nil
}
