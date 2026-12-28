// Package genome identifies which human reference genome build a run is
// against and checks a BAM's reference dictionary for consistency with it.
//
// This package does not carry per-biomarker breakpoint coordinates for
// either build - those come from the BED file (internal/bedio), including
// the built-in per-build baseline BED sets (see bedio.DefaultRegions).
// genome's only job is bookkeeping: normalizing the --genome-build flag, and
// detecting whether the input BAM was aligned against a materially
// different assembly.
package genome

import (
	"fmt"
	"strings"
)

// Build identifies a human reference genome assembly.
type Build string

const (
	GRCh37 Build = "GRCh37"
	GRCh38 Build = "GRCh38"

	// Default is the genome build assumed when --genome-build isn't set.
	Default = GRCh38
)

// ParseBuild normalizes common spellings of a genome build - "37", "38",
// "GRCh37", "grch38", "hg19", "hg38" - into a canonical Build.
func ParseBuild(s string) (Build, error) {
	switch strings.ToLower(strings.TrimSpace(s)) {
	case "37", "grch37", "hg19", "b37":
		return GRCh37, nil
	case "38", "grch38", "hg38", "b38":
		return GRCh38, nil
	default:
		return "", fmt.Errorf("genome: unrecognized genome build %q (want 37, 38, GRCh37, GRCh38, hg19, or hg38)", s)
	}
}

// referenceLengths holds each build's primary-assembly chromosome lengths
// (autosomes 1-22 plus X and Y) - the standard GRCh37/GRCh38 lengths
// published by NCBI/Ensembl/UCSC and found in essentially any GRCh37 or
// GRCh38 FASTA index (.fai) or chrom.sizes file. Used only for the
// consistency check in CheckHeader, never for coordinate math or detection
// logic.
//
// The mitochondrial contig is deliberately excluded: both builds use the
// same rCRS sequence (NC_012920.1, 16,569 bp), so its length can't
// distinguish GRCh37 from GRCh38 and would only add a spurious "mismatch"
// vector if a BAM ever carried a different MT reference for other reasons.
var referenceLengths = map[Build]map[string]int{
	GRCh37: {
		"1": 249_250_621, "2": 243_199_373, "3": 198_022_430, "4": 191_154_276,
		"5": 180_915_260, "6": 171_115_067, "7": 159_138_663, "8": 146_364_022,
		"9": 141_213_431, "10": 135_534_747, "11": 135_006_516, "12": 133_851_895,
		"13": 115_169_878, "14": 107_349_540, "15": 102_531_392, "16": 90_354_753,
		"17": 81_195_210, "18": 78_077_248, "19": 59_128_983, "20": 63_025_520,
		"21": 48_129_895, "22": 51_304_566, "X": 155_270_560, "Y": 59_373_566,
	},
	GRCh38: {
		"1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
		"5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
		"9": 138_394_717, "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
		"13": 114_364_328, "14": 107_043_718, "15": 101_991_189, "16": 90_338_345,
		"17": 83_257_441, "18": 80_373_285, "19": 58_617_616, "20": 64_444_167,
		"21": 46_709_983, "22": 50_818_468, "X": 156_040_895, "Y": 57_227_415,
	},
}

// CheckHeader compares refLengths (a BAM header's contig name -> length, as
// returned by bamscan.HeaderRefLengths) against build's known chromosome
// lengths and returns a human-readable description of every contig that's
// present in the BAM but doesn't match.
//
// CheckHeader itself never errors and doesn't decide policy - it just
// reports what it found. Callers (main.go) treat any non-empty result as a
// fatal genome build mismatch by default, since aligning against the wrong
// build silently shifts every coordinate and can produce false positive or
// false negative calls. A BAM using non-standard contig names, or missing
// every checked chromosome, yields no results - an unrecognized reference
// dictionary isn't proof of a mismatch, so it isn't treated as one.
func CheckHeader(build Build, refLengths map[string]int) []string {
	want, ok := referenceLengths[build]
	if !ok {
		return nil
	}

	var mismatches []string
	for name, wantLen := range want {
		gotLen, ok := lookupLength(refLengths, name)
		if !ok {
			continue
		}
		if gotLen != wantLen {
			mismatches = append(mismatches, fmt.Sprintf(
				"BAM contig %q is %d bp, but %s's is %d bp",
				name, gotLen, build, wantLen))
		}
	}
	return mismatches
}

// lookupLength finds name in refLengths, tolerating a "chr" prefix
// mismatch (e.g. BAM uses "7" where the table says "7", or vice versa).
func lookupLength(refLengths map[string]int, name string) (int, bool) {
	for _, c := range []string{name, "chr" + name, strings.TrimPrefix(name, "chr")} {
		if l, ok := refLengths[c]; ok {
			return l, true
		}
	}
	return 0, false
}
