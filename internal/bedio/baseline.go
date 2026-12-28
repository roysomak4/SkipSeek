package bedio

import (
	"bytes"
	"embed"
	"fmt"

	"github.com/roysomak4/SkipSeek/internal/genome"
)

//go:embed baseline/grch38.bed
var baselineFS embed.FS

// baselinePaths maps each genome build to its embedded baseline BED file.
// A build with no entry here has no built-in baseline yet - HasBaseline
// reports false and Baseline returns an error, rather than silently
// substituting another build's coordinates.
//
// Currently covers CTNNB1, EGFR, and MET for GRCh38 only. AR is not yet
// included (coordinates pending), and there is no GRCh37 baseline yet.
var baselinePaths = map[genome.Build]string{
	genome.GRCh38: "baseline/grch38.bed",
}

// HasBaseline reports whether a built-in default region set exists for
// build.
func HasBaseline(build genome.Build) bool {
	_, ok := baselinePaths[build]
	return ok
}

// Baseline returns the built-in default regions for build - the app's
// baseline biomarker BED, used when the user doesn't supply their own --bed
// file. It errors if no baseline exists yet for build; check HasBaseline
// first to give a clearer error message earlier (e.g. at flag-parsing
// time).
func Baseline(build genome.Build) ([]Region, error) {
	path, ok := baselinePaths[build]
	if !ok {
		return nil, fmt.Errorf("bedio: no built-in baseline BED for %s", build)
	}

	raw, err := baselineFS.ReadFile(path)
	if err != nil {
		return nil, fmt.Errorf("bedio: reading embedded baseline for %s: %w", build, err)
	}

	regions, err := parse(bytes.NewReader(raw))
	if err != nil {
		return nil, fmt.Errorf("bedio: parsing embedded baseline for %s: %w", build, err)
	}
	return regions, nil
}
