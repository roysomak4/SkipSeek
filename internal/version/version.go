// Package version reports which SkipSeek version a binary is. The number
// comes from the VERSION file in this directory, compiled in by go:embed, so
// every build carries it however it was built; the commit comes from the
// build information the Go toolchain records.
package version

import (
	_ "embed"
	"runtime/debug"
	"strings"
)

//go:embed VERSION
var number string

// release is set to "true" by the release workflow's linker flags
// (make dist RELEASE=1). Any other build reports itself as a -dev build.
var release string

// Number is the version in the VERSION file, e.g. "1.2.0".
func Number() string {
	return strings.TrimSpace(number)
}

// String is the version recorded in reports: "1.2.0" for a released build,
// else "1.2.0-dev+<commit>", with ".modified" appended when built from a
// tree with uncommitted changes.
func String() string {
	b := readBuild()
	if b.release {
		return Number()
	}
	return devString(Number(), b)
}

// Long is the --version text: String plus the commit of a released build.
func Long() string {
	b := readBuild()
	if b.release && b.commit != "" {
		return Number() + " (commit " + b.commit + ")"
	}
	return String()
}

func devString(number string, b build) string {
	s := number + "-dev"
	if b.commit != "" {
		s += "+" + b.commit
		if b.modified {
			s += ".modified"
		}
	}
	return s
}

// build is what is known about how the running binary was built.
type build struct {
	release  bool
	commit   string // short hash, "" if unknown
	modified bool   // built with uncommitted changes
}

func readBuild() build {
	info, ok := debug.ReadBuildInfo()
	if !ok {
		return build{release: release == "true"}
	}
	return parseBuild(info, release == "true", Number())
}

// parseBuild also treats a build of exactly the released module version
// (go install ...@v1.2.0) as released.
func parseBuild(info *debug.BuildInfo, release bool, number string) build {
	b := build{release: release || info.Main.Version == "v"+number}
	for _, s := range info.Settings {
		switch s.Key {
		case "vcs.revision":
			b.commit = s.Value[:min(7, len(s.Value))]
		case "vcs.modified":
			b.modified = s.Value == "true"
		}
	}
	return b
}
