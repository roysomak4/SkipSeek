package version

import (
	"regexp"
	"runtime/debug"
	"testing"
)

func TestNumberIsPlainSemver(t *testing.T) {
	if !regexp.MustCompile(`^(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)$`).MatchString(Number()) {
		t.Errorf("VERSION = %q, want X.Y.Z", Number())
	}
}

func TestParseBuild(t *testing.T) {
	info := func(mainVersion, revision, modified string) *debug.BuildInfo {
		i := &debug.BuildInfo{Main: debug.Module{Version: mainVersion}}
		if revision != "" {
			i.Settings = []debug.BuildSetting{{Key: "vcs.revision", Value: revision}, {Key: "vcs.modified", Value: modified}}
		}
		return i
	}
	tests := []struct {
		name    string
		info    *debug.BuildInfo
		release bool
		want    build
		wantDev string
	}{
		{"development build", info("(devel)", "0123456789", "false"), false, build{commit: "0123456"}, "1.2.0-dev+0123456"},
		{"uncommitted changes", info("(devel)", "0123456789", "true"), false, build{commit: "0123456", modified: true}, "1.2.0-dev+0123456.modified"},
		{"no commit information", info("(devel)", "", ""), false, build{}, "1.2.0-dev"},
		{"release workflow", info("(devel)", "0123456789", "false"), true, build{release: true, commit: "0123456"}, ""},
		{"go install of the released tag", info("v1.2.0", "", ""), false, build{release: true}, ""},
		{"go install of another version", info("v1.1.0", "", ""), false, build{}, "1.2.0-dev"},
	}
	for _, tt := range tests {
		got := parseBuild(tt.info, tt.release, "1.2.0")
		if got != tt.want {
			t.Errorf("%s: parseBuild = %+v, want %+v", tt.name, got, tt.want)
		}
		if tt.wantDev != "" && devString("1.2.0", got) != tt.wantDev {
			t.Errorf("%s: devString = %q, want %q", tt.name, devString("1.2.0", got), tt.wantDev)
		}
	}
}
