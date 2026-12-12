package logx

import "testing"

func TestFormatMsg(t *testing.T) {
	tests := []struct {
		name    string
		icon    string
		color   string
		label   string
		msg     string
		colorOn bool
		want    string
	}{
		{"info colored", iconInfo, colorInfo, "info", "hello", true, colorInfo + iconInfo + " info:" + reset + " hello"},
		{"info plain", iconInfo, colorInfo, "info", "hello", false, iconInfo + " info: hello"},
		{"warning colored", iconWarn, colorWarn, "warning", "uh oh", true, colorWarn + iconWarn + " warning:" + reset + " uh oh"},
		{"warning plain", iconWarn, colorWarn, "warning", "uh oh", false, iconWarn + " warning: uh oh"},
		{"error colored", iconError, colorError, "error", "boom", true, colorError + iconError + " error:" + reset + " boom"},
		{"error plain", iconError, colorError, "error", "boom", false, iconError + " error: boom"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got := formatMsg(tt.icon, tt.color, tt.label, tt.msg, tt.colorOn)
			if got != tt.want {
				t.Errorf("formatMsg() = %q, want %q", got, tt.want)
			}
		})
	}
}

func TestShouldColorRespectsNoColor(t *testing.T) {
	t.Setenv("NO_COLOR", "1")
	if shouldColor(nil) {
		t.Error("shouldColor() = true with NO_COLOR set, want false")
	}
}
