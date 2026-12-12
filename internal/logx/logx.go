// Package logx prints colored, icon-prefixed info/warning/error messages -
// info to stdout, warning and error to stderr. Color is automatically
// disabled when the destination isn't a terminal (e.g. piped to a file) or
// when NO_COLOR (https://no-color.org) is set, so redirected output stays
// clean of escape codes.
package logx

import (
	"fmt"
	"os"
)

const reset = "\x1b[0m"

const (
	colorInfo  = "\x1b[94m"       // bright/light blue
	colorWarn  = "\x1b[38;5;208m" // orange
	colorError = "\x1b[91m"       // bright red
)

const (
	iconInfo  = "ℹ" // ℹ
	iconWarn  = "⚠" // ⚠
	iconError = "✖" // ✖
)

var (
	stdoutColor = shouldColor(os.Stdout)
	stderrColor = shouldColor(os.Stderr)
)

func shouldColor(f *os.File) bool {
	if os.Getenv("NO_COLOR") != "" {
		return false
	}
	fi, err := f.Stat()
	if err != nil {
		return false
	}
	return fi.Mode()&os.ModeCharDevice != 0
}

// formatMsg renders one log line, with or without ANSI color codes.
func formatMsg(icon, colorCode, label, msg string, color bool) string {
	if color {
		return fmt.Sprintf("%s%s %s:%s %s", colorCode, icon, label, reset, msg)
	}
	return fmt.Sprintf("%s %s: %s", icon, label, msg)
}

// Info prints an informational message to stdout.
func Info(format string, args ...any) {
	fmt.Fprintln(os.Stdout, formatMsg(iconInfo, colorInfo, "info", fmt.Sprintf(format, args...), stdoutColor))
}

// Warn prints a warning message to stderr.
func Warn(format string, args ...any) {
	fmt.Fprintln(os.Stderr, formatMsg(iconWarn, colorWarn, "warning", fmt.Sprintf(format, args...), stderrColor))
}

// Error prints an error message to stderr.
func Error(format string, args ...any) {
	fmt.Fprintln(os.Stderr, formatMsg(iconError, colorError, "error", fmt.Sprintf(format, args...), stderrColor))
}
