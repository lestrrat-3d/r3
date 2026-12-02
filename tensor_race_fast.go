//go:build race

package r3

// tensorRaceFast enables the diagonal shortcut where race instrumentation benefits from it.
const tensorRaceFast = true
