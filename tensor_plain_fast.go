//go:build !race

package r3

// tensorRaceFast keeps ordinary builds on the existing path for non-diagonal tensors.
const tensorRaceFast = false
