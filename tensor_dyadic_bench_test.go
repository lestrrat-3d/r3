package r3

import (
	"math"
	"testing"
)

func BenchmarkTensorPositiveDefinite(b *testing.B) {
	s, _ := NewSymmetricTensor(8, 9, 10, 0.25, 0.5, 0.75)
	b.ReportAllocs()
	for b.Loop() {
		_ = s.IsPositiveDefinite()
	}
}

func BenchmarkTensorPositiveDefiniteExtreme(b *testing.B) {
	s, _ := NewSymmetricTensor(math.MaxFloat64, 1, math.SmallestNonzeroFloat64, 0, 0, 0)
	b.ReportAllocs()
	for b.Loop() {
		_ = s.IsPositiveDefinite()
	}
}
