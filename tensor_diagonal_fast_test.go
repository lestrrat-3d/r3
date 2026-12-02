package r3

import (
	"math"
	"testing"
)

func TestTensorDiagonalFastPathMatchesRational(t *testing.T) {
	values := []float64{
		math.NaN(), math.Inf(-1), -1, math.Copysign(0, -1), 0,
		math.SmallestNonzeroFloat64, 1, math.MaxFloat64, math.Inf(1),
	}
	zeros := []float64{0, math.Copysign(0, -1)}
	for i, x := range values {
		for j, y := range values {
			for k, z := range values {
				for _, zero := range zeros {
					s := SymmetricTensor{xx: x, yy: y, zz: z, xy: zero, xz: -zero, yz: zero}
					_, _, want := s.positiveMinors(false)
					if got := s.IsPositiveDefinite(); got != want {
						t.Fatalf("diagonal case %d/%d/%d: got %v, want %v", i, j, k, got, want)
					}
				}
			}
		}
	}
}
