package r3

import (
	"math"
	"math/rand/v2"
	"testing"
)

func TestTensorDyadicMatchesRational(t *testing.T) {
	rng := rand.New(rand.NewPCG(78, 129))
	for i := range 3000 {
		var v [6]float64
		for j := range v {
			bits := rng.Uint64()
			if bits>>52&0x7ff == 0x7ff {
				bits &^= uint64(0x7ff) << 52
			}
			v[j] = math.Float64frombits(bits)
		}
		if i%2 == 0 {
			v[0], v[1], v[2] = math.Abs(v[0]), math.Abs(v[1]), math.Abs(v[2])
		}
		if i%4 == 0 {
			v[3], v[4], v[5] = 0, 0, 0
		}
		s := SymmetricTensor{xx: v[0], yy: v[1], zz: v[2], xy: v[3], xz: v[4], yz: v[5]}
		_, _, want := s.positiveMinors(false)
		if got := s.IsPositiveDefinite(); got != want {
			t.Fatalf("case %d: got %v, want %v", i, got, want)
		}
	}
}

func TestTensorDyadicEdgeCases(t *testing.T) {
	tiny, huge := math.SmallestNonzeroFloat64, math.MaxFloat64
	cases := []SymmetricTensor{
		{xx: tiny, yy: huge, zz: 1},
		{xx: tiny, yy: tiny, zz: tiny},
		{xx: 1, yy: 1, zz: 1, xy: 1},
		{xx: 1, yy: 1, zz: 1, xy: math.Nextafter(1, 0)},
		{xx: 1, yy: 1, zz: 1, xy: math.Nextafter(1, 2)},
		{xx: 1, yy: 1, zz: 1, xy: math.Copysign(0, -1)},
		{xx: math.Inf(1), yy: 1, zz: 1},
		{xx: 1, yy: 1, zz: 1, yz: math.NaN()},
	}
	for i, s := range cases {
		_, _, want := s.positiveMinors(false)
		if got := s.IsPositiveDefinite(); got != want {
			t.Fatalf("case %d: got %v, want %v", i, got, want)
		}
	}
}
