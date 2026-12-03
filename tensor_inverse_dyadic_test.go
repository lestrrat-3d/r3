package r3

import (
	"fmt"
	"math"
	"math/big"
	"math/rand/v2"
	"testing"
)

func referenceInverse(s SymmetricTensor) (SymmetricTensor, error) {
	cof, det, ok := s.positiveMinors(true)
	if !ok {
		return SymmetricTensor{}, ErrNotPositiveDefinite
	}
	var values [6]float64
	for i, n := range cof {
		v, _ := new(big.Rat).Quo(n, det).Float64()
		if !isFinite(v) {
			return SymmetricTensor{}, ErrNonFinite
		}
		values[i] = v
	}
	out, err := NewSymmetricTensor(values[0], values[1], values[2], values[3], values[4], values[5])
	if err != nil {
		return SymmetricTensor{}, err
	}
	if !out.IsPositiveDefinite() {
		return SymmetricTensor{}, ErrTensorPrecision
	}
	return out, nil
}

func TestTensorInverseDyadicReference(t *testing.T) {
	rng := rand.New(rand.NewPCG(122, 133))
	for i := range 3000 {
		var v [6]float64
		for j := range v {
			bits := rng.Uint64()
			if bits>>52&0x7ff == 0x7ff {
				bits &^= uint64(0x7ff) << 52
			}
			v[j] = math.Float64frombits(bits)
		}
		if i%3 == 0 {
			v[0], v[1], v[2] = math.Abs(v[0]), math.Abs(v[1]), math.Abs(v[2])
			v[3], v[4], v[5] = 0, 0, 0
		}
		if i%3 == 1 {
			scale := math.Ldexp(1, rng.IntN(2000)-1000)
			v = [6]float64{8 * scale, 9 * scale, 10 * scale, 0.25 * scale, -0.5 * scale, 0.75 * scale}
		}
		s := SymmetricTensor{xx: v[0], yy: v[1], zz: v[2], xy: v[3], xz: v[4], yz: v[5]}
		got, err := s.Inverse()
		want, wantErr := referenceInverse(s)
		if err != wantErr {
			t.Fatalf("case %d: error %v, want %v", i, err, wantErr)
		}
		a := [6]float64{got.xx, got.yy, got.zz, got.xy, got.xz, got.yz}
		b := [6]float64{want.xx, want.yy, want.zz, want.xy, want.xz, want.yz}
		for j := range a {
			if math.Float64bits(a[j]) != math.Float64bits(b[j]) {
				t.Fatalf("case %d component %d differs", i, j)
			}
		}
	}
}

func TestTensorInverseDyadicZeroBeforeNonzero(t *testing.T) {
	s := SymmetricTensor{xx: 4, yy: 5, zz: 6, xy: 0, xz: 1, yz: 1}
	want, err := referenceInverse(s)
	if err != nil {
		t.Fatalf("reference inverse: %v", err)
	}
	got, err := s.Inverse()
	if err != nil {
		t.Fatalf("dyadic inverse: %v", err)
	}
	a := [6]float64{got.xx, got.yy, got.zz, got.xy, got.xz, got.yz}
	b := [6]float64{want.xx, want.yy, want.zz, want.xy, want.xz, want.yz}
	for i := range a {
		if math.Float64bits(a[i]) != math.Float64bits(b[i]) {
			t.Errorf("component %d: got %g, want %g", i, a[i], b[i])
		}
	}
}

func BenchmarkTensorInverseDyadic(b *testing.B) {
	s, _ := NewSymmetricTensor(8, 9, 10, 0.25, -0.5, 0.75)
	b.ReportAllocs()
	for b.Loop() {
		_, _ = s.Inverse()
	}
}

func BenchmarkTensorInverseDyadicExtreme(b *testing.B) {
	s, _ := NewSymmetricTensor(1e-200, 1, 1e200, 0, 0, 0)
	b.ReportAllocs()
	for b.Loop() {
		_, _ = s.Inverse()
	}
}

func BenchmarkTensorInverseExponentSpread(b *testing.B) {
	for _, n := range []int{32, 64, 128, 256} {
		b.Run(fmt.Sprint(n), func(b *testing.B) {
			s, _ := NewSymmetricTensor(math.Ldexp(1, -n), 1, math.Ldexp(1, n), 0, 0, 0)
			b.ReportAllocs()
			for b.Loop() {
				_, _ = s.Inverse()
			}
		})
	}
}

func TestTensorInverseDyadicScaleBoundary(t *testing.T) {
	for _, n := range []int{255, 256, 257} {
		s := SymmetricTensor{xx: math.Ldexp(1, -n), yy: 1, zz: 1}
		got, err := s.Inverse()
		want, wantErr := referenceInverse(s)
		if err != wantErr {
			t.Fatalf("spread %d: error %v, want %v", n, err, wantErr)
		}
		a := [6]float64{got.xx, got.yy, got.zz, got.xy, got.xz, got.yz}
		b := [6]float64{want.xx, want.yy, want.zz, want.xy, want.xz, want.yz}
		for j := range a {
			if math.Float64bits(a[j]) != math.Float64bits(b[j]) {
				t.Fatalf("spread %d component %d differs", n, j)
			}
		}
	}
}

func TestTensorInverseDyadicMixedScales(t *testing.T) {
	rng := rand.New(rand.NewPCG(718, 919))
	for i := range 500 {
		x, y, z := rng.IntN(241)-120, rng.IntN(241)-120, rng.IntN(241)-120
		s := SymmetricTensor{xx: math.Ldexp(4, 2*x), yy: math.Ldexp(4, 2*y), zz: math.Ldexp(4, 2*z), xy: math.Ldexp(0.25, x+y), xz: math.Ldexp(-0.5, x+z), yz: math.Ldexp(0.75, y+z)}
		got, err := s.Inverse()
		want, wantErr := referenceInverse(s)
		if err != wantErr {
			t.Fatalf("case %d: error %v, want %v", i, err, wantErr)
		}
		a := [6]float64{got.xx, got.yy, got.zz, got.xy, got.xz, got.yz}
		b := [6]float64{want.xx, want.yy, want.zz, want.xy, want.xz, want.yz}
		for j := range a {
			if math.Float64bits(a[j]) != math.Float64bits(b[j]) {
				t.Fatalf("case %d component %d differs", i, j)
			}
		}
	}
}
