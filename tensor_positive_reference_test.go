package r3_test

import (
	"math/big"
	"math/rand/v2"
	"testing"

	"github.com/lestrrat-3d/r3"
)

func TestTensorPositiveDefiniteAgainstDeterminant(t *testing.T) {
	rng := rand.New(rand.NewPCG(59, 61))
	for i := range 500 {
		var v [6]float64
		for j := range v {
			v[j] = float64(rng.IntN(33)-16) / 8
		}
		if i%2 == 0 {
			v[0], v[1], v[2] = 8, 8, 8
		}
		tensor, err := r3.NewSymmetricTensor(v[0], v[1], v[2], v[3], v[4], v[5])
		if err != nil {
			t.Fatal(err)
		}
		var x [6]*big.Rat
		for j := range x {
			x[j] = new(big.Rat).SetFloat64(v[j])
		}
		mul := func(a, b *big.Rat) *big.Rat { return new(big.Rat).Mul(a, b) }
		minor := new(big.Rat).Sub(mul(x[0], x[1]), mul(x[3], x[3]))
		det := mul(mul(x[0], x[1]), x[2])
		det.Add(det, mul(big.NewRat(2, 1), mul(mul(x[3], x[4]), x[5])))
		det.Sub(det, mul(x[0], mul(x[5], x[5])))
		det.Sub(det, mul(x[1], mul(x[4], x[4])))
		det.Sub(det, mul(x[2], mul(x[3], x[3])))
		want := x[0].Sign() > 0 && minor.Sign() > 0 && det.Sign() > 0
		if got := tensor.IsPositiveDefinite(); got != want {
			t.Fatalf("case %d: got %v, want %v", i, got, want)
		}
	}
}
