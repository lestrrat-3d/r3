package r3

import (
	"math"
	"math/rand/v2"
	"testing"
)

func TestFrameIsValidMatchesReference(t *testing.T) {
	valid := func(f Frame) bool {
		return f.origin.isFinite() && math.Abs(f.u.Len()-1) <= orthoTol &&
			math.Abs(f.v.Len()-1) <= orthoTol && math.Abs(f.u.Dot(f.v)) <= orthoTol
	}
	rng := rand.New(rand.NewPCG(47, 48))
	values := []float64{0, math.Copysign(0, -1), 1, -1, math.Inf(1), math.Inf(-1), math.NaN(), math.MaxFloat64}
	for i := range 1000 {
		v := func() Vec {
			return Vec{values[rng.IntN(len(values))], values[rng.IntN(len(values))], values[rng.IntN(len(values))]}
		}
		f := Frame{origin: v(), u: v(), v: v()}
		if i%2 == 0 {
			f = Frame{u: Vec{X: 1}, v: Vec{Y: 1}}
			f.u.X += (rng.Float64()*4 - 2) * orthoTol
			f.v.X = (rng.Float64()*4 - 2) * orthoTol
		}
		if got, want := f.IsValid(), valid(f); got != want {
			t.Fatalf("case %d: got %v, want %v", i, got, want)
		}
	}
}
