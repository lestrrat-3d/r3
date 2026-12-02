package r3

import (
	"math"
	"math/rand/v2"
	"testing"
)

func TestIsValidMatchesReference(t *testing.T) {
	valid := func(tr Transform) bool {
		if !tr.t.isFinite() {
			return false
		}
		for _, v := range []Vec{tr.ex, tr.ey, tr.ez} {
			if !(math.Abs(v.Len()-1) <= orthoTol) {
				return false
			}
		}
		return math.Abs(tr.ex.Dot(tr.ey)) <= orthoTol &&
			math.Abs(tr.ey.Dot(tr.ez)) <= orthoTol &&
			math.Abs(tr.ez.Dot(tr.ex)) <= orthoTol
	}
	rng := rand.New(rand.NewPCG(43, 44))
	values := []float64{0, math.Copysign(0, -1), 1, -1, math.Inf(1), math.Inf(-1), math.NaN(), math.MaxFloat64}
	for i := range 1000 {
		v := func() Vec {
			return Vec{values[rng.IntN(len(values))], values[rng.IntN(len(values))], values[rng.IntN(len(values))]}
		}
		tr := Transform{ex: v(), ey: v(), ez: v(), t: v()}
		if i%2 == 0 {
			tr = Identity()
			tr.ex.X += (rng.Float64()*4 - 2) * orthoTol
			tr.ey.X = (rng.Float64()*4 - 2) * orthoTol
		}
		if got, want := tr.IsValid(), valid(tr); got != want {
			t.Fatalf("case %d: got %v, want %v", i, got, want)
		}
	}
}
