package r3

import (
	"errors"
	"math"
	"math/rand/v2"
	"testing"
)

func TestValidateMatchesIsValid(t *testing.T) {
	valid := Identity()
	if err := valid.validate(); err != nil || !valid.IsValid() {
		t.Fatal("identity failed validation")
	}
	for _, x := range []float64{orthoTol, math.Nextafter(orthoTol, 0), math.Nextafter(orthoTol, math.Inf(1))} {
		tr := Identity()
		tr.ey.X = x
		err := tr.validate()
		if (err == nil) != tr.IsValid() || (err != nil && !errors.Is(err, ErrNotOrthonormal)) {
			t.Fatalf("tolerance boundary %g: validation disagrees", x)
		}
	}
	rng := rand.New(rand.NewPCG(39, 40))
	values := []float64{0, 1, -1, math.Inf(1), math.NaN(), math.MaxFloat64, 1e-10}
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
		err := tr.validate()
		if !tr.t.isFinite() {
			if !errors.Is(err, ErrNonFinite) || tr.IsValid() {
				t.Fatalf("case %d: non-finite translation", i)
			}
			continue
		}
		if (err == nil) != tr.IsValid() || (err != nil && !errors.Is(err, ErrNotOrthonormal)) {
			t.Fatalf("case %d: validation disagrees", i)
		}
	}
}
