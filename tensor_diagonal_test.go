package r3_test

import (
	"errors"
	"math"
	"testing"

	"github.com/lestrrat-3d/r3"
)

func TestTensorNonpositiveDiagonal(t *testing.T) {
	for i, diagonal := range []float64{-1, 0, math.Copysign(0, -1)} {
		for axis := range 3 {
			v := [3]float64{1, 1, 1}
			v[axis] = diagonal
			tensor, err := r3.NewSymmetricTensor(v[0], v[1], v[2], 0.1, 0.2, 0.3)
			if err != nil {
				t.Fatal(err)
			}
			if tensor.IsPositiveDefinite() {
				t.Fatalf("case %d axis %d: accepted", i, axis)
			}
			if _, err := tensor.Inverse(); !errors.Is(err, r3.ErrNotPositiveDefinite) {
				t.Fatalf("case %d axis %d: inverse error %v", i, axis, err)
			}
		}
	}
}
