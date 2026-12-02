package r3

import (
	"math"
	"math/big"
)

// positiveDyadic evaluates Sylvester minors with a shared power-of-two scale.
func (s SymmetricTensor) positiveDyadic() bool {
	values := [6]float64{s.xx, s.yy, s.zz, s.xy, s.xz, s.yz}
	if s.xx <= 0 || s.yy <= 0 || s.zz <= 0 {
		return false
	}
	// A finite diagonal tensor is positive definite exactly when its diagonal is positive.
	if s.xy == 0 && s.xz == 0 && s.yz == 0 &&
		isFinite(s.xx) && isFinite(s.yy) && isFinite(s.zz) {
		return true
	}
	var mantissa [6]uint64
	var exponent [6]int
	minExponent := 2048
	for i, v := range values {
		if !isFinite(v) {
			return false
		}
		bits := math.Float64bits(v)
		mantissa[i] = bits & ((1 << 52) - 1)
		e := int((bits >> 52) & 0x7ff)
		if e == 0 {
			exponent[i] = -1074
		} else {
			exponent[i] = e - 1075
			mantissa[i] |= 1 << 52
		}
		if mantissa[i] != 0 && exponent[i] < minExponent {
			minExponent = exponent[i]
		}
	}
	var x [6]big.Int
	for i, v := range values {
		x[i].SetUint64(mantissa[i])
		if mantissa[i] != 0 {
			x[i].Lsh(&x[i], uint(exponent[i]-minExponent))
		}
		if math.Signbit(v) {
			x[i].Neg(&x[i])
		}
	}
	var a, b, c, d, e big.Int
	a.Mul(&x[0], &x[1])
	b.Mul(&x[3], &x[3])
	a.Sub(&a, &b)
	if a.Sign() <= 0 {
		return false
	}
	// det = xx*(yy*zz-yz²) + xy*(xz*yz-xy*zz) + xz*(xy*yz-xz*yy).
	a.Mul(&x[1], &x[2])
	b.Mul(&x[5], &x[5])
	a.Sub(&a, &b)
	a.Mul(&a, &x[0])
	b.Mul(&x[4], &x[5])
	c.Mul(&x[3], &x[2])
	b.Sub(&b, &c)
	b.Mul(&b, &x[3])
	d.Mul(&x[3], &x[5])
	e.Mul(&x[4], &x[1])
	d.Sub(&d, &e)
	d.Mul(&d, &x[4])
	a.Add(&a, &b)
	a.Add(&a, &d)
	return a.Sign() > 0
}
