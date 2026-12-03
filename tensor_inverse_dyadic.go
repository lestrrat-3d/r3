package r3

import (
	"math"
	"math/big"
)

func (s SymmetricTensor) inverseDyadic() ([6]float64, error) {
	var out [6]float64
	values := [6]float64{s.xx, s.yy, s.zz, s.xy, s.xz, s.yz}
	if s.xx <= 0 || s.yy <= 0 || s.zz <= 0 {
		return out, ErrNotPositiveDefinite
	}
	var mantissa [6]uint64
	var exponent [6]int
	minExponent := 2048
	maxExponent := -2048
	for i, v := range values {
		if !isFinite(v) {
			return out, ErrNotPositiveDefinite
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
		if mantissa[i] != 0 {
			minExponent = min(minExponent, exponent[i])
			maxExponent = max(maxExponent, exponent[i])
		}
	}
	// Wide shared scales can use more storage than the rational calculation.
	if maxExponent-minExponent > 256 {
		return s.inverseRational()
	}
	var x [6]big.Int
	var unshifted big.Int
	for i, v := range values {
		if mantissa[i] == 0 {
			continue
		}
		shift := uint(exponent[i] - minExponent)
		if shift == 0 {
			x[i].SetUint64(mantissa[i])
		} else {
			// Reuse the unshifted input and write the result into its own operand.
			unshifted.SetUint64(mantissa[i])
			x[i].Lsh(&unshifted, shift)
		}
		if math.Signbit(v) {
			x[i].Neg(&x[i])
		}
	}
	var c [6]big.Int
	var tmp big.Int
	minor := func(dst *big.Int, a, b, c, d *big.Int) { dst.Mul(a, b); tmp.Mul(c, d); dst.Sub(dst, &tmp) }
	minor(&c[2], &x[0], &x[1], &x[3], &x[3])
	if c[2].Sign() <= 0 {
		return out, ErrNotPositiveDefinite
	}
	minor(&c[0], &x[1], &x[2], &x[5], &x[5])
	minor(&c[3], &x[4], &x[5], &x[3], &x[2])
	minor(&c[4], &x[3], &x[5], &x[4], &x[1])
	var det, term big.Int
	det.Mul(&x[0], &c[0])
	term.Mul(&x[3], &c[3])
	det.Add(&det, &term)
	term.Mul(&x[4], &c[4])
	det.Add(&det, &term)
	if det.Sign() <= 0 {
		return out, ErrNotPositiveDefinite
	}
	minor(&c[1], &x[0], &x[2], &x[4], &x[4])
	minor(&c[5], &x[3], &x[4], &x[0], &x[5])
	var denominator big.Int
	denominator.Set(&det)
	if minExponent > 0 {
		denominator.Lsh(&denominator, uint(minExponent))
	}
	// Strip a whole word of common powers before rational normalization.
	var reducedDenominator big.Int
	denShift := denominator.TrailingZeroBits()
	for i := range c {
		if minExponent < 0 {
			c[i].Lsh(&c[i], uint(-minExponent))
		}
		divisor := &denominator
		if denShift >= 64 {
			shift := min(c[i].TrailingZeroBits(), denShift)
			if shift >= 64 {
				c[i].Rsh(&c[i], shift)
				reducedDenominator.Rsh(&denominator, shift)
				divisor = &reducedDenominator
			}
		}
		var q big.Rat
		q.SetFrac(&c[i], divisor)
		value, _ := q.Float64()
		if !isFinite(value) {
			return out, ErrNonFinite
		}
		out[i] = value
	}
	return out, nil
}

func (s SymmetricTensor) inverseRational() ([6]float64, error) {
	var out [6]float64
	cof, det, ok := s.positiveMinors(true)
	if !ok {
		return out, ErrNotPositiveDefinite
	}
	for i, n := range cof {
		value, _ := new(big.Rat).Quo(n, det).Float64()
		if !isFinite(value) {
			return out, ErrNonFinite
		}
		out[i] = value
	}
	return out, nil
}
