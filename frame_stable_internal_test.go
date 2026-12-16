package r3

import (
	"errors"
	"math"
	"math/big"
	"math/rand/v2"
	"testing"
)

// unit is the relative rounding error of float64, 2⁻⁵³.
const unit = 0x1p-53

// referenceNewFrame is NewFrame without its rules for axes that are orthonormal
// already or lie along a world axis, and without the second pass: every input goes
// through one pass.
func referenceNewFrame(origin, u, v Vec) (Frame, error) {
	if !origin.isFinite() {
		return Frame{}, ErrNonFinite
	}
	if !u.isFinite() || !v.isFinite() {
		return Frame{}, ErrDegenerateFrame
	}
	if f, ok := referenceFrameFast(origin, u, v); ok {
		return f, nil
	}
	nDir, ok := u.crossExp(v).direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	un, ok := u.direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	vn, ok := nDir.crossFiltered(un).direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	if !(math.Abs(un.Dot(vn)) <= orthoTol) {
		return Frame{}, ErrDegenerateFrame
	}
	return Frame{origin: origin, u: un, v: vn}, nil
}

func referenceFrameFast(origin, u, v Vec) (Frame, bool) {
	if !frameFastVec(u) || !frameFastVec(v) {
		return Frame{}, false
	}
	n := u.Cross(v)
	if !frameFastCross(u, v, n) {
		return Frame{}, false
	}
	nDir, ok := frameFastDirection(n)
	if !ok {
		return Frame{}, false
	}
	un, ok := frameFastDirection(u)
	if !ok {
		return Frame{}, false
	}
	perp := nDir.Cross(un)
	if !frameFastCross(nDir, un, perp) {
		return Frame{}, false
	}
	vn, ok := frameFastDirection(perp)
	if !ok || !(math.Abs(un.Dot(vn)) <= orthoTol) {
		return Frame{}, false
	}
	return Frame{origin: origin, u: un, v: vn}, true
}

// alongWorldAxis reports the one nonzero component of w, if there is just one.
func alongWorldAxis(w Vec) (float64, bool) {
	only, n := 0.0, 0
	for _, x := range []float64{w.X, w.Y, w.Z} {
		if x != 0 {
			only = x
			n++
		}
	}
	return only, n == 1
}

// withinLimits states the conditions for a kept pair on its own.
func withinLimits(u, v Vec) bool {
	for _, w := range []Vec{u, v} {
		if x, ok := alongWorldAxis(w); ok && math.Abs(x) != 1 {
			return false
		}
	}
	if _, ok := alongWorldAxis(u); ok && u.Dot(v) != 0 {
		return false
	}
	return math.Abs(u.Dot(u)-1) <= 10*unit && math.Abs(v.Dot(v)-1) <= 10*unit && math.Abs(u.Dot(v)) <= 6*unit
}

func sameVecBits(a, b Vec) bool {
	return math.Float64bits(a.X) == math.Float64bits(b.X) &&
		math.Float64bits(a.Y) == math.Float64bits(b.Y) &&
		math.Float64bits(a.Z) == math.Float64bits(b.Z)
}

func sameFrameBits(a, b Frame) bool {
	return sameVecBits(a.origin, b.origin) && sameVecBits(a.u, b.u) && sameVecBits(a.v, b.v)
}

// exactWorldAxis returns an axis that one pass gives, made exact when it lies along
// a world axis. It reports false when that takes more than the last bit.
func exactWorldAxis(w Vec) (Vec, bool) {
	x, ok := alongWorldAxis(w)
	if !ok {
		return w, true
	}
	one := math.Copysign(1, x)
	set := func(c float64) float64 {
		if c == 0 {
			return c
		}
		return one
	}
	return Vec{set(w.X), set(w.Y), set(w.Z)}, x == one || x == one*(1-unit)
}

// stepULP moves x by n representable values.
func stepULP(x float64, n int) float64 {
	to := math.Inf(1)
	if n < 0 {
		n, to = -n, math.Inf(-1)
	}
	for range n {
		x = math.Nextafter(x, to)
	}
	return x
}

type framePair struct {
	name string
	u, v Vec
}

// framePairs is a table of axes and a seeded set of random ones: ordinary, with
// extreme exponents, with a component that is subnormal in the unit vector, and a
// few representable values from collinear.
func framePairs() []framePair {
	pairs := []framePair{
		{"diagonal of a plane", Vec{1, 1, 0}, Vec{0, 0, 1}},
		{"diagonal of space", Vec{1, 1, 1}, Vec{1, -1, 0}},
		{"exact in decimals", Vec{3, 4, 0}, Vec{-4, 3, 0}},
		{"world axes", Vec{X: 1}, Vec{Y: 1}},
		{"world axes of another length", Vec{X: 49}, Vec{Y: 49}},
		{"world axes a little long", Vec{X: 1 + 4*unit}, Vec{Y: 1 + 4*unit}},
		{"a lean on a world axis", Vec{X: 1}, Vec{0x1p-60, 1, 0}},
		{"a lean lost by the shift", Vec{33, 32 * math.SmallestNonzeroFloat64, 0}, Vec{Y: 1}},
		{"a product lost by underflow", Vec{0x1p300, 0, 0x1p-300}, Vec{0, 1, 0x1p-500}},
		{"one world axis", Vec{Z: -49}, Vec{1, 2, 3}},
		{"across a world axis", Vec{1, 2, 0}, Vec{0, 0, -49}},
		{"negative zeros", Vec{1, math.Copysign(0, -1), 0}, Vec{math.Copysign(0, -1), 1, 0}},
		{"skew axes", Vec{1, 2, 3}, Vec{1, 2, 4}},
		{"one tiny component", Vec{1, 1, 0x1p-600}, Vec{0, 1, 1}},
		{"one tiny component across", Vec{1, 1, 0x1p-600}, Vec{1, -1, 0}},
		{"long axes", Vec{1e300, 2e300, 0}, Vec{0, 1e300, 1e300}},
		{"short axes", Vec{1e-300, 2e-300, 0}, Vec{0, 1e-300, 1e-300}},
		{"a subnormal perpendicular", Vec{1, 1, 0}, Vec{math.MaxFloat64, math.MaxFloat64, math.SmallestNonzeroFloat64}},
		{"zero axis", Vec{}, Vec{Y: 1}},
		{"collinear", Vec{1, 2, 3}, Vec{2, 4, 6}},
		{"collinear to rounding", Vec{0.1, 0.2, 0.3}, Vec{0.11, 0.22, 0.33}},
	}
	rng := rand.New(rand.NewPCG(2026, 12))
	side := func() float64 { return rng.Float64()*2 - 1 }
	ordinary := func() Vec { return Vec{side(), side(), side()} }
	extreme := func() Vec {
		at := func() float64 { return math.Ldexp(side(), rng.IntN(2090)-1070) }
		return Vec{at(), at(), at()}
	}
	lopsided := func() Vec {
		v := Vec{math.Ldexp(side(), 900), math.Ldexp(side(), 900), math.Ldexp(side(), -80-rng.IntN(100))}
		switch rng.IntN(3) {
		case 0:
			v.X, v.Z = v.Z, v.X
		case 1:
			v.Y, v.Z = v.Z, v.Y
		}
		return v
	}
	world := func() Vec {
		x := math.Ldexp(side(), rng.IntN(2090)-1070)
		return []Vec{{X: x}, {Y: x}, {Z: x}}[rng.IntN(3)]
	}
	subnormal := func() Vec {
		v := Vec{math.Ldexp(side(), rng.IntN(12)), float64(rng.IntN(4000)-2000) * math.SmallestNonzeroFloat64, 0}
		if rng.IntN(2) == 0 {
			v.Y, v.Z = v.Z, v.Y
		}
		return v
	}
	near := func(v Vec) Vec {
		k := float64(rng.IntN(3) + 1)
		return Vec{
			stepULP(v.X*k, rng.IntN(13)-6),
			stepULP(v.Y*k, rng.IntN(13)-6),
			stepULP(v.Z*k, rng.IntN(13)-6),
		}
	}
	for range 20000 {
		a, b, c := ordinary(), extreme(), lopsided()
		pairs = append(pairs,
			framePair{"ordinary", a, ordinary()},
			framePair{"extreme", b, extreme()},
			framePair{"lopsided", c, lopsided()},
			framePair{"near collinear", a, near(a)},
			framePair{"extreme, near collinear", b, near(b)},
			framePair{"lopsided, near collinear", c, near(c)},
			framePair{"a direction and an ordinary axis", unitOf(a), ordinary()},
			framePair{"two world axes", world(), world()},
			framePair{"a world axis and an ordinary one", world(), ordinary()},
			framePair{"a subnormal lean of u", subnormal(), Vec{Y: side(), Z: side()}},
			framePair{"a subnormal lean of v", Vec{Y: side(), Z: side()}, subnormal()},
		)
	}
	return pairs
}

func unitOf(v Vec) Vec {
	d, ok := v.direction()
	if !ok {
		panic("a random axis is zero")
	}
	return d
}

// TestNewFrameKeepsItsOwnAxes checks the fixed point, and that outside of the two
// rules NewFrame answers as one pass does: the same error, or the same bits.
func TestNewFrameKeepsItsOwnAxes(t *testing.T) {
	origin := Vec{1e300, -0.1, math.Copysign(0, -1)}
	built, altered := 0, 0
	for i, p := range framePairs() {
		got, err := NewFrame(origin, p.u, p.v)
		once, onceErr := referenceNewFrame(origin, p.u, p.v)
		if !errors.Is(err, onceErr) {
			t.Fatalf("pair %d, %s, %v %v: error %v, one pass gives %v", i, p.name, p.u, p.v, err, onceErr)
		}
		if err != nil {
			continue
		}
		built++
		if withinLimits(p.u, p.v) && (!sameVecBits(got.u, p.u) || !sameVecBits(got.v, p.v)) {
			t.Fatalf("pair %d, %s, %v %v: changed to %v %v", i, p.name, p.u, p.v, got.u, got.v)
		}
		if !withinLimits(got.u, got.v) {
			t.Fatalf("pair %d, %s, %v %v: the axes %v %v are outside the limits", i, p.name, p.u, p.v, got.u, got.v)
		}
		again, err := NewFrame(got.Origin(), got.U(), got.V())
		if err != nil {
			t.Fatalf("pair %d, %s, %v %v: its own axes are refused: %v", i, p.name, p.u, p.v, err)
		}
		if !sameFrameBits(again, got) {
			t.Fatalf("pair %d, %s, %v %v: its own axes %v %v give %v %v", i, p.name, p.u, p.v, got.u, got.v, again.u, again.v)
		}
		onceU, uOK := exactWorldAxis(once.u)
		onceV, vOK := exactWorldAxis(once.v)
		if !uOK || !vOK {
			t.Fatalf("pair %d, %s, %v %v: one pass is far from a world axis: %v %v", i, p.name, p.u, p.v, once.u, once.v)
		}
		if !withinLimits(p.u, p.v) && math.Abs(onceU.Dot(onceV)) <= 6*unit && (!sameVecBits(got.u, onceU) || !sameVecBits(got.v, onceV)) {
			t.Fatalf("pair %d, %s, %v %v: %v %v, one pass gives %v %v", i, p.name, p.u, p.v, got.u, got.v, once.u, once.v)
		}
		if twice, err := referenceNewFrame(origin, once.u, once.v); err != nil || !sameFrameBits(twice, once) {
			altered++
		}
	}
	if built < 50000 {
		t.Fatalf("only %d pairs gave a frame", built)
	}
	// The property is one that a second pass does not have by itself.
	if altered < 10000 {
		t.Fatalf("a second pass alters only %d of %d frames", altered, built)
	}
}

// TestNewFrameKeepsAnOrthonormalPair pins each edge of the test for a kept pair.
func TestNewFrameKeepsAnOrthonormalPair(t *testing.T) {
	// With e = unit, 1 + 4e squares to 1 + 8e after rounding, 1 − 5e to 1 − 10e and
	// 1 − 6e to 1 − 12e. The second component adds its square, 2e, 4e or e. The tiny one
	// changes no sum and keeps the axis off the world axes.
	const (
		long  = 1 + 4*unit
		short = 1 - 5*unit
		tiny  = 0x1p-200
		sqr2e = 0x1p-26
		sqr4e = 0x1.6a09e667f3bcdp-26
		sqr1e = 0x1.6a09e667f3bcdp-27
		tilt  = 6 * unit
	)
	past := math.Nextafter(tilt, 1)
	for _, tc := range []struct {
		name string
		u, v Vec
		kept bool
	}{
		{"long u at the limit", Vec{long, 0, sqr2e}, Vec{Y: 1}, true},
		{"long u past it", Vec{long, 0, sqr4e}, Vec{Y: 1}, false},
		{"short u at the limit", Vec{short, 0, tiny}, Vec{Y: 1}, true},
		{"short u past it", Vec{short - unit, 0, sqr1e}, Vec{Y: 1}, false},
		{"long v at the limit", Vec{X: 1}, Vec{0, long, sqr2e}, true},
		{"long v past it", Vec{X: 1}, Vec{0, long, sqr4e}, false},
		{"short v at the limit", Vec{X: 1}, Vec{0, short, tiny}, true},
		{"short v past it", Vec{X: 1}, Vec{0, short - unit, sqr1e}, false},
		{"tilt at the limit", Vec{1, 0, tiny}, Vec{tilt, 1, 0}, true},
		{"tilt past it", Vec{1, 0, tiny}, Vec{past, 1, 0}, false},
		{"tilt back at the limit", Vec{1, 0, tiny}, Vec{-tilt, 1, 0}, true},
		{"tilt back past it", Vec{1, 0, tiny}, Vec{-past, 1, 0}, false},
		{"tilt of a u beside a world axis", Vec{1, tilt, 0}, Vec{Y: 1}, true},
		{"tilt beside a world axis u", Vec{X: 1}, Vec{tilt, 1, 0}, false},
		{"world axis u a little long", Vec{X: long}, Vec{Y: 1}, false},
		{"world axis u a little short", Vec{X: short}, Vec{0, 1, tiny}, false},
		{"world axis v a little long", Vec{1, 0, tiny}, Vec{Y: long}, false},
		{"world axis v a little short", Vec{1, 0, tiny}, Vec{Y: 1 - unit}, false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			got, err := NewFrame(Vec{1, 2, 3}, tc.u, tc.v)
			if err != nil {
				t.Fatal(err)
			}
			if kept := sameVecBits(got.u, tc.u) && sameVecBits(got.v, tc.v); kept != tc.kept {
				t.Fatalf("kept = %v, want %v: %v %v", kept, tc.kept, got.u, got.v)
			}
			if _, err := referenceNewFrame(Vec{1, 2, 3}, tc.u, tc.v); err != nil {
				t.Fatalf("one pass refuses the pair: %v", err)
			}
			if !got.IsValid() {
				t.Fatal("the frame is not valid")
			}
		})
	}
}

// TestNewFrameWorldAxes checks that axes along world axes come out exact whatever
// their length, and that the frame's normal is exact with them.
func TestNewFrameWorldAxes(t *testing.T) {
	// The premise: one pass leaves these U axes a last bit short, the first on the
	// fast path and the second on the safe one.
	for _, long := range []float64{49, 1e-300} {
		once, err := referenceNewFrame(Vec{}, Vec{X: long}, Vec{Y: long})
		if err != nil || once.u.X != 1-unit {
			t.Fatalf("one pass over %g along X and Y gives %v %v, %v", long, once.u, once.v, err)
		}
	}
	axes := []Vec{{X: 1}, {Y: 1}, {Z: 1}, {X: -1}, {Y: -1}, {Z: -1}}
	for _, long := range []float64{
		49, 1.0 / 49, 1 + 4*unit, 1 - 5*unit, 1 + 2*unit, 1 - unit, 1e300, math.MaxFloat64, 1e-300, math.SmallestNonzeroFloat64,
	} {
		for _, u := range axes {
			for _, v := range axes {
				f, err := NewFrame(Vec{1, 2, 3}, u.Scale(long), v.Scale(long))
				if u.Dot(v) != 0 {
					if !errors.Is(err, ErrDegenerateFrame) {
						t.Fatalf("%v %v times %g: error %v", u, v, long, err)
					}
					continue
				}
				if err != nil {
					t.Fatalf("%v %v times %g: %v", u, v, long, err)
				}
				if f.u != u || f.v != v || f.N() != u.Cross(v) {
					t.Fatalf("%v %v times %g: %v %v %v", u, v, long, f.u, f.v, f.N())
				}
				// One of the pair alone, beside an exact axis or one in the same plane.
				for _, p := range [][2]Vec{{u.Scale(long), v}, {u, v.Scale(long)}, {u.Scale(long), v.Add(u)}} {
					f, err = NewFrame(Vec{}, p[0], p[1])
					if err != nil || f.u != u || f.v != v {
						t.Fatalf("%v %v: %v %v, %v", p[0], p[1], f.u, f.v, err)
					}
				}
			}
		}
	}
	// The last step does the same for both axes of a pass.
	f, err := Frame{u: Vec{X: 1 - unit}, v: Vec{Y: unit - 1}}.settled()
	if err != nil || f.u != (Vec{X: 1}) || f.v != (Vec{Y: -1}) {
		t.Fatalf("the last step leaves %v %v, %v", f.u, f.v, err)
	}
	// An axis with a second component is left as it is.
	near := Vec{1, 0x1p-60, 0}
	f, err = NewFrame(Vec{}, near, Vec{Z: 1})
	if err != nil || !sameVecBits(f.u, near) {
		t.Fatalf("%v: %v, %v", near, f.u, err)
	}
}

// TestNewFrameLeanOnAWorldAxis checks that a second axis that leans on a first one
// along a world axis comes back upright, however little it leans, as one pass makes
// it. Callers compare such axes with the world axes exactly.
func TestNewFrameLeanOnAWorldAxis(t *testing.T) {
	axes := []Vec{{X: 1}, {Y: 1}, {Z: 1}, {X: -1}, {Y: -1}, {Z: -1}}
	for _, u := range axes {
		for _, v := range axes {
			if u.Dot(v) != 0 {
				continue
			}
			w := u.Cross(v)
			for _, lean := range []float64{0x1p-40, 0x1p-49, 5 * unit, unit, 0x1p-60, 1e-300, math.SmallestNonzeroFloat64} {
				for _, by := range []float64{lean, -lean} {
					leaning := v.Add(u.Scale(by))
					if leaning.Dot(u) != by {
						t.Fatalf("%v does not lean by %g", leaning, by)
					}
					f, err := NewFrame(Vec{}, u, leaning)
					if err != nil || f.u != u || f.v != v || f.N() != w {
						t.Fatalf("%v %v: %v %v %v, %v", u, leaning, f.u, f.v, f.N(), err)
					}
					// The same with a v that lies between two world axes.
					f, err = NewFrame(Vec{}, u, unitOf(v.Scale(3).Add(w.Scale(4))).Add(u.Scale(by)))
					if err != nil || f.u != u || f.v.Dot(u) != 0 {
						t.Fatalf("%v, between %v and %v, lean %g: %v %v, %v", u, v, w, by, f.u, f.v, err)
					}
				}
			}
		}
	}
}

// TestNewFrameLeanOfAFirstAxis checks the first axis that leans by the smallest
// float on a second one along a world axis. One pass over it drops the lean, but
// NewFrame itself returns this frame for another first axis, so it must keep it.
func TestNewFrameLeanOfAFirstAxis(t *testing.T) {
	lean, y := Vec{1, math.SmallestNonzeroFloat64, 0}, Vec{Y: 1}
	once, err := referenceNewFrame(Vec{}, lean, y)
	if err != nil || once.u != (Vec{X: 1}) || once.v != y {
		t.Fatalf("one pass over %v gives %v %v, %v", lean, once.u, once.v, err)
	}
	for _, u := range []Vec{lean, {0.75, math.SmallestNonzeroFloat64, 0}} {
		f, err := NewFrame(Vec{1, 2, 3}, u, y)
		if err != nil || f.u != lean || f.v != y {
			t.Fatalf("%v: %v %v, %v", u, f.u, f.v, err)
		}
		again, err := NewFrame(f.Origin(), f.U(), f.V())
		if err != nil || !sameFrameBits(again, f) {
			t.Fatalf("%v: %v %v became %v %v, %v", u, f.u, f.v, again.u, again.v, err)
		}
	}
}

// worldPairs calls f with every two of the six world axes that are at a right
// angle, and with their cross product.
func worldPairs(f func(u, v, w Vec)) {
	axes := []Vec{{X: 1}, {Y: 1}, {Z: 1}, {X: -1}, {Y: -1}, {Z: -1}}
	for _, u := range axes {
		for _, v := range axes {
			if u.Dot(v) == 0 {
				f(u, v, u.Cross(v))
			}
		}
	}
}

func ratOf(x float64) *big.Rat { return new(big.Rat).SetFloat64(x) }

// upright is v less its exact part along u.
func upright(u, v Vec) [3]*big.Rat {
	a, b := [3]float64{u.X, u.Y, u.Z}, [3]float64{v.X, v.Y, v.Z}
	uu, uv := new(big.Rat), new(big.Rat)
	for i := range a {
		uu.Add(uu, new(big.Rat).Mul(ratOf(a[i]), ratOf(a[i])))
		uv.Add(uv, new(big.Rat).Mul(ratOf(a[i]), ratOf(b[i])))
	}
	var out [3]*big.Rat
	for i := range a {
		part := new(big.Rat).Mul(ratOf(a[i]), uv)
		out[i] = part.Sub(ratOf(b[i]), part.Quo(part, uu))
	}
	return out
}

// TestNewFrameKeepsASecondAxisBesideALean pins a difference from one pass: the pass
// moves the lean of u into v, and NewFrame stores the v it was given, whose component
// there is 0.
func TestNewFrameKeepsASecondAxisBesideALean(t *testing.T) {
	u, v := Vec{1, 2 * unit, 0}, Vec{Y: 1}
	once, err := referenceNewFrame(Vec{}, u, v)
	if err != nil || once.u != u || once.v != (Vec{-2 * unit, 1, 0}) {
		t.Fatalf("one pass gives %v %v, %v", once.u, once.v, err)
	}
	f, err := NewFrame(Vec{}, u, v)
	if err != nil || f.u != u || f.v != v {
		t.Fatalf("%v %v, %v", f.u, f.v, err)
	}
}

// TestNewFrameKeepsAnOffAxisComponent checks that a component beside a world axis
// stays, bit for bit, however small it is, for every axis, side and sign. The one
// part that goes is that of v along a u on a world axis, and it goes exactly.
func TestNewFrameKeepsAnOffAxisComponent(t *testing.T) {
	origin := Vec{1, 2, 3}
	worldPairs(func(u, v, w Vec) {
		for _, size := range []float64{math.SmallestNonzeroFloat64, 1e-300, 0x1p-60, unit, 5 * unit} {
			for _, by := range []float64{size, -size} {
				for _, p := range []framePair{
					{"u in the plane", u.Add(v.Scale(by)), v},
					{"u out of the plane", u.Add(w.Scale(by)), v},
					{"v out of the plane", u, v.Add(w.Scale(by))},
					{"both out of the plane", u.Add(w.Scale(by)), v.Add(w.Scale(by))},
				} {
					f, err := NewFrame(origin, p.u, p.v)
					if err != nil || !sameVecBits(f.u, p.u) || !sameVecBits(f.v, p.v) {
						t.Fatalf("%s by %g, %v %v: %v %v, %v", p.name, by, p.u, p.v, f.u, f.v, err)
					}
					again, err := NewFrame(f.Origin(), f.U(), f.V())
					if err != nil || !sameFrameBits(again, f) {
						t.Fatalf("%s by %g, %v %v: rebuilt as %v %v, %v", p.name, by, p.u, p.v, again.u, again.v, err)
					}
				}
				leaning := v.Add(u.Scale(by))
				f, err := NewFrame(origin, u, leaning)
				if err != nil || f.u != u {
					t.Fatalf("%v %v: %v %v, %v", u, leaning, f.u, f.v, err)
				}
				want := upright(u, leaning)
				for i, x := range [3]float64{f.v.X, f.v.Y, f.v.Z} {
					if ratOf(x).Cmp(want[i]) != 0 {
						t.Fatalf("%v %v: v is %v, the exact one has %v at %d", u, leaning, f.v, want[i], i)
					}
				}
			}
		}
	})
}

// TestNewFrameLongAxisKeepsItsLean checks a long axis with a tiny second component:
// the component comes out divided by the length, v takes the opposite one, and a
// rebuild changes nothing.
func TestNewFrameLongAxisKeepsItsLean(t *testing.T) {
	const length, lean = 49, 1e-300
	near := func(got, want float64) bool {
		off := new(big.Rat).Mul(ratOf(got), ratOf(length))
		off.Sub(off, ratOf(want))
		return off.Abs(off).Cmp(new(big.Rat).Mul(ratOf(8*unit), ratOf(math.Abs(want)))) <= 0
	}
	worldPairs(func(u, v, _ Vec) {
		for _, by := range []float64{lean, -lean} {
			axis := u.Scale(length).Add(v.Scale(by))
			f, err := NewFrame(Vec{}, axis, v.Scale(length))
			if err != nil || !near(f.u.Dot(v), by) || !near(f.v.Dot(u), -by) {
				t.Fatalf("%v %v: %v %v, %v", axis, v, f.u, f.v, err)
			}
			if math.Abs(f.u.Dot(u)-1) > unit || math.Abs(f.v.Dot(v)-1) > unit {
				t.Fatalf("%v %v: %v %v", axis, v, f.u, f.v)
			}
			once, err := referenceNewFrame(Vec{}, axis, v.Scale(length))
			if err != nil || !sameFrameBits(f, once) {
				t.Fatalf("%v %v: %v %v, one pass gives %v %v, %v", axis, v, f.u, f.v, once.u, once.v, err)
			}
			again, err := NewFrame(f.Origin(), f.U(), f.V())
			if err != nil || !sameFrameBits(again, f) {
				t.Fatalf("%v %v: rebuilt as %v %v, %v", f.u, f.v, again.u, again.v, err)
			}
		}
	})
}

// TestNewFrameLosesOnlyWhatRoundsAway checks the first axes whose second component
// is gone after one pass: in the unit vector it is at most the smallest float.
func TestNewFrameLosesOnlyWhatRoundsAway(t *testing.T) {
	const least = math.SmallestNonzeroFloat64
	lost := 0
	for _, length := range []float64{1, 1 - unit, 1.5, 33, 49, 63, 64, 0x1p40, math.MaxFloat64} {
		for n := 1; n < 80; n++ {
			lean := float64(n) * least
			f, err := NewFrame(Vec{}, Vec{length, lean, 0}, Vec{0, 1, 1})
			once, onceErr := referenceNewFrame(Vec{}, Vec{length, lean, 0}, Vec{0, 1, 1})
			if err != nil || onceErr != nil {
				t.Fatalf("(%g, %g, 0): %v, %v", length, lean, err, onceErr)
			}
			if (f.u.Y == 0) != (once.u.Y == 0) {
				t.Fatalf("(%g, %g, 0): %v, one pass gives %v", length, lean, f.u, once.u)
			}
			if f.u.Y != 0 {
				continue
			}
			lost++
			if ratOf(lean).Cmp(new(big.Rat).Mul(ratOf(least), ratOf(length))) > 0 {
				t.Fatalf("(%g, %g, 0): the lean is gone from %v", length, lean, f.u)
			}
			if f.u.X != 1 {
				t.Fatalf("(%g, %g, 0): %v is not the world axis", length, lean, f.u)
			}
		}
	}
	if lost == 0 {
		t.Fatal("no component was lost")
	}
}

// TestNewFrameSecondPass gives the second pass the worst axes a first pass may
// hand on, unit vectors whose dot product is just below orthoTol, and in every
// other case a dot product between half and three times the limit.
func TestNewFrameSecondPass(t *testing.T) {
	rng := rand.New(rand.NewPCG(7, 48))
	for i := range 20000 {
		at := func() float64 { return math.Ldexp(rng.Float64()*2-1, -rng.IntN(2)*rng.IntN(1060)) }
		f, err := referenceNewFrame(Vec{}, Vec{at(), at(), 1}, Vec{1, at(), at()})
		if err != nil {
			t.Fatal(err)
		}
		tilt := (rng.Float64()*2 - 1) * 0.99 * orthoTol
		if i%2 == 1 {
			tilt = math.Copysign(6*unit*(0.5+2.5*rng.Float64()), tilt)
		}
		v := unitOf(f.v.Add(f.u.Scale(tilt)))
		got, err := Frame{u: f.u, v: v}.settled()
		if err != nil {
			t.Fatalf("case %d, %v %v: %v", i, f.u, v, err)
		}
		if !withinLimits(got.u, got.v) {
			t.Fatalf("case %d, %v %v: the axes %v %v are outside the limits", i, f.u, v, got.u, got.v)
		}
		if !(got.v.Dot(f.v) > 0.5) || !(got.u.Dot(f.u) > 0.5) {
			t.Fatalf("case %d, %v %v: an axis changed its side", i, f.u, v)
		}
	}
}

// TestNewFrameSecondPassSmallComponents pins what a second pass does to components
// near the smallest float. It can drop the one that v takes from the lean of u, and it
// keeps those that are representable in the result.
func TestNewFrameSecondPassSmallComponents(t *testing.T) {
	const least = math.SmallestNonzeroFloat64
	for _, tc := range []struct {
		name         string
		f            Frame
		wantU, wantV Vec
	}{
		{"dropped", Frame{u: Vec{1 - unit, least, 0}, v: Vec{8 * unit, 1, 0}}, Vec{1, least, 0}, Vec{Y: 1}},
		{"kept", Frame{u: Vec{1, 0, 0x1p-1000}, v: Vec{8 * unit, 1, 0}}, Vec{1, 0, 0x1p-1000}, Vec{0, 1, -0x1p-1050}},
	} {
		if !(math.Abs(tc.f.u.Dot(tc.f.v)) > 6*unit) {
			t.Fatalf("%s: no second pass over %v %v", tc.name, tc.f.u, tc.f.v)
		}
		got, err := tc.f.settled()
		if err != nil || got.u != tc.wantU || got.v != tc.wantV {
			t.Fatalf("%s: %v %v, %v", tc.name, got.u, got.v, err)
		}
		again, err := NewFrame(got.Origin(), got.U(), got.V())
		if err != nil || !sameFrameBits(again, got) {
			t.Fatalf("%s: %v %v became %v %v, %v", tc.name, got.u, got.v, again.u, again.v, err)
		}
	}
}

// TestReflectionUsesTheHeldNormal pins the refusal of an offset at MaxFloat64 when
// the held normal is longer than 1 by rounding. The exact normal gives that offset.
func TestReflectionUsesTheHeldNormal(t *testing.T) {
	origin := Vec{Z: math.MaxFloat64 / 2}
	f, err := NewFrame(origin, Vec{1 + 4*unit, 0x1p-200, 0}, Vec{Y: 1})
	if err != nil || f.N() != (Vec{Z: 1 + 4*unit}) {
		t.Fatalf("N %v, %v", f.N(), err)
	}
	if _, err := Reflection(f); !errors.Is(err, ErrNonFinite) {
		t.Fatalf("error %v", err)
	}
	f, err = NewFrame(origin, Vec{X: 1}, Vec{Y: 1})
	if err != nil {
		t.Fatal(err)
	}
	got, err := Reflection(f)
	if err != nil || got.Translation() != (Vec{Z: math.MaxFloat64}) {
		t.Fatalf("exact normal: %v, %v", got.Translation(), err)
	}
}

// TestNewFrameRefusesBeforeItKeeps checks that a bad origin or axis is refused
// with the same error as ever beside axes that would be kept.
func TestNewFrameRefusesBeforeItKeeps(t *testing.T) {
	x, y, none := Vec{X: 1}, Vec{Y: 1}, Vec{}
	for _, bad := range []float64{math.NaN(), math.Inf(1), math.Inf(-1)} {
		for _, tc := range []struct {
			origin, u, v Vec
			want         error
		}{
			{Vec{Z: bad}, x, y, ErrNonFinite},
			{Vec{Z: bad}, Vec{Z: bad}, y, ErrNonFinite},
			{Vec{Z: bad}, none, none, ErrNonFinite},
			{none, Vec{1, 0, bad}, y, ErrDegenerateFrame},
			{none, x, Vec{0, 1, bad}, ErrDegenerateFrame},
			{none, x, x, ErrDegenerateFrame},
		} {
			got, err := NewFrame(tc.origin, tc.u, tc.v)
			if !errors.Is(err, tc.want) {
				t.Fatalf("%v %v %v: error %v, want %v", tc.origin, tc.u, tc.v, err, tc.want)
			}
			if got != (Frame{}) {
				t.Fatalf("%v %v %v: a frame beside the error", tc.origin, tc.u, tc.v)
			}
		}
	}
}
