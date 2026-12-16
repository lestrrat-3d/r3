package r3

import (
	"errors"
	"math"
	"math/rand/v2"
	"testing"
)

// referenceNewFrame is NewFrame without its two rules for axes that are already
// orthonormal: every input goes through one pass.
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
	return math.Abs(u.Dot(u)-1) <= 0x1p-48 && math.Abs(v.Dot(v)-1) <= 0x1p-48 && math.Abs(u.Dot(v)) <= 0x1p-49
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
	return Vec{set(w.X), set(w.Y), set(w.Z)}, x == one || x == one*(1-0x1p-53)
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
		{"world axes a little long", Vec{X: 1 + 0x1p-49}, Vec{Y: 1 + 0x1p-49}},
		{"a lean on a world axis", Vec{X: 1}, Vec{0x1p-60, 1, 0}},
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
		if !withinLimits(p.u, p.v) && math.Abs(onceU.Dot(onceV)) <= 0x1p-49 && (!sameVecBits(got.u, onceU) || !sameVecBits(got.v, onceV)) {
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
	// 1 + 2⁻⁴⁹ squares to 1 + 2⁻⁴⁸ after rounding, and 1 − 2⁻⁴⁹ to 1 − 2⁻⁴⁸. The tiny
	// component beside it changes no sum and keeps the axis off the world axes.
	const tiny = 0x1p-200
	for _, tc := range []struct {
		name string
		u, v Vec
		kept bool
	}{
		{"long u at the limit", Vec{1 + 0x1p-49, 0, tiny}, Vec{Y: 1}, true},
		{"long u past it", Vec{1 + 0x1p-49 + 0x1p-52, 0, tiny}, Vec{Y: 1}, false},
		{"short u at the limit", Vec{1 - 0x1p-49, 0, tiny}, Vec{Y: 1}, true},
		{"short u past it", Vec{1 - 0x1p-49 - 0x1p-52, 0, tiny}, Vec{Y: 1}, false},
		{"long v at the limit", Vec{X: 1}, Vec{0, 1 + 0x1p-49, tiny}, true},
		{"long v past it", Vec{X: 1}, Vec{0, 1 + 0x1p-49 + 0x1p-52, tiny}, false},
		{"short v at the limit", Vec{X: 1}, Vec{0, 1 - 0x1p-49, tiny}, true},
		{"short v past it", Vec{X: 1}, Vec{0, 1 - 0x1p-49 - 0x1p-52, tiny}, false},
		{"tilt at the limit", Vec{1, 0, tiny}, Vec{0x1p-49, 1, 0}, true},
		{"tilt past it", Vec{1, 0, tiny}, Vec{0x1p-49 + 0x1p-101, 1, 0}, false},
		{"tilt back at the limit", Vec{1, 0, tiny}, Vec{-0x1p-49, 1, 0}, true},
		{"tilt back past it", Vec{1, 0, tiny}, Vec{-0x1p-49 - 0x1p-101, 1, 0}, false},
		{"tilt of a u beside a world axis", Vec{1, 0x1p-49, 0}, Vec{Y: 1}, true},
		{"tilt of a u by the smallest float", Vec{1, math.SmallestNonzeroFloat64, 0}, Vec{Y: 1}, true},
		{"tilt beside a world axis u", Vec{X: 1}, Vec{0x1p-49, 1, 0}, false},
		{"tilt of a subnormal beside it", Vec{X: 1}, Vec{math.SmallestNonzeroFloat64, 1, 0}, false},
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
		if err != nil || once.u.X != 1-0x1p-53 {
			t.Fatalf("one pass over %g along X and Y gives %v %v, %v", long, once.u, once.v, err)
		}
	}
	axes := []Vec{{X: 1}, {Y: 1}, {Z: 1}, {X: -1}, {Y: -1}, {Z: -1}}
	for _, long := range []float64{
		49, 1.0 / 49, 1 + 0x1p-49, 1 - 0x1p-49, 1 + 0x1p-52, 1 - 0x1p-53, 1e300, math.MaxFloat64, 1e-300, math.SmallestNonzeroFloat64,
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
	f, err := Frame{u: Vec{X: 1 - 0x1p-53}, v: Vec{Y: 0x1p-53 - 1}}.settled()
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
			for _, lean := range []float64{0x1p-40, 0x1p-48, 0x1p-49, 0x1p-53, 0x1p-60, 1e-300, math.SmallestNonzeroFloat64} {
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
			tilt = math.Copysign(0x1p-49*(0.5+2.5*rng.Float64()), tilt)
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
