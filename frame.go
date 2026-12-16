package r3

import (
	"errors"
	"math"
)

// ErrDegenerateFrame is returned by [NewFrame] when its axes are zero or
// collinear, so no orthonormal frame can be built from them.
var ErrDegenerateFrame = errors.New("r3: degenerate frame (zero or collinear axes)")

// orthoTol is how far the stored axes may drift from unit length / mutual
// orthogonality before [Frame.IsValid] rejects them.
const (
	orthoTol = 1e-9

	// Products of ordinary components stay normal and finite when each operand
	// is in this conservative range. Inputs outside it use the exponent-safe
	// constructor below.
	frameFastMin = 0x1p-511
	frameFastMax = 0x1p+511

	// frameKeepTol and frameKeepDotTol are how far the computed squared lengths and
	// the computed dot product of two axes may be from 1 and 0 for [NewFrame] to
	// store the axes as given. With e = 2⁻⁵³ and to first order, the two
	// constructors below return squared lengths whose computed value is within 20e
	// of 1 (12e where [Vec.Len] takes no Hypot), and [Frame.settled] leaves a dot
	// product within its limit. The limits are 32e and 16e, so they accept every
	// frame NewFrame returns.
	frameKeepTol    = 0x1p-48
	frameKeepDotTol = 0x1p-49
)

// Frame is a right-handed orthonormal coordinate frame in world space: an
// origin plus two in-plane unit axes U and V, up to rounding in the sense the
// package documentation defines. The normal N is the rounded U × V, derived and not
// stored, so the frame cannot disagree with its own normal.
//
// The fields are unexported: a Frame can only be created through [NewFrame],
// which enforces orthonormality. The zero value Frame{} is invalid (see
// [Frame.IsValid]); a caller that receives a Frame from outside must validate it
// before trusting it.
type Frame struct {
	origin, u, v Vec
}

// NewFrame returns a right-handed frame at origin, orthonormal up to rounding, whose
// first axis is along u and whose second axis lies in the u–v plane. The axes come back
// orthonormalized (u is kept; v is made perpendicular to u; both are normalized) —
// Gram–Schmidt in effect, though not by the projection that name suggests; see
// below. It returns [ErrDegenerateFrame] when u or v is zero, or when the two are
// collinear — there is then no plane, and any frame NewFrame handed back would be
// one it had invented.
//
// For axes that are already orthonormal to rounding, the frame's U and V are u and
// v themselves, bit for bit. That means each squared length, as computed, is within
// 2⁻⁴⁸ of 1 and the computed dot product within 2⁻⁴⁹ of 0. An axis along a world
// axis must be exactly that axis or its negative, and beside such a u the dot
// product must be 0. Every frame NewFrame returns has such axes, so
// NewFrame(f.Origin(), f.U(), f.V()) is f. A u that leans on a world axis v is kept
// with its lean, even one of the smallest float64: (1, 5e-324, 0) beside (0, 1, 0)
// stays as it is. A caller that needs a world axis must compare the components.
//
// A U or V along a world axis comes out with 1 or −1 as its one nonzero component.
//
// It returns [ErrNonFinite] when origin has a NaN or infinite component: the
// origin is stored as given, not normalized, so nothing downstream would
// catch it — and a frame with a NaN origin poisons every point that passes
// through [Frame.ToWorld] or [FromFrame]. That case is [ErrNonFinite] and not
// [ErrDegenerateFrame] because the axes are fine; it is the position that is
// not a position. ErrDegenerateFrame stays reserved for what it says: zero or
// collinear AXES (a non-finite AXIS is reported as ErrDegenerateFrame too — it is
// no direction, and that is the shipped contract).
//
// Axis MAGNITUDE is not a reason for refusal, however large, and neither is a
// wide dynamic range WITHIN an axis — down to the smallest denormal.
//
// Collinearity does have a floor, though, and it is deliberate — but it is a
// floor on EVIDENCE, not on angle. A cross determinant that is the CANCELLATION
// RESIDUE of two nearly-equal products (within ~2 ULP of them) is treated as
// zero: at that level the bits cannot say whether the caller meant a razor-thin
// real plane or handed in collinear input rounded by its own arithmetic —
// v = 1.1*u, stored, leaves the same one-ulp residue as an axis
// deliberately one ulp off — and a frame built there would carry a normal whose
// direction is that rounding noise. NewFrame prefers the conservative error to
// the fabricated normal. When the evidence is UNCANCELLED, no angle is too
// small: a plane whose perpendicular rides entirely on a clean 1e-20 component
// (an angle of ~1e-328 rad against MaxFloat64-scale axes) builds,
// because its determinant is a real value, not the tail of a subtraction. For
// axes of ordinary, comparable magnitude the two coincide: the practical floor
// is ~2 ULP of angle (~5e-16 rad), and a real 1e-13 rad plane builds fine.
//
// # Everything is judged on the axes AS GIVEN
//
// Collinearity is decided by the normal n = u × v, computed from the ORIGINAL u and
// v — not from a normalized u. Normalizing first is not the same question: it
// ROUNDS, and what it rounds away can be the entire evidence of degeneracy. For
// u = (MaxFloat64/2, 1e-20, 0) the unit vector is (0.9999999999999999, 0, 0) — the
// 1e-20 underflowed — so v = 2·u, which is LITERALLY collinear and spans no plane,
// showed a perpendicular against that ROUNDED u and got a frame built out of
// nothing. Judging n on the axes themselves makes the exactly-collinear case an
// exactly zero cross product, which is refused.
//
// The in-plane perpendicular then comes from a SECOND cross with the original u,
//
//	perp  =  n × u  =  (u × v) × u  =  v·(u·u) − u·(u·v)
//
// which is Lagrange's formula, and is |u|² times the Gram–Schmidt perpendicular:
// the same vector, a POSITIVE multiple, so V lands on the side of u that the
// caller's v was on. The operand order is load-bearing at both crosses — u × v, and
// then n × u, not u × n. Reversing either negates perp, which flips V, hence
// N = U × V, and silently inverts the frame's handedness.
//
// # Why the perpendicular is not a projection
//
// The textbook Gram–Schmidt perpendicular, v − un·(v·un), cannot be computed for
// such axes, and no rescaling saves it: it must first form the scalar v·un, and
// for u = (1, 1, 0) with v = (MaxFloat64, MaxFloat64, SmallestNonzeroFloat64) that
// scalar is √2·MaxFloat64 — a number float64 DOES NOT HAVE. The projection
// overflows to +Inf on the way to a perpendicular, (0, 0, 1), that is perfectly
// ordinary. Scaling v down first only trades the fault for its mirror image: the
// quarter that keeps the projection finite flushes that denormal Z — the whole of
// the perpendicular — to zero. Either way NewFrame reported "degenerate axes"
// about axes that are finite and plainly not collinear.
//
// The double cross does not form that scalar. The huge components cancel INSIDE the
// cross product, where they cancel against each other rather than against a sum
// that has already overflowed: for the pair above, u × v is (5e−324, −5e−324, 0),
// and crossing that with u recovers the Z direction the denormal was carrying,
// undisturbed. Only the DIRECTION of perp is wanted — it is normalized immediately
// — so its magnitude need not be reconstructed, and any scaling applied along
// the way can simply be left in place.
//
// # The two things the deciding cross product needs
//
//   - Range. A cross product component is a difference of two products whose true
//     values span MaxFloat64² down past the denormals, and float64 cannot hold
//     either end (u × v overflows for u = (Max, Max, Max), v = (Max, Max, −Max)).
//     No vector-level rescaling fixes that: components can span more than 600
//     decimal orders (u = (Max/2, Max/2, 1e-20)), and the representable range
//     below 1.0 is only ~308 orders plus the denormals, so scaling such a vector
//     by ITS OWN largest component — any variant of it — flushes the small
//     component that decides collinearity, and the "collinear or not" verdict
//     comes back wrong. So the deciding cross is not computed in float64's range
//     at all: [Vec.crossExp] carries each component in (mantissa, exponent) form,
//     where nothing can overflow or underflow between the axes and the verdict.
//   - Collinearity. The cross product of collinear axes is zero — the right signal,
//     and the one degeneracy check this needs — but in float64 two enormous products
//     cancelling leave a last-bit residue behind instead of a clean zero, and a
//     residue is a direction. The kernel zeroes any component that lies within the
//     rounding band of the two products that formed it (the same band
//     [Vec.crossFiltered] applies, taken on the aligned mantissas), so collinear
//     axes produce an exactly zero cross product and are refused, while a denormal
//     perpendicular that no rounding touched survives.
//
// Both axes are then normalized scale-free (see [Vec.direction]) rather than through
// [Vec.Normalize], whose zeroLen floor is sized for vectors of order one and would
// call a legitimate 1e-20 perpendicular "degenerate" for being small.
func NewFrame(origin, u, v Vec) (Frame, error) {
	if !origin.isFinite() {
		return Frame{}, ErrNonFinite
	}
	// A non-finite AXIS is ErrDegenerateFrame, not ErrNonFinite — the shipped
	// contract. Checked here rather than left to fall out of the arithmetic, so it
	// cannot depend on which of NaN's many products happens to arise below.
	if !u.isFinite() || !v.isFinite() {
		return Frame{}, ErrDegenerateFrame
	}
	if framePairKept(u, v) {
		return Frame{origin: origin, u: u, v: v}, nil
	}
	if f, ok := newFrameFast(origin, u, v); ok {
		return f.settled()
	}
	f, err := newFrameSafe(origin, u, v)
	if err != nil {
		return Frame{}, err
	}
	return f.settled()
}

// settled finishes f, the result of one pass over a pair of axes. It makes axes
// along a world axis exact, and it runs a second pass over f's own axes when their
// dot product is not within frameKeepDotTol. The first pass checks that only at
// orthoTol. Unit axes that are orthogonal within orthoTol are far from collinear,
// so the second pass is never refused and its dot product is within 9e of 0 (e as
// in [frameKeepTol]).
//
// V is a cross product with U, so beside a U along a world axis its component there
// is 0 after either pass.
func (f Frame) settled() (Frame, error) {
	f.u, f.v = snapWorldAxis(f.u), snapWorldAxis(f.v)
	if absCmp(f.u.Dot(f.v)) <= frameKeepDotTol {
		return f, nil
	}
	f, err := newFrameSafe(f.origin, f.u, f.v)
	if err != nil {
		return Frame{}, err
	}
	f.u, f.v = snapWorldAxis(f.u), snapWorldAxis(f.v)
	return f, nil
}

// worldAxis returns w with its only nonzero component set to 1 or −1 by its sign,
// and whether w has just one nonzero component.
func worldAxis(w Vec) (Vec, bool) {
	switch {
	case w.X != 0 && w.Y == 0 && w.Z == 0:
		w.X = math.Copysign(1, w.X)
	case w.Y != 0 && w.Z == 0 && w.X == 0:
		w.Y = math.Copysign(1, w.Y)
	case w.Z != 0 && w.X == 0 && w.Y == 0:
		w.Z = math.Copysign(1, w.Z)
	default:
		return w, false
	}
	return w, true
}

// snapWorldAxis returns the world axis that w lies along, or w itself. A unit
// vector computed along a world axis has 1 or 1−2⁻⁵³ there, because the reciprocal
// of its length is rounded.
func snapWorldAxis(w Vec) Vec {
	w, _ = worldAxis(w)
	return w
}

// framePairKept reports whether [NewFrame] stores u and v as given. Each product
// in [Vec.Dot] is rounded on its own, so the answer for a pair is the same on
// every architecture.
//
// A v that leans on a u along a world axis is not kept, however little it leans: one
// pass removes the lean exactly, and callers read exact world axes as such.
func framePairKept(u, v Vec) bool {
	dotTol := frameKeepDotTol
	if _, ok := worldAxis(u); ok {
		dotTol = 0
	}
	return snapWorldAxis(u) == u && snapWorldAxis(v) == v &&
		absCmp(u.Dot(u)-1) <= frameKeepTol &&
		absCmp(v.Dot(v)-1) <= frameKeepTol &&
		absCmp(u.Dot(v)) <= dotTol
}

func newFrameFast(origin, u, v Vec) (Frame, bool) {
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
	if !ok {
		return Frame{}, false
	}
	if !(math.Abs(un.Dot(vn)) <= orthoTol) {
		return Frame{}, false
	}
	return Frame{origin: origin, u: un, v: vn}, true
}

func newFrameSafe(origin, u, v Vec) (Frame, error) {
	// The plane normal, from the axes AS GIVEN — no normalization or rescaling has
	// touched them, so nothing has been rounded or flushed away. The exponent-
	// tracked kernel makes the zero-or-not call per component at the mantissa
	// level, where neither a MaxFloat64² product nor a 1e-20 straggler 600 decimal
	// orders below it can be lost to float64's exponent range. A zero result is the
	// degeneracy: u is zero, or v is, or the two are collinear as far as their
	// products can tell. THIS is the degeneracy test; the orthonormality post-check below
	// cannot be, because V is perpendicular to U by construction and would pass it
	// whatever nonsense it was built from.
	nDir, ok := u.crossExp(v).direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	un, ok := u.direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	// perp = n × u = (u × v) × u = |u|²·(v − û·(v·û)): the Gram–Schmidt
	// perpendicular scaled by a POSITIVE factor, so it points to v's side of u. The
	// operand order fixes the sign; u × n is this vector negated, and would invert
	// the frame's handedness. Only DIRECTIONS matter from here on, so the cross is
	// taken between the two directions: their components are at most 1 up to
	// rounding, so the plain filtered cross cannot overflow.
	//
	// Reducing u to its direction is safe HERE in a way it was NOT safe one step
	// up: the degeneracy decision no longer depends on it, and a component of u
	// sitting more than 2⁻¹⁰⁷⁴ RELATIVE below u's largest one — the only kind
	// direction() can flush — cannot be represented in a unit vector anyway, so
	// nothing decisive is lost where it matters.
	perp := nDir.crossFiltered(un)
	// perp is taken for its DIRECTION, so it is normalized scale-free: its length is
	// legitimately 1e-20 for u = X, v = (MaxFloat64, 1e-20, 0), and Normalize's
	// zeroLen floor — a divide-by-zero guard sized for vectors of order one — would
	// call that direction "degenerate" merely for being small.
	vn, ok := perp.direction()
	if !ok {
		return Frame{}, ErrDegenerateFrame
	}
	// ASK whether the perpendicular is perpendicular, at the same tolerance
	// [Frame.IsValid] will hold it to: a frame NewFrame returns always passes
	// IsValid. Phrased positively, so a NaN that got this far fails it. It is a
	// post-check on the arithmetic, not the degeneracy signal — that was n above.
	if !(math.Abs(un.Dot(vn)) <= orthoTol) {
		return Frame{}, ErrDegenerateFrame
	}
	return Frame{origin: origin, u: un, v: vn}, nil
}

func frameFastVec(v Vec) bool {
	return frameFastComponent(v.X) && frameFastComponent(v.Y) && frameFastComponent(v.Z)
}

func frameFastComponent(v float64) bool {
	if v == 0 {
		return true
	}
	v = math.Abs(v)
	return v >= frameFastMin && v <= frameFastMax
}

func frameFastCross(a, b, cross Vec) bool {
	return frameFastCrossComponent(a.Y, b.Z, a.Z, b.Y, cross.X) &&
		frameFastCrossComponent(a.Z, b.X, a.X, b.Z, cross.Y) &&
		frameFastCrossComponent(a.X, b.Y, a.Y, b.X, cross.Z)
}

func frameFastCrossComponent(a, b, c, d, result float64) bool {
	if result == 0 {
		return true
	}
	p, q := a*b, c*d
	return math.Abs(result) >= frameFastMin &&
		math.Abs(result) > crossNoise*(math.Abs(p)+math.Abs(q))
}

func frameFastDirection(v Vec) (Vec, bool) {
	maxAbs := math.Max(math.Abs(v.X), math.Max(math.Abs(v.Y), math.Abs(v.Z)))
	if !(maxAbs > 0 && maxAbs <= math.MaxFloat64) {
		return Vec{}, false
	}
	minAbs := maxAbs
	if v.X != 0 {
		minAbs = math.Min(minAbs, math.Abs(v.X))
	}
	if v.Y != 0 {
		minAbs = math.Min(minAbs, math.Abs(v.Y))
	}
	if v.Z != 0 {
		minAbs = math.Min(minAbs, math.Abs(v.Z))
	}
	if minAbs < math.Ldexp(maxAbs, -1073) {
		return Vec{}, false
	}
	l := v.Len()
	if !(l > 0 && l <= math.MaxFloat64) {
		return Vec{}, false
	}
	return v.Scale(1 / l), true
}

// Origin returns the world position of the frame's local (0, 0, 0).
func (f Frame) Origin() Vec { return f.origin }

// U returns the frame's first in-plane unit axis.
func (f Frame) U() Vec { return f.u }

// V returns the frame's second in-plane unit axis.
func (f Frame) V() Vec { return f.v }

// N returns the frame's normal, the cross product of U and V as held and rounded.
// It is derived on every call, not stored. It is a world axis or its negative when U
// and V both are. The package documentation states how close its length is to 1.
func (f Frame) N() Vec { return f.u.Cross(f.v) }

// IsValid reports whether the frame's origin is finite and its axes are orthonormal
// within 1e-9: each length, as computed, that close to 1 and their dot product, as
// computed, that close to 0. The zero value Frame{} is not valid. Use it to
// vet a frame supplied by a caller before building geometry on it.
//
// A NaN or infinite component — in an axis OR in the origin — makes f invalid.
// The origin counts: a frame anchored nowhere maps every local coordinate to
// NaN, which is no more a frame than one with a collapsed axis. Every check is
// phrased positively (!(x <= tol) rather than x > tol) so that a comparison
// against NaN — which is false whichever way it is written — rejects rather than
// admits.
func (f Frame) IsValid() bool {
	if !f.origin.isFinite() {
		return false
	}
	if !(absCmp(f.u.Len()-1) <= orthoTol) {
		return false
	}
	if !(absCmp(f.v.Len()-1) <= orthoTol) {
		return false
	}
	return absCmp(f.u.Dot(f.v)) <= orthoTol
}

// Equal reports whether f and o agree within tol, comparing the origin and both
// in-plane axes. The normal is derived from the axes, so it needs no separate
// check.
//
// tol is a comparison tolerance chosen by the caller. It is unrelated to the
// fixed threshold [Frame.IsValid] uses to police orthonormality.
func (f Frame) Equal(o Frame, tol float64) bool {
	return f.origin.Equal(o.origin, tol) &&
		f.u.Equal(o.u, tol) &&
		f.v.Equal(o.v, tol)
}

// ToWorld maps a local coordinate (u along U, v along V, w along N) to world
// space.
//
// It shares the package's accepted per-point limit: the terms are summed in a
// fixed order, so a coordinate near [math.MaxFloat64] can drive an intermediate
// sum to ±Inf even when the true result is representable. ToWorld is infallible
// and so returns that non-finite Vec rather than an error — a wrong answer, not a
// refusal. It is the same trade [Transform.ApplyDir] documents, for the same
// reason (this runs once per point), and it cannot arise at any magnitude a real
// model contains. A caller working out at MaxFloat64 must check the result.
func (f Frame) ToWorld(local Vec) Vec {
	nx := float64(f.u.Y*f.v.Z) - float64(f.u.Z*f.v.Y)
	ny := float64(f.u.Z*f.v.X) - float64(f.u.X*f.v.Z)
	nz := float64(f.u.X*f.v.Y) - float64(f.u.Y*f.v.X)

	x := f.origin.X + float64(f.u.X*local.X)
	x += float64(f.v.X * local.Y)
	x += float64(nx * local.Z)
	y := f.origin.Y + float64(f.u.Y*local.X)
	y += float64(f.v.Y * local.Y)
	y += float64(ny * local.Z)
	z := f.origin.Z + float64(f.u.Z*local.X)
	z += float64(f.v.Z * local.Y)
	z += float64(nz * local.Z)
	return Vec{x, y, z}
}

// ToWorldUV maps an in-plane 2D point (u, v) — the currency of a planar sketch
// — to world space (w = 0).
//
// It carries the same accepted per-point overflow limit as [Frame.ToWorld]: the
// terms are summed in a fixed order, so coordinates near [math.MaxFloat64] can
// drive an intermediate sum to ±Inf even when the true result is representable.
// ToWorldUV is infallible and so returns a Vec with a non-finite component rather
// than an error — a wrong answer, not a refusal, which the caller must check for
// itself at those magnitudes.
func (f Frame) ToWorldUV(u, v float64) Vec {
	x := f.origin.X + float64(f.u.X*u)
	x += float64(f.v.X * v)
	y := f.origin.Y + float64(f.u.Y*u)
	y += float64(f.v.Y * v)
	z := f.origin.Z + float64(f.u.Z*u)
	z += float64(f.v.Z * v)
	return Vec{x, y, z}
}

// ToLocal maps a world point to local coordinates. The third component is the
// projection on N, the normal as held: the signed distance off the plane, up to
// rounding. ToLocal applies the transpose of ToWorld's linear map, which undoes that
// map up to rounding; the package documentation states how closely. The subtraction
// of the origin and the arithmetic of the two calls add their own rounding.
//
// It carries the same accepted per-point overflow limit as [Frame.ToWorld],
// through the dot products. Each sums its terms in a fixed order, so a world point
// near [math.MaxFloat64] can drive an intermediate sum — or the world−origin
// subtraction ahead of it — to ±Inf where the true local coordinate was
// representable. ToLocal is infallible and so returns a Vec with a non-finite
// component rather than an error: a wrong answer, not a refusal, and one the caller
// must check for at those magnitudes.
func (f Frame) ToLocal(world Vec) Vec {
	dx := world.X - f.origin.X
	dy := world.Y - f.origin.Y
	dz := world.Z - f.origin.Z
	nx := float64(f.u.Y*f.v.Z) - float64(f.u.Z*f.v.Y)
	ny := float64(f.u.Z*f.v.X) - float64(f.u.X*f.v.Z)
	nz := float64(f.u.X*f.v.Y) - float64(f.u.Y*f.v.X)

	x := float64(dx*f.u.X) + float64(dy*f.u.Y)
	x += float64(dz * f.u.Z)
	y := float64(dx*f.v.X) + float64(dy*f.v.Y)
	y += float64(dz * f.v.Z)
	z := float64(dx*nx) + float64(dy*ny)
	z += float64(dz * nz)
	return Vec{x, y, z}
}
