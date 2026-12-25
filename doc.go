// Package r3 is a self-contained coordinate-math layer for Euclidean 3-space
// (ℝ³): a [Vec] vector type, an orthonormal right-handed [Frame] that carries
// the bidirectional transform between a plane's local (u, v, w) coordinates and
// world (x, y, z), and a [Transform] that is a rigid motion of the space itself.
// A proper Transform reads back as a screw motion — its axis line, angle and
// slide ([Transform.Screw]) — and [Transform.Interpolate] walks the screw
// joining two poses.
//
// # Scope
//
// The package holds what *lives in* 3-space and what *acts on* it — vectors,
// frames, and the transforms between them — and nothing else. It carries no
// document state and knows nothing of any application layered on top of it.
// 3D *shapes* (spheres, boxes, surfaces, solids) are deliberately out of scope:
// they belong to a geometry layer above, which imports this one for its
// coordinates.
//
// github.com/lestrrat-3d/units is the ONLY non-stdlib dependency a build of this
// package pulls in (it is what `go list -deps .` reports beyond the standard
// library), and it is a shallow one: the package code of units imports nothing
// but the standard library itself, so the build graph stops there. (units
// requires testify to run its own tests; that is a test-only dependency of units
// and never reaches a build.) Angles are typed: see [Rotation].
//
// # Invariants
//
// A [Frame] is ALWAYS orthonormal and right-handed. The only way to obtain one
// is [NewFrame], which orthonormalizes its axes and rejects degenerate input;
// the zero value Frame{} is invalid and is reported as such by [Frame.IsValid]
// so callers that accept a frame from outside can reject it.
// Because the axes are orthonormal, the inverse transform [Frame.ToLocal] is
// three dot products (the transpose), never a matrix solve.
//
// That holds up to rounding. [NewFrame] stores axes that are orthonormal up to
// rounding as given, so a frame rebuilt from its own origin and axes is the same
// frame, bit for bit. The length of [Frame.N] is within 1.8e-15 of 1, and the
// transpose undoes the linear map of [Frame.ToWorld] to within 4e-15 of a vector's
// length. The calls round on top of that.
//
// A [Transform] is ALWAYS an isometry up to rounding: distances and angles survive
// it, and scale, shear and projection are unrepresentable rather than merely
// discouraged. Nothing in the package can produce one of those, because every
// operation that yields a Transform — the constructors [Translation], [Rotation],
// [RotationAround], [Reflection], [FromFrame], [FromBasis], and the derivations
// [Transform.Then], [Transform.Inverse], [Screw.At] and [Transform.Interpolate]
// (and [Transform.Screw], which refuses a reflection) — validates what it produces, not
// merely what it consumes, and returns an error otherwise. [Identity] is the only
// infallible one, because it takes no input and has nothing to get wrong. A normal
// under a rigid motion transforms like a direction, so [Transform.ApplyDir] carries it
// up to the same rounding, with no inverse transpose anywhere in the package.
// [FromFrame] and [Reflection] carry over the rounding of the axes the frame holds, so
// their determinant is positive and negative, and 1 and −1 up to that.
//
// [Transform.Inverse] is the transpose, never a solve, and it undoes the linear part
// up to rounding. The transpose inverts a TRULY orthonormal basis and nothing else:
// for a basis skewed by even 7e-10 it is an approximation whose round trip drifts by
// about 1e-8. So the linear part that a constructor returns is orthonormal up to
// rounding, not merely within the 1e-9 tolerance that ADMITS one. [FromBasis], the
// one door a stored-and-reloaded basis comes in through, therefore orthonormalizes
// what it admits (Gram–Schmidt, as [NewFrame] does for a Frame's axes) instead of
// storing it verbatim. Admission is unchanged: a scale, a shear, a collapse are
// still rejected with [ErrNotOrthonormal] rather than silently corrected into a
// transform the caller never described. What is snapped straight is drift at the
// level of the tolerance itself. Handedness survives — an improper basis (a negative
// determinant) comes back improper, because all three vectors are orthonormalized in
// turn rather than the third being re-derived as EX × EY, which would quietly flip a
// reflection into a rotation. [Transform.Then] does the same with a product whose
// rounding has added up past 2⁻⁴⁸, so a long chain of placements stays rigid too.
//
// Nothing non-finite may enter either type. A NaN or infinite angle, position,
// origin or translation is rejected with [ErrNonFinite] — and so is a
// translation that OVERFLOWS to infinity while every input was individually
// finite. That is not a corner case of one constructor: [Reflection] does it for
// a mirror plane far enough from the origin, [RotationAround] for a pivot far
// enough out, and [Transform.Then] and [Transform.Inverse] for the composition
// or the inverse of transforms that are each themselves valid. All of them are
// fallible, so all of them can say so. A Transform that exists is finite, and a rigid
// motion up to rounding.
//
// Bigness alone is not a fault, and neither is smallness beside it; the package
// goes out of its way to treat neither as one. A vector whose length overflows
// still has a direction, and the COLD paths — [NewFrame]'s orthonormalization,
// [Reflection]'s plane offset — do their arithmetic scaled, so an axis or a mirror
// plane out at MaxFloat64 is built rather than refused. The scaling is applied to
// the PRODUCTS of a dot product, never to the vector going into it: scaling the
// vector by its own largest component would flush a small-but-decisive component
// away, and a mirror plane at (MaxFloat64, 0, 1e-20) would then be reflected
// across as if it passed through the origin — silently, since nothing about the
// answer is infinite or NaN. And where BOTH failure modes threaten at once —
// [NewFrame]'s deciding cross product, whose determinants can overflow at one end
// while the whole case turns on a denormal at the other — no vector-level scaling
// can work at all: a float64 vector spanning more than ~600 decimal orders cannot
// be brought to any common scale without losing its bottom end. So NewFrame
// computes each cross determinant a·d − b·c in (mantissa, exponent) form via
// Frexp: mantissa products live in (0.25, 1) and can neither overflow nor
// underflow, exponents are exact integers, and collinearity is judged on the axes
// AS GIVEN — normalizing first would round away the very component that proves
// two axes span no plane. These paths run once per frame or per feature, so the
// care costs nothing.
//
// That judgement has a floor, documented rather than hidden — and it is a floor
// on EVIDENCE, not a blanket angular cutoff. A determinant that is the
// cancellation residue of two nearly-equal products (within ~2 ULP of them) is
// indistinguishable from collinear input rounded by the caller's own arithmetic
// — v = 1.1*u, stored, leaves the same one-ulp residue as a deliberately
// one-ulp-off axis — so [NewFrame] rejects it as [ErrDegenerateFrame] rather
// than fabricate a normal from rounding noise. An UNCANCELLED determinant is
// evidence at any magnitude: a perpendicular riding on a clean 1e-20 component
// against MaxFloat64-scale axes (an angle of ~1e-328 rad) builds exactly. For
// axes of comparable magnitude the practical floor is ~2 ULP of angle
// (~5e-16 rad); a real 1e-13 rad plane — seven orders below orthoTol — still
// builds.
//
// The PER-POINT mappings are the accepted exception, and there are five of them:
// [Transform.Apply], [Transform.ApplyDir], [Frame.ToWorld], [Frame.ToWorldUV] and
// [Frame.ToLocal]. Each sums its terms in a fixed order, so an intermediate sum
// can reach ±Inf where the exact result is perfectly representable — with a basis
// row of (⅔, ⅔, −⅓), ⅔·Max + ⅔·Max is +Inf before the −⅓·Max that would have
// brought it back. These run once per transformed point and are the hottest code
// here; overflow-safe accumulation would tax every point forever to serve
// coordinates that cannot exist (this library's unit is the millimetre; 1e308 mm
// is some 1e289 light-years).
//
// Be precise about what that costs, because it is NOT uniform:
//
//   - A Transform is never silently wrong. [Transform.Then] and
//     [Transform.Inverse] are fallible: they catch the ±Inf and return
//     [ErrNonFinite], conservatively refusing a composition whose true value was
//     representable. The isometry invariant stands.
//   - The five mappings above are infallible — they have no error to return — so
//     called directly with coordinates near MaxFloat64 they hand back a Vec with a
//     non-finite component. That IS a wrong answer rather than an error, in
//     [Frame]'s world/local mapping exactly as much as in [Transform]'s. A caller
//     working at those magnitudes must check the returned Vec itself.
//
// See [Transform.ApplyDir].
//
// The price is that composing is fallible:
//
//	spin, err := r3.RotationAround(pivot, axis, units.Degrees(90)) // handle err
//	lift, err := r3.Translation(r3.NewVec(0, 0, 5))                // handle err
//	place, err := spin.Then(lift)                                  // handle err
//	back, err := place.Inverse()                                   // handle err
//
// which is the honest bill for the invariant: an err that is always nil in
// ordinary use is a small tax, and a silently infinite placement is not.
//
// [Vec.Normalize] returns a boolean rather than fabricating a unit vector from
// a zero vector; it is a divide-by-zero guard, not a geometric tolerance. But it
// is a guard against zero, NOT against bigness: a vector whose length overflows,
// such as (MaxFloat64, MaxFloat64, 0), still has a perfectly good direction, and
// Normalize returns it. The same refusal to invent geometry — and the same
// refusal to condemn geometry that is merely large — runs through the package:
// [Rotation] rejects a zero axis instead of picking one, and rejects an angle
// that is not an angle — including the zero units.Value, so a forgotten field
// cannot pass for a deliberate 0°.
//
// # Determinism
//
// Every result is the same float64 on every architecture. The Go spec lets a
// compiler fuse an unrounded x*y + z into one fused multiply-add, and
// architectures choose differently: arm64 fuses, amd64 does only when built for
// GOAMD64=v3 or later. A fused result can differ in its last bit, and a caller
// that publishes a measurement must not publish a number that depends on the
// machine. So every product in the package that feeds a sum or a difference is
// rounded explicitly with float64(...), which the spec says forbids the fusion:
// [Vec.Dot], [Vec.Cross], [Vec.Scale], [Vec.Len], [SymmetricTensor.Apply], the
// per-point mappings above, and the internal kernels they share. A
// [Vec.Scale] result added to another vector therefore rounds the same way
// whether or not the compiler inlines it into the caller.
package r3
