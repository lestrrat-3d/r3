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
// A [Frame] is orthonormal and right-handed up to rounding, as defined below. The
// only way to obtain one is [NewFrame], which orthonormalizes its axes and rejects
// degenerate input; the zero value Frame{} is invalid and is reported as such by
// [Frame.IsValid] so callers that accept a frame from outside can reject it.
// Axes that are already orthonormal to rounding are stored as given, so a frame
// rebuilt from its own origin and axes is the same frame, bit for bit.
// [Frame.ToLocal] uses the transpose, three dot products, not a matrix solve.
//
// A [Transform] is a rigid motion up to rounding: scale, shear and projection are
// refused rather than merely discouraged. Every operation that yields a Transform —
// the constructors [Translation], [Rotation], [RotationAround], [Reflection],
// [FromFrame], [FromBasis], and the derivations [Transform.Then],
// [Transform.Inverse], [Screw.At] and [Transform.Interpolate] — returns an error
// rather than a Transform outside the limits below. [Identity] is the only
// infallible one, because it takes no input and has nothing to get wrong. The limits
// are why a normal transforms like a direction ([Transform.ApplyDir]) with no
// inverse transpose anywhere in the package. [Transform.Screw] reads a Transform
// back as a screw and refuses a reflection.
//
// [Transform.Inverse] uses the transpose, not a solve. The transpose undoes a linear
// part as closely as that part is orthonormal: with EX·EY = 7e-10, the point
// (10, 10, 0) comes back about 1e-8 away. [FromBasis], the one door a
// stored-and-reloaded basis comes in through, therefore orthonormalizes what it
// admits (Gram–Schmidt) instead of storing it verbatim. A scale, a shear or a
// collapse beyond the tolerance is rejected with [ErrNotOrthonormal] rather than
// corrected into a transform the caller did not describe. What is corrected is scale
// and shear at the level of the tolerance itself. Handedness survives: an improper
// basis (negative determinant) comes back improper, because all three vectors are
// orthonormalized in turn rather than the third being re-derived as EX × EY, which
// would flip a reflection into a rotation.
//
// # Up to rounding
//
// Axes and bases are float64 values, so "unit", "orthonormal", "isometry", "rigid
// motion" and "inverse" hold up to rounding wherever this package uses them. The
// limits of a linear map below are those of its held values, read as real numbers:
//
//   - A [Frame] holds axes U and V whose computed squared lengths are within 2⁻⁴⁸ of
//     1 and whose computed dot product is within 2⁻⁴⁹ of 0. [Frame.N] is their
//     rounded cross product, with a length within 4.3e-15 of 1.
//   - [Frame.ToWorld] and [FromFrame] apply the linear map L with the columns U, V
//     and N, and then add the origin. [Frame.ToLocal] subtracts the origin and then
//     applies Lᵀ. L keeps a length to within 5e-15 of itself, its determinant is
//     within 8.3e-15 of 1, and Lᵀ undoes it to within 9e-15 of the vector's length.
//     Where U and V are world axes or their negatives, N is one too, and Lᵀ is the
//     inverse of L with no error.
//   - The linear part of a [Reflection] is computed from N. It keeps a length to
//     within 2e-14 of itself, and its transpose undoes it to within 4e-14.
//   - [Rotation], [RotationAround] and [FromBasis] carry the rounding of the
//     operations that compute their basis. The linear part of [Identity] and
//     [Translation] is the identity matrix.
//   - [Transform.Then] multiplies two linear parts, so the error grows along a chain.
//   - [Transform.Screw], [Screw.At] and [Transform.Interpolate] describe the ideal
//     motion a Transform stands for. Their results carry rounding, and how far the
//     linear part is from orthonormal.
//   - [Transform.IsValid] takes a computed column length within 1e-9 of 1 and a
//     computed dot product of two columns within 1e-9 of 0. [RotationAround],
//     [Transform.Then], [Transform.Inverse] and [Screw.At] check their result that
//     way. [Translation] and [Rotation] check what they are given. [FromFrame] checks
//     the frame and copies it. [Reflection] checks the frame and the translation it
//     computes. [FromBasis] checks the basis and the translation it is given, and then
//     corrects the basis.
//   - Applying a map rounds once more for each product and sum, in proportion to the
//     largest term, the origin or translation included. Far from the origin this can
//     be more than all of the above. Two ways to compute one point, such as
//     [Frame.ToWorld] and the [Transform] of the same frame, can round differently.
//
// Nothing non-finite may enter either type. A NaN or infinite angle, position,
// origin or translation is rejected with [ErrNonFinite] — and so is a
// translation that OVERFLOWS to infinity while every input was individually
// finite. That is not a corner case of one constructor: [Reflection] does it for
// a mirror plane whose computed offset overflows, [RotationAround] for a pivot far
// enough out, and [Transform.Then] and [Transform.Inverse] for the composition
// or the inverse of transforms that are each themselves valid. All of them are
// fallible, so all of them can say so. A Transform that exists is finite.
//
// Bigness alone is not a fault, and neither is smallness beside it; the package
// goes out of its way to treat neither as one. A vector whose length overflows
// still has a direction, and the COLD paths — [NewFrame]'s orthonormalization,
// [Reflection]'s plane offset — do their arithmetic scaled. An axis out at
// MaxFloat64 is built rather than refused, and so is a mirror plane out there whose
// computed offset is finite. The scaling is applied to
// the PRODUCTS of a dot product, not to the vector going into it: scaling the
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
// underflow, exponents are integers, and collinearity is judged on the axes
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
// against MaxFloat64-scale axes (an angle of ~1e-328 rad) builds. For
// axes of comparable magnitude the practical floor is ~2 ULP of angle
// (~5e-16 rad); a real 1e-13 rad plane — seven orders below orthoTol — still
// builds.
//
// The PER-POINT mappings are the accepted exception, and there are five of them:
// [Transform.Apply], [Transform.ApplyDir], [Frame.ToWorld], [Frame.ToWorldUV] and
// [Frame.ToLocal]. Each sums its terms in a fixed order, so an intermediate sum
// can reach ±Inf where the true result is perfectly representable — with a basis
// row of (⅔, ⅔, −⅓), ⅔·Max + ⅔·Max is +Inf before the −⅓·Max that would have
// brought it back. These run once per transformed point and are the hottest code
// here; overflow-safe accumulation would tax every point forever to serve
// coordinates that cannot exist (this library's unit is the millimetre; 1e308 mm
// is some 1e289 light-years).
//
// Be precise about what that costs, because it is NOT uniform:
//
//   - A Transform never holds the overflow. [Transform.Then] and
//     [Transform.Inverse] are fallible: they catch the ±Inf and return
//     [ErrNonFinite], conservatively refusing a composition whose true value was
//     representable.
//   - The five mappings above are infallible — they have no error to return — so
//     called directly with coordinates near MaxFloat64 they hand back a Vec with a
//     non-finite component. That IS a wrong answer rather than an error, in
//     [Frame]'s world/local mapping as much as in [Transform]'s. A caller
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
