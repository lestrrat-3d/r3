# r3

Coordinate math for Euclidean 3-space (ℝ³) in Go: a `Vec` vector type, an
orthonormal right-handed `Frame` carrying the transform between a plane's local
`(u, v, w)` coordinates and world `(x, y, z)`, and a `Transform` — a rigid
motion of the space itself.

```go
import "github.com/lestrrat-3d/r3"

// The XZ datum: U = +X, V = +Z, so N = U × V = −Y.
f, err := r3.NewFrame(r3.Vec{}, r3.NewVec(1, 0, 0), r3.NewVec(0, 0, 1))
if err != nil {
    return err // r3.ErrDegenerateFrame: zero or collinear axes
}

w := f.ToWorldUV(3, 4)  // a 2D point on the plane -> world
l := f.ToLocal(w)       // and back, up to rounding
```

A `Transform` moves things: place a body, pattern it, mirror it.

```go
import "github.com/lestrrat-3d/units"

// 30° about +Z, through (10, 0, 0). Angles are typed — no bare radians.
spin, err := r3.RotationAround(
    r3.NewVec(10, 0, 0), r3.NewVec(0, 0, 1), units.Degrees(30),
)
if err != nil {
    return err
}

lift, err := r3.Translation(r3.NewVec(0, 0, 5))
if err != nil {
    return err // r3.ErrNonFinite: a NaN or infinite displacement
}

// Compose left to right, in the order things happen. Fallible, because two
// valid transforms can compose to a translation that overflows to infinity.
place, err := spin.Then(lift)
if err != nil {
    return err // r3.ErrNonFinite
}

p := place.Apply(pt)      // a POINT: rotated, then moved
n := place.ApplyDir(nrm)  // a DIRECTION: rotated only — never translated

back, err := place.Inverse() // the transpose, not a solve
if err != nil {
    return err // r3.ErrNonFinite
}
```

A proper `Transform` is a screw motion: a rotation about a line plus a slide
along it. `Screw` reads those parameters back, `At` rebuilds a fraction of the
motion, and `Interpolate` walks from one pose to another along the screw.

```go
sc, err := place.Screw() // sc.Axis, sc.Point, sc.Angle (in [0, π]), sc.Slide
if err != nil {
    return err // r3.ErrImproper: a reflection has no screw motion
}

step, err := sc.At(0.5)  // half the rotation, half the slide
if err != nil {
    return err
}

mid, err := from.Interpolate(to, 0.5) // the pose halfway from `from` to `to`
if err != nil {
    return err
}
```

The design is in [`docs/screw-motion-design.md`](docs/screw-motion-design.md).

## Scope

The package holds what *lives in* 3-space and what *acts on* it — vectors,
frames, and the transforms between them. Nothing else. It carries no document
state. [`lestrrat-3d/units`](https://github.com/lestrrat-3d/units) is the **only**
non-stdlib dependency a build pulls in — the one thing `go list -deps .` reports
beyond the standard library — and its own package code imports nothing but the
standard library, so the build graph stops there. (`units` requires testify to run
its own tests; that is a test-only dependency of `units` and never reaches a
build.)

3D **shapes** (spheres, boxes, surfaces, solids) are deliberately **out of
scope**. They belong to a geometry layer above, which imports this one for its
coordinates. The name is the scope rule: if it lives in ℝ³, it belongs here; if
it *is* a shape, it does not.

## Invariants

- **A `Frame` is orthonormal and right-handed, up to rounding.** The only constructor is
  `NewFrame`, which orthonormalizes axes that are not so already and returns
  `ErrDegenerateFrame` on zero or collinear axes. The zero value `Frame{}` is
  invalid and says so via `IsValid()`, so a frame accepted from outside can be
  vetted before you build on it.
- **A frame rebuilt from its own origin and axes is the same frame, bit for bit.**
  `NewFrame` stores axes as given when they are already orthonormal to rounding. An axis
  along a world axis comes out with the component 1 or −1.
- **`N()` is derived, not stored** (`U × V`), so a frame cannot disagree with
  its own normal.
- **"Up to rounding" has limits.** The [package documentation][doc] states them once,
  under "Up to rounding", with the way each constructor checks its result.
- **`ToLocal` uses the transpose, not a matrix solve.** It subtracts the origin and
  applies the transpose of the linear map of `ToWorld`.
- **A `Transform` is a rigid motion, up to rounding.** Scale, shear and
  projection are **refused**, not merely discouraged. Every operation that yields a
  `Transform` but `Identity` is fallible — the
  constructors (`Translation`, `Rotation`, `RotationAround`, `Reflection`,
  `FromFrame`, `FromBasis`) *and* the derivations (`Then`, `Inverse`, `Screw.At`,
  `Interpolate`) — and returns an error rather than a transform outside those limits.
- **Nothing non-finite gets in.** A NaN or infinite angle, position, origin or
  translation is rejected with `ErrNonFinite` — including a translation that
  *overflows* to infinity from inputs that were each individually finite: a
  `Reflection` whose computed offset overflows, a `RotationAround` a pivot far
  enough out, or the `Then` of two transforms that are each perfectly valid. A
  `Transform` that exists is finite. Composition being
  fallible is the bill for that; an `err` that is nil in ordinary use is a small tax, a silently
  infinite placement is not.
- **Bigness is not a fault — except in the per-point mappings.** Huge-but-finite
  input is *built*, not refused, on the **cold** paths: `NewFrame` orthonormalizes
  axes out at `MaxFloat64`, and `Reflection` takes a mirror plane that far out when
  its computed offset is finite, by scaling their arithmetic. They run once per frame or per feature, so the cost
  is nothing. The **per-point** mappings — `Transform.Apply`, `Transform.ApplyDir`,
  `Frame.ToWorld`, `Frame.ToWorldUV`, `Frame.ToLocal` — do not pay it: each sums
  its terms in fixed order, so an intermediate sum can reach `±Inf` where the true
  result is representable. They run once per transformed point, and overflow-safe
  accumulation would tax every point forever to serve coordinates that cannot exist
  (the unit here is the millimetre; `1e308` mm is ~`1e289` light-years). The cost is
  **not uniform**, so be precise about it:
  - A `Transform` never holds the overflow. `Then` and `Inverse` are fallible: they
    catch the `±Inf` and return `ErrNonFinite`, conservatively refusing a
    composition whose true value was representable.
  - The five mappings above are **infallible**, so at those magnitudes they hand
    back a `Vec` with a non-finite component — a wrong answer, not an error, in
    `Frame`'s world/local mapping as much as in `Transform`'s. At
    `MaxFloat64` you must check the returned `Vec`. Everywhere a real model lives,
    this cannot arise.
- **`Transform.Inverse` uses the transpose, not a solve.** Admitting scale would cost
  this, and so would storing a basis that is off by the tolerance: with `EX·EY = 7e-10`
  the point `(10, 10, 0)` comes back about `1e-8` away. So `FromBasis`, the door a
  reloaded basis comes in through, **orthonormalizes** what it admits (Gram–Schmidt)
  rather than storing it verbatim. A scale, a shear or a collapse beyond the tolerance
  is `ErrNotOrthonormal`, not corrected into a transform you did not describe. Only
  scale and shear at the level of the tolerance are corrected — and **handedness
  survives it**: a reflection (negative determinant) comes back a reflection, because
  all three vectors are orthonormalized in turn instead of the third being re-derived
  as `EX × EY`, which would flip an improper basis proper without a word.
- **A normal transforms like a direction** (`ApplyDir`). No inverse transpose,
  anywhere. Under a general affine map normals need one and everybody forgets;
  here the two differ by rounding alone.
- **`Vec.Normalize` returns `(Vec, bool)`** and never fabricates a unit vector
  from a zero vector. It is a divide-by-zero guard, not a geometric tolerance —
  and not a size limit: a vector whose *length* overflows, like
  `(MaxFloat64, MaxFloat64, 0)`, still has a direction, and gets it
  (`(1/√2, 1/√2, 0)`).
- **Angles are typed** (`units.Value`), so `Rotation` rejects a length, a bare
  scalar, and the zero value alike — a forgotten angle is an error, not a silent
  0°.

[doc]: https://pkg.go.dev/github.com/lestrrat-3d/r3#hdr-Up_to_rounding

## Design documents

- [`docs/screw-motion-design.md`](docs/screw-motion-design.md) — screw
  decomposition, `Screw.At` and `Transform.Interpolate`.

## License

This software, including its source code, is **source-available** and is licensed under the
[PolyForm Noncommercial License 1.0.0](LICENSE).

* **Noncommercial use is free.** Individuals, hobby and personal projects,
  research, education, nonprofits, and government may use, modify, and
  redistribute it at no cost, subject to the license terms.
* **Commercial / business use requires a separate license.** Any use by or for
  a business, including internal business use, or for commercial advantage,
  needs a separate commercial license from the copyright holder, unless the
  noncommercial license permits it.
* **A free copy grants no commercial permission.** Downloading, installing, or
  copying the software at no charge does not permit commercial use.
* **To obtain a commercial license,** contact the author on Bluesky
  at [@lestrrat.bsky.social](https://bsky.app/profile/lestrrat.bsky.social).

### Contributions

This repository does **not** accept external pull requests.
