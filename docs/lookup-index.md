# Source lookup index

From the repository root, generate with `go run ./_lookup` and check with `go run ./_lookup -check`.

This index covers the root package and omits tests, examples, and tooling.

| Symbol | File | Description |
|---|---|---|
| `package r3` | `doc.go` | Package r3 is a self-contained coordinate-math layer for Euclidean 3-space (ℝ³): a [Vec] vector type, an orthonormal right-handed [Frame] that carries the bidirectional transform between a plane's local (u, v, w) coordinates and world (x, y, z), and a [Transform] that is a rigid motion of the space itself. |
| `ErrDegenerateFrame` | `frame.go` | ErrDegenerateFrame is returned by [NewFrame] when its axes are zero or collinear, so no orthonormal frame can be built from them. |
| `Frame` | `frame.go` | Frame is a right-handed orthonormal coordinate frame in world space: an origin plus two in-plane unit axes U and V, up to rounding in the sense the package documentation defines. |
| `NewFrame` | `frame.go` | NewFrame returns a right-handed frame at origin, orthonormal up to rounding, whose first axis is along u and whose second axis lies in the u–v plane. |
| `Frame.Origin` | `frame.go` | Origin returns the world position of the frame's local (0, 0, 0). |
| `Frame.U` | `frame.go` | U returns the frame's first in-plane unit axis. |
| `Frame.V` | `frame.go` | V returns the frame's second in-plane unit axis. |
| `Frame.N` | `frame.go` | N returns the frame's normal, the cross product of U and V as held and rounded. |
| `Frame.IsValid` | `frame.go` | IsValid reports whether the frame's origin is finite and its axes are orthonormal within 1e-9: each length, as computed, that close to 1 and their dot product, as computed, that close to 0. |
| `Frame.Equal` | `frame.go` | Equal reports whether f and o agree within tol, comparing the origin and both in-plane axes. |
| `Frame.ToWorld` | `frame.go` | ToWorld maps a local coordinate (u along U, v along V, w along N) to world space. |
| `Frame.ToWorldUV` | `frame.go` | ToWorldUV maps an in-plane 2D point (u, v) — the currency of a planar sketch — to world space (w = 0). |
| `Frame.ToLocal` | `frame.go` | ToLocal maps a world point to local coordinates. |
| `ErrImproper` | `screw.go` | ErrImproper is returned by [Transform.Screw] when the transform is a reflection (negative determinant). |
| `Screw` | `screw.go` | Screw is a rigid motion written as a rotation by Angle about the line through Point along Axis, followed by a translation of Slide along Axis. |
| `Transform.Screw` | `screw.go` | Screw returns t written as a screw motion, up to rounding: a rotation by Angle about the line through Point along Axis, then a slide of Slide along Axis. |
| `Screw.At` | `screw.go` | At returns the transform that rotates by frac·Angle about the axis and slides frac·Slide along it. |
| `Transform.Interpolate` | `screw.go` | Interpolate returns the pose a fraction frac of the way from t to to along the screw motion joining them. |
| `ErrNotPositiveDefinite` | `tensor.go` | ErrNotPositiveDefinite reports that a symmetric tensor has no positive quadratic form in every nonzero direction. |
| `ErrTensorPrecision` | `tensor.go` | ErrTensorPrecision reports that float64 rounding made a positive-definite tensor result singular or indefinite. |
| `SymmetricTensor` | `tensor.go` | SymmetricTensor is a symmetric linear map in three-space. |
| `NewSymmetricTensor` | `tensor.go` | NewSymmetricTensor builds a symmetric map from its three diagonal and three mixed components. |
| `SymmetricTensor.Components` | `tensor.go` | Components returns the diagonal components followed by the XY, XZ, and YZ mixed components. |
| `SymmetricTensor.Apply` | `tensor.go` | Apply returns the tensor acting on v. |
| `SymmetricTensor.Rotate` | `tensor.go` | Rotate returns R s Rᵀ, where R is the orthogonal part of by. |
| `SymmetricTensor.IsPositiveDefinite` | `tensor.go` | IsPositiveDefinite reports whether v·s.Apply(v) is positive for every nonzero real vector v. |
| `SymmetricTensor.Inverse` | `tensor.go` | Inverse returns the inverse of a positive-definite tensor. |
| `ErrDegenerateAxis` | `transform.go` | ErrDegenerateAxis is returned by [Rotation] and [RotationAround] when the rotation axis has no direction to rotate about — the zero vector, or one with a NaN or infinite component. |
| `ErrNotOrthonormal` | `transform.go` | ErrNotOrthonormal is returned when the columns of a linear part are not orthonormal within the tolerance of [Transform.IsValid], so it describes a scale, a shear or a collapse rather than a rigid motion. |
| `Basis` | `transform.go` | Basis is the linear part of a [Transform]: the images of the world basis vectors X, Y and Z. It is how a rotation is read out of a Transform (see [Transform.Basis]) and fed back in ([FromBasis]) — for persistence, or to hand a placement to a geometry kernel, an exporter or a renderer. |
| `Transform` | `transform.go` | Transform is a rigid motion of ℝ³ up to rounding: an orthogonal linear map followed by a translation. |
| `Identity` | `transform.go` | Identity returns the transform that leaves every point where it is. |
| `Translation` | `transform.go` | Translation returns the transform that displaces every point by v and leaves every direction untouched. |
| `Rotation` | `transform.go` | Rotation returns a right-handed rotation of angle about axis, through the origin. |
| `RotationAround` | `transform.go` | RotationAround returns a right-handed rotation of angle about the axis through center along axis. |
| `Reflection` | `transform.go` | Reflection returns the reflection across the plane of mirror — the plane through the frame's origin spanned by its U and V axes. |
| `FromFrame` | `transform.go` | FromFrame returns the transform that maps frame-local coordinates to world coordinates. |
| `FromBasis` | `transform.go` | FromBasis rebuilds a transform from a linear part and a translation — the inverse of reading [Transform.Basis] and [Transform.Translation] out. |
| `Transform.Apply` | `transform.go` | Apply maps a point: the linear part, then the translation. |
| `Transform.ApplyDir` | `transform.go` | ApplyDir maps a direction: the linear part only, with no translation. |
| `Transform.Then` | `transform.go` | Then composes: it returns the transform that applies t first and next second, so a.Then(b) applied to p is b.Apply(a.Apply(p)), up to rounding. |
| `Transform.Inverse` | `transform.go` | Inverse returns the transform that undoes t, up to rounding. |
| `Transform.IsValid` | `transform.go` | IsValid reports whether the translation is finite and the columns of the linear part are orthonormal within 1e-9: each length, as computed, that close to 1 and each dot product of two columns, as computed, that close to 0. |
| `Transform.IsReflection` | `transform.go` | IsReflection reports whether t reverses orientation, i.e. |
| `Transform.Translation` | `transform.go` | Translation returns the displacement part of t. |
| `Transform.Basis` | `transform.go` | Basis returns the linear part of t: the images of the world basis vectors. |
| `Transform.Equal` | `transform.go` | Equal reports whether t and o agree within tol, comparing the linear part and the translation componentwise. |
| `ErrNonFinite` | `vec.go` | ErrNonFinite is returned by any constructor handed — or computing — a NaN or infinite number: an angle, a position, an origin, a translation. |
| `Vec` | `vec.go` | Vec is a vector (or point) in 3-space: pure transient coordinate math. |
| `NewVec` | `vec.go` | NewVec returns the vector (x, y, z). |
| `Vec.Add` | `vec.go` | Add returns v + o. |
| `Vec.Sub` | `vec.go` | Sub returns v − o. |
| `Vec.Scale` | `vec.go` | Scale returns v scaled by s. |
| `Vec.Dot` | `vec.go` | Dot returns the dot product v · o. |
| `Vec.Cross` | `vec.go` | Cross returns the cross product v × o. |
| `Vec.Len` | `vec.go` | Len returns the Euclidean length of v. |
| `Vec.Equal` | `vec.go` | Equal reports whether v and o agree componentwise within tol. |
| `Vec.Normalize` | `vec.go` | Normalize returns the unit vector along v and true, or the zero vector and false when v has no usable direction. |
