Predicates
==========

Power diagrams
--------------

Take a set of *weighted points* ``(\mathbf{q}_i, w_i)``. The *power distance* of a position ``\mathbf{x}`` to such a point is

```math
\pi(\mathbf{x}, \mathbf{q}) = |\mathbf{x} - \mathbf{q}|^2 - w(\mathbf{q}),
```

which is the squared distance corrected for a sphere around ``\mathbf{q}`` with squared radius ``w``. The *power cell* of ``\mathbf{q}_i`` is the set of points that have a smaller power distance to ``\mathbf{q}_i`` than to any other weighted point. Since ``\pi(\mathbf{x}, \mathbf{q}_i) - \pi(\mathbf{x}, \mathbf{q}_j)`` is linear in ``\mathbf{x}``, the cells are convex polyhedra, and together they form the *power diagram* [Aurenhammer1987](@cite). Unlike Voronoi cells, power cells can be empty: a point with a small weight can be dominated by its neighbours. Such a point is called *hidden*.

The *regular triangulation* is the dual of the power diagram. It has a vertex for each non-hidden point, an edge between points whose cells share a face, a triangle for each edge of the diagram, and a tetrahedron for each vertex of the diagram. For a tetrahedron with vertices ``\mathbf{q}_1, \ldots, \mathbf{q}_4``, the dual vertex ``\mathbf{c}`` has the same power distance ``r^2`` to all four,

```math
|\mathbf{c} - \mathbf{q}_i|^2 - w_i = r^2,
```

and no point has a smaller power distance to ``\mathbf{c}``. In other words, ``\mathbf{c}`` and ``r^2`` define a sphere that is *orthogonal* to the spheres of the four vertices, and no other weighted point is closer than orthogonal to it. We call ``\mathbf{c}`` the *orthocentre* of the tetrahedron.

Lifting
-------

The power distance is ``|\mathbf{x}|^2 - 2\mathbf{x}\cdot\mathbf{q} + h(\mathbf{q})``, with the *height* ``h(\mathbf{q}) = |\mathbf{q}|^2 - w(\mathbf{q})``. Lift each point to ``(\mathbf{q}_i, h_i)`` in four dimensions. A point ``\mathbf{x}`` with power distance ``r^2`` to ``\mathbf{q}_i`` defines a hyperplane ``h = 2\mathbf{x}\cdot\mathbf{q} + r^2 - |\mathbf{x}|^2`` through the lifted point, and the conditions above say that a tetrahedron belongs to the regular triangulation if and only if the hyperplane through its four lifted vertices has all other lifted points above it. So the regular triangulation is the projection of the *lower convex hull* of the lifted points, and the hidden points are the points whose lifted version lies above the hull.

Exact signs
-----------

All decisions that the algorithm makes are based on the signs of two determinants. Rounding errors in these signs can make an incremental algorithm produce a structure that is not a triangulation at all, or make it crash. We compute the signs exactly, with the usual technique: first evaluate the determinant in floating point, together with an upper bound on its rounding error. If the result is larger than the error bound, its sign is correct. If not, which is rare, we recompute it in exact rational arithmetic.

Orientation
-----------

The orientation of four points is the sign of

```math
\operatorname{orient}(\mathbf{a}, \mathbf{b}, \mathbf{c}, \mathbf{d}) = \det\begin{pmatrix}\mathbf{b} - \mathbf{a} \\ \mathbf{c} - \mathbf{a} \\ \mathbf{d} - \mathbf{a}\end{pmatrix},
```

which is positive if ``(\mathbf{b} - \mathbf{a}, \mathbf{c} - \mathbf{a}, \mathbf{d} - \mathbf{a})`` is a right-handed frame. All tetrahedra in our triangulation are positively oriented. For the error bound we use the *permanent* of the matrix: the same expansion with absolute values. Each term of the expansion is a product of three differences, each of which is rounded once, and the products and sums add a few more roundings. [Shewchuk1997](@Citet) shows that the error is less than ``7u`` times the permanent, where ``u = 2^{-53}`` is the unit roundoff; we use ``8u``. The function `det3` computes the determinant of three vectors and its permanent, and works for any number type.

```julia
#| id: predicates
function det3(u, v, w)
    m₁ = v[2] * w[3] - v[3] * w[2]
    m₂ = v[1] * w[3] - v[3] * w[1]
    m₃ = v[1] * w[2] - v[2] * w[1]
    return u[1] * m₁ - u[2] * m₂ + u[3] * m₃
end

function permanent3(u, v, w)
    p₁ = abs(v[2] * w[3]) + abs(v[3] * w[2])
    p₂ = abs(v[1] * w[3]) + abs(v[3] * w[1])
    p₃ = abs(v[1] * w[2]) + abs(v[2] * w[1])
    return abs(u[1]) * p₁ + abs(u[2]) * p₂ + abs(u[3]) * p₃
end

"""
    orient(a, b, c, d)

The exact sign of ``\\det(b - a, c - a, d - a)``: positive if the tetrahedron
`(a, b, c, d)` is positively oriented.
"""
function orient(a::Point, b::Point, c::Point, d::Point)
    u, v, w = b .- a, c .- a, d .- a
    D = det3(u, v, w)
    bound = 8 * eps(1.0) / 2 * permanent3(u, v, w)
    D > bound && return 1
    D < -bound && return -1
    return orient_exact(a, b, c, d)
end

function orient_exact(a, b, c, d)
    K, bits = exact_scale((a, b, c, d), ())
    # the determinant has at most 3(bits + 1) + 3 bits
    return 3 * (bits + 1) + 3 < 127 ? orient_exact(Int128, K, a, b, c, d) : orient_exact(BigInt, K, a, b, c, d)
end

function orient_exact(::Type{I}, K, a, b, c, d) where {I}
    A, B, C, D = map(p -> to_integer(I, p, K), (a, b, c, d))
    return Int(sign(det3(B .- A, C .- A, D .- A)))
end
```

For the exact computation we use integers. A floating-point number is an integer times a power of two, ``x = m\, 2^k``, where we take ``m`` odd. If ``K`` is the smallest such ``k`` among all coordinates, every coordinate is an exact integer multiple of ``2^K``, and dividing by ``2^K`` gives integers. The determinants then scale by a positive power of two, which does not change their sign. For the power test, the weights must be divided by ``2^{2K}``, so we take ``K`` small enough for them too.

How large the integers are depends on the input. For lattice points, which are where most degeneracies come from, they are small: for example, on a lattice with spacing ``100/128 = 25/32``, the coordinates are multiples of ``2^{-5}``, and the integers have only a dozen bits. Then the determinants fit comfortably in 128-bit integers, which are fast and do not allocate memory. We count the bits, and only fall back to `BigInt` when they do not fit.

```julia
#| id: predicates
const NO_EXPONENT = typemax(Int) ÷ 4

"The exponent `k` in `x = m 2^k` with `m` odd."
function low_exponent(x::Float64)
    iszero(x) && return NO_EXPONENT
    m = Int64(abs(significand(x)) * 2.0^52)
    return exponent(x) - 52 + trailing_zeros(m)
end

"`x / 2^K` as an integer of type `I`; exact if `x` is a multiple of `2^K`."
function to_integer(::Type{I}, x::Float64, K::Int) where {I}
    iszero(x) && return zero(I)
    m = I(Int64(significand(x) * 2.0^52))
    shift = exponent(x) - 52 - K
    return shift >= 0 ? m << shift : m >> -shift
end
to_integer(::Type{I}, p::Point, K::Int) where {I} = map(x -> to_integer(I, x, K), p)

"The scale `K` and the number of bits of the largest coordinate divided by `2^K`."
function exact_scale(points, weights)
    K = NO_EXPONENT
    largest = 0.0
    for p in points, x in p
        K = min(K, low_exponent(x))
        largest = max(largest, abs(x))
    end
    for w in weights
        K = min(K, fld(low_exponent(w), 2))
    end
    K == NO_EXPONENT && return 0, 0
    bits = iszero(largest) ? 0 : exponent(largest) + 1 - K
    return K, bits
end
```

The power test
--------------

The second predicate tells whether a point ``\mathbf{e}`` is *in conflict* with a tetrahedron ``(\mathbf{a}, \mathbf{b}, \mathbf{c}, \mathbf{d})``: whether its lifted point lies below the hyperplane through the lifted tetrahedron, so that the tetrahedron cannot be part of the regular triangulation once ``\mathbf{e}`` is added. This is the sign of the determinant of the lifted points,

```math
\Delta = \det\begin{pmatrix}
\mathbf{a} & h_a & 1 \\
\mathbf{b} & h_b & 1 \\
\mathbf{c} & h_c & 1 \\
\mathbf{d} & h_d & 1 \\
\mathbf{e} & h_e & 1
\end{pmatrix}.
```

Expanding along the column of heights gives ``\Delta = \sum_i (-1)^{i + 1} h_i O_i``, where ``O_i`` is the orientation of the four points other than the ``i``-th, in their original order. (The ``4 \times 4`` minor with a column of ones is ``-O_i``, and the cofactor sign is ``(-1)^{i + 4}``.) The coefficient of ``h_e`` is ``O_5 = \operatorname{orient}(\mathbf{a}, \mathbf{b}, \mathbf{c}, \mathbf{d})``, which is positive, so ``\Delta`` increases with ``h_e``; and it vanishes when the lifted ``\mathbf{e}`` lies on the hyperplane. So for a positively oriented tetrahedron, ``\mathbf{e}`` is in conflict when ``\Delta < 0``.

For the numerical evaluation, we subtract the last row from the others. This leaves a ``4 \times 4`` determinant with rows ``(\mathbf{p}_i - \mathbf{e},\, h_i - h_e)``. We may also replace ``h_i - h_e`` by ``|\mathbf{p}_i - \mathbf{e}|^2 - (w_i - w_e)``, since the difference is ``2\mathbf{e}\cdot(\mathbf{p}_i - \mathbf{e})``, a combination of the other columns. This is better conditioned: the entries are small when the points are close together, whatever the size of the coordinates. The error bound is again a multiple of the permanent, where for the lifted column we use ``|\mathbf{p}_i - \mathbf{e}|^2 + |w_i - w_e|`` as the bound on the entry. With a few roundings per entry and a few more in the expansion, the error is well below ``32u`` times the permanent, which is what we use.

Symbolic perturbation
---------------------

When ``\Delta = 0``, five lifted points lie on a hyperplane, and the power test cannot decide. For a lattice of points this happens all the time: without weights, the eight corners of every cube lie on a sphere. The regular triangulation is then not unique, and we need a consistent way to choose one. *Simulation of Simplicity* [EdelsbrunnerMucke1990](@cite) does this by perturbing the input by infinitesimals, here the weights: we give point ``i`` the weight ``w_i - \varepsilon^{r_i}``, where ``r_i`` is a rank, and ``\varepsilon`` is an infinitely small positive number. Since ``\varepsilon^{r}`` is infinitely larger than ``\varepsilon^{r + 1}``, the points with the lowest ranks get the largest perturbations. The heights become ``h_i + \varepsilon^{r_i}``, and because ``\Delta = \sum_i (-1)^{i + 1} h_i O_i`` is linear in the heights,

```math
\Delta(\varepsilon) = \Delta + \sum_i (-1)^{i + 1} O_i\, \varepsilon^{r_i}.
```

If ``\Delta = 0``, the sign of ``\Delta(\varepsilon)`` is the sign of ``\sum_{i \in G} (-1)^{i + 1} O_i``, where ``G`` is the group of points with the lowest rank for which this sum does not vanish. Usually all ranks are different, and the sum has a single term. This was also the approach of [DevillersTeillaud2011](@citet), who show that perturbing the weights alone is enough for a regular triangulation to be well defined, as long as the points are not all coplanar.

We allow equal ranks, so that copies of the same point in a periodic box get the same perturbation: then the perturbed weights are periodic too, and so is the triangulation. If the sum vanishes for every rank, we say there is no conflict. This can only happen when all five points lie in a plane, which the algorithm never asks about.

The perturbation is not just a way to break ties: it defines a *nondegenerate* set of weighted points, infinitesimally close to the real one, which has a unique regular triangulation, and every decision of the algorithm is consistent with that triangulation. Since the positions are not perturbed, there can still be four points in a plane, but a flat tetrahedron can never be a facet of the lower hull of points in general position for the heights, so the triangulation contains no flat tetrahedra.

```julia
#| id: predicates
"""
    power_test(p, w, r)

The sign of the lifted determinant of the five weighted points `p[1:5]` with
weights `w` and perturbation ranks `r`. If `(p[1], …, p[4])` is positively oriented,
`p[5]` is in conflict with it when the result is negative.
"""
function power_test(p::NTuple{5,Point}, w::NTuple{5,Float64}, r::NTuple{5,Int})
    e = p[5]
    d = ntuple(i -> p[i] .- e, 4)
    D = 0.0
    bound = 0.0
    for i in 1:4
        u, v, x = others(d, i)
        D += alternate(i) * (sum(abs2, d[i]) - (w[i] - w[5])) * det3(u, v, x)
        bound += (sum(abs2, d[i]) + abs(w[i] - w[5])) * permanent3(u, v, x)
    end
    bound *= 32 * eps(1.0) / 2
    D > bound && return 1
    D < -bound && return -1
    return power_test_exact(p, w, r)
end

alternate(i) = iseven(i) ? 1 : -1
others(t::NTuple{4}, i) = i == 1 ? (t[2], t[3], t[4]) : i == 2 ? (t[1], t[3], t[4]) :
                          i == 3 ? (t[1], t[2], t[4]) : (t[1], t[2], t[3])
others(t::NTuple{5}, i) = ntuple(k -> t[k < i ? k : k + 1], 4)

function power_test_exact(p, w, r)
    K, bits = exact_scale(p, w)
    largest_weight = maximum(abs, w)
    weight_bits = iszero(largest_weight) ? 0 : exponent(largest_weight) + 1 - 2K
    # bits of the lifted entries, and of the determinant
    lifted = max(2 * (bits + 1) + 2, weight_bits + 1) + 1
    small = lifted + 3 * (bits + 1) + 6 < 127
    return small ? power_test_exact(Int128, K, p, w, r) : power_test_exact(BigInt, K, p, w, r)
end

function power_test_exact(::Type{I}, K, p, w, r) where {I}
    P = map(x -> to_integer(I, x, K), p)
    W = map(x -> to_integer(I, x, 2K), w)
    e = P[5]
    d = ntuple(i -> P[i] .- e, 4)
    D = sum(alternate(i) * (sum(abs2, d[i]) - (W[i] - W[5])) * det3(others(d, i)...) for i in 1:4)
    D != 0 && return Int(sign(D))
    # symbolic perturbation of the weights: w_i - ε^r_i
    for rank in sort(unique(r))
        S = sum(alternate(i) * orient_integer(others(P, i)...) for i in 1:5 if r[i] == rank)
        S != 0 && return -Int(sign(S))
    end
    return 0
end

orient_integer(a, b, c, d) = det3(b .- a, c .- a, d .- a)
```

Without weights
---------------

If all weights are equal, they drop out of ``\Delta``. The power diagram is then a *Voronoi diagram*, the regular triangulation a *Delaunay triangulation*, and the power test asks whether ``\mathbf{e}`` lies inside the sphere through the other four points. This case is common enough to have its own method, which saves loading the weights and computing with them. The perturbation is still needed, and the exact computation is the same as before, with zero weights.

```julia
#| id: predicates
"""
    power_test(p, r)

The power test for five points with equal weights: negative if `p[5]` lies inside
the sphere through the positively oriented `(p[1], …, p[4])`.
"""
function power_test(p::NTuple{5,Point}, r::NTuple{5,Int})
    e = p[5]
    d = ntuple(i -> p[i] .- e, 4)
    D = 0.0
    bound = 0.0
    for i in 1:4
        u, v, x = others(d, i)
        h = sum(abs2, d[i])
        D += alternate(i) * h * det3(u, v, x)
        bound += h * permanent3(u, v, x)
    end
    bound *= 32 * eps(1.0) / 2
    D > bound && return 1
    D < -bound && return -1
    return power_test_exact(p, (0.0, 0.0, 0.0, 0.0, 0.0), r)
end
```

Tests
-----

The predicates: the orientation of a right-handed tetrahedron is positive, and a point at the centre of a tetrahedron without weights is in conflict with it. A point far away is not, unless its weight is large enough. In the degenerate case, a cube with its eight corners on a sphere, the perturbation decides, and it decides consistently: swapping two of the first four points changes the orientation and the sign of the determinant together.

```julia
#| file: test/predicates.jl
using Test
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

@testset "Predicates" begin
    a, b, c, d = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
    @test orient(a, b, c, d) == 1
    @test orient(b, a, c, d) == -1
    @test orient(a, b, c, (1.0, 1.0, 0.0)) == 0
    w0 = (0.0, 0.0, 0.0, 0.0, 0.0)
    r = (1, 2, 3, 4, 5)
    @test power_test((a, b, c, d, (0.25, 0.25, 0.25)), w0, r) == -1
    @test power_test((a, b, c, d, (3.0, 3.0, 3.0)), w0, r) == 1
    @test power_test((a, b, c, d, (3.0, 3.0, 3.0)), (0.0, 0.0, 0.0, 0.0, 30.0), r) == -1
    # a cube: all eight corners on one sphere
    e = (1.0, 1.0, 1.0)
    s = power_test((a, b, c, d, e), w0, r)
    @test s != 0
    @test power_test((b, a, c, d, e), w0, (2, 1, 3, 4, 5)) == -s
    @test RT.power_test_exact((a, b, c, d, e), w0, r) == s
    # without weights
    for x in (e, (0.25, 0.25, 0.25), (3.0, 3.0, 3.0), (1.0, 1.0, nextfloat(1.0)), (1.0, 1.0, prevfloat(1.0)))
        @test power_test((a, b, c, d, x), r) == power_test((a, b, c, d, x), w0, r)
    end
end
```
