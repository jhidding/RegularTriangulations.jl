Triangulation
=============

We build the triangulation by adding the points one by one, using the predicates of the [Predicates](@ref) chapter for every decision.

Data structure
--------------

We store the tetrahedra as quadruples of point numbers, positively oriented, and for each tetrahedron the four neighbours: neighbour ``k`` lies across the face opposite vertex ``k``, and is zero if there is none. Inserting a point removes tetrahedra and creates new ones; removed tetrahedra are marked dead and their slots are reused. The structure also keeps the weighted points, a flag for hidden points, and some scratch space.

Memory is what limits the size of the lattices we can handle, and almost all of it goes to the tetrahedra: there are about six for every point. So we store point numbers as 32-bit integers and tetrahedron numbers as unsigned 32-bit integers, which allows two billion points and four billion tetrahedra, more than fit in memory anyway. A tetrahedron then takes 37 bytes: 16 for its vertices, 16 for its neighbours, a 4-byte mark and a flag. The points are given by a `VertexSet`, which can be a plain list of points, weights and ranks, a list of points without weights, or, for the lattices of the [Periodic triangulations](@ref) chapter, something that stores less.

To make sure that every point we insert lies inside the triangulation, we start with a single large tetrahedron around all points, with four extra vertices far away. We give these the lowest weight of all points, so that they can never be in conflict with tetrahedra between nearby points: if ``\mathbf{c}`` is the orthocentre of such a tetrahedron, the power distance from ``\mathbf{c}`` to a far vertex is much larger than ``r^2``. The tetrahedra that touch a far vertex are those on the convex hull; we usually ignore them.

```julia
#| id: structure
"""
    VertexSet

The weighted points of a triangulation. A subtype gives the position, weight and
perturbation rank of point `v` with `point`, `weight` and `rank`. The points are
numbered `1:npoints(V)`, followed by the four far vertices of the enclosing
tetrahedron.
"""
abstract type VertexSet end

"Weighted points given as lists."
struct PointSet <: VertexSet
    points::Vector{Point}
    weights::Vector{Float64}
    ranks::Vector{Int}
    far::NTuple{4,Point}
    far_weight::Float64
end

npoints(V::PointSet) = length(V.points)
point(V::PointSet, v) = v <= npoints(V) ? V.points[v] : V.far[v - npoints(V)]
weight(V::PointSet, v) = v <= npoints(V) ? V.weights[v] : V.far_weight
rank(V::PointSet, v) = v <= npoints(V) ? V.ranks[v] : typemin(Int) ÷ 2

"Points without weights: point number `v` has rank `v`."
struct DelaunaySet <: VertexSet
    points::Vector{Point}
    far::NTuple{4,Point}
end

npoints(V::DelaunaySet) = length(V.points)
point(V::DelaunaySet, v) = v <= npoints(V) ? V.points[v] : V.far[v - npoints(V)]
weight(::DelaunaySet, v) = 0.0
rank(V::DelaunaySet, v) = v <= npoints(V) ? Int(v) : typemin(Int) ÷ 2

"""
    Triangulation

A regular triangulation of weighted points in three dimensions. The last four
points are the vertices of an enclosing tetrahedron.
"""
mutable struct Triangulation{V<:VertexSet}
    vertices::V
    hidden::Vector{Bool}
    tets::Vector{NTuple{4,Int32}}
    neighbours::Vector{NTuple{4,UInt32}}
    alive::Vector{Bool}
    free::Vector{UInt32}
    # scratch space
    mark::Vector{Int32}
    vertex_mark::Vector{Int32}
    stamp::Int32
    last::Int
    seed::UInt64
    boundary::Vector{Tuple{Int,Int}}
    cavity::Vector{Int}
    edges::Dict{Tuple{Int32,Int32},Tuple{Int,Int}}
end

"Number of input points: the far vertices are not counted."
npoints(T::Triangulation) = npoints(T.vertices)
is_far(T::Triangulation, v) = v > npoints(T)
point(T::Triangulation, v) = point(T.vertices, v)
weight(T::Triangulation, v) = weight(T.vertices, v)
rank(T::Triangulation, v) = rank(T.vertices, v)
```


A new tetrahedron goes into a free slot if there is one.

```julia
#| id: structure
function new_tet!(T::Triangulation, verts, nbrs)
    verts, nbrs = map(Int32, verts), map(UInt32, nbrs)
    if isempty(T.free)
        length(T.tets) < typemax(UInt32) || error("more than 2³² tetrahedra; use more chunks")
        push!(T.tets, verts)
        push!(T.neighbours, nbrs)
        push!(T.alive, true)
        push!(T.mark, 0)
        return length(T.tets)
    end
    t = Int(pop!(T.free))
    T.tets[t] = verts
    T.neighbours[t] = nbrs
    T.alive[t] = true
    return t
end

tet_points(T::Triangulation, t) = map(v -> point(T, v), T.tets[t])

"""
    conflict(T, t, v)

Is point `v` in conflict with tetrahedron `t`?
"""
function conflict(T::Triangulation, t, v)
    a, b, c, d = T.tets[t]
    vs = (a, b, c, d, v)
    return power_test(map(i -> point(T, i), vs), map(i -> weight(T, i), vs), map(i -> rank(T, i), vs)) < 0
end

function conflict(T::Triangulation{DelaunaySet}, t, v)
    a, b, c, d = T.tets[t]
    vs = (a, b, c, d, v)
    return power_test(map(i -> point(T, i), vs), map(i -> rank(T, i), vs)) < 0
end
```


Point location
--------------

To insert a point, we first find a tetrahedron that contains it. We *walk* through the triangulation: starting from the last tetrahedron that was created, we look for a face that has the point on its far side, and step through it. A point lies on the far side of the face opposite vertex ``k`` if replacing vertex ``k`` by the point gives a negative orientation. When there is no such face, the point lies in the (closed) tetrahedron. We check the faces in a random order and never step back through the face that we came from. This *remembering stochastic walk* always terminates [DevillersPionTeillaud2002](@cite). When the points are inserted in an order where consecutive points are close together, the walks are short.

```julia
#| id: locate
function locate(T::Triangulation, p::Point)
    t = T.last
    previous = 0
    while true
        T.seed = T.seed * 6364136223846793005 + 1442695040888963407
        start = Int(T.seed >> 62)
        moved = false
        for j in 0:3
            k = (start + j) % 4 + 1
            n = Int(T.neighbours[t][k])
            n == previous && n != 0 && continue
            q = tet_points(T, t)
            if orient(Base.setindex(q, p, k)...) < 0
                n == 0 && error("point $p lies outside the triangulation")
                previous, t = t, n
                moved = true
                break
            end
        end
        moved || return t
    end
end
```

Insertion
---------

To insert a point ``\mathbf{p}``, we use the Bowyer-Watson algorithm [Bowyer1981, Watson1981](@cite), adapted to weighted points:

1. Find the tetrahedron that contains ``\mathbf{p}``. If ``\mathbf{p}`` is not in conflict with it, its lifted point lies above the lower hull, and ``\mathbf{p}`` is hidden. We mark it and are done.
2. Otherwise, collect all tetrahedra in conflict with ``\mathbf{p}`` by a search from the first one: the *cavity*. In the lifted picture, these are the facets of the lower hull that are visible from the lifted ``\mathbf{p}``, which form a connected set.
3. Remove the cavity, and connect ``\mathbf{p}`` to every face on its boundary. In the lifted picture, this is the usual way to add a point to a convex hull: the new facets are the cones from the new point over the horizon.
4. Vertices of the cavity that are not on its boundary disappear from the triangulation: they have become hidden.

Since the boundary faces are visible from ``\mathbf{p}``, replacing the vertex opposite a boundary face by ``\mathbf{p}`` keeps the orientation positive. The neighbour of the new tetrahedron across the boundary face is the tetrahedron outside the cavity. The new tetrahedra are also neighbours of each other, across faces that contain ``\mathbf{p}`` and an edge of the boundary; we match them through a dictionary of edges.

```julia
#| id: insert
function insert!(T::Triangulation, v::Int)
    p = point(T, v)
    t₀ = locate(T, p)
    if !conflict(T, t₀, v)
        T.hidden[v] = true
        return
    end
    T.stamp += 1
    stamp = T.stamp
    empty!(T.boundary)
    empty!(T.cavity)
    T.mark[t₀] = stamp
    push!(T.cavity, t₀)
    n_done = 0
    while n_done < length(T.cavity)
        n_done += 1
        t = T.cavity[n_done]
        for k in 1:4
            n = Int(T.neighbours[t][k])
            if n == 0
                push!(T.boundary, (t, k))
            elseif T.mark[n] == stamp
                continue
            elseif T.mark[n] != -stamp && conflict(T, n, v)
                T.mark[n] = stamp
                push!(T.cavity, n)
            else
                T.mark[n] = -stamp
                push!(T.boundary, (t, k))
            end
        end
    end
    <<insert-star>>
end
```

The cavity is replaced by the star of new tetrahedra. Before that, we mark all vertices of the cavity, so that we can find out afterwards which ones are no longer used.

```julia
#| id: insert-star
for t in T.cavity, u in T.tets[t]
    T.vertex_mark[u] = stamp
end
empty!(T.edges)
created = 0
for (t, k) in T.boundary
    verts = Base.setindex(T.tets[t], Int32(v), k)
    outside = Int(T.neighbours[t][k])
    s = new_tet!(T, verts, Base.setindex((0, 0, 0, 0), outside, k))
    created = s
    if outside != 0
        j = findfirst(==(t), T.neighbours[outside])
        T.neighbours[outside] = Base.setindex(T.neighbours[outside], UInt32(s), j)
    end
    for j in 1:4
        j == k && continue
        a, b = (verts[m] for m in 1:4 if m != j && m != k)
        key = minmax(a, b)
        other = pop!(T.edges, key, nothing)
        if other === nothing
            T.edges[key] = (s, j)
        else
            s₂, j₂ = other
            T.neighbours[s] = Base.setindex(T.neighbours[s], UInt32(s₂), j)
            T.neighbours[s₂] = Base.setindex(T.neighbours[s₂], UInt32(s), j₂)
        end
    end
    for u in verts
        T.vertex_mark[u] = -stamp
    end
end
<<insert-cleanup>>
```

We need the cavity tetrahedra while we build the new ones, so we only free their slots afterwards; the next insertion reuses them. (The free list then only contains slots of earlier insertions, so building the star never overwrites the cavity.) Vertices that were in the cavity but are not used by any new tetrahedron are now hidden.

```julia
#| id: insert-cleanup
for t in T.cavity
    T.alive[t] = false
    push!(T.free, t)
end
for t in T.cavity, u in T.tets[t]
    T.vertex_mark[u] == stamp && (T.hidden[u] = true)
end
T.last = created
```

Insertion order
---------------

The order in which we insert the points matters a lot for the speed. If we insert a lattice row by row, every new point lies on the edge of what has been triangulated so far, where the tetrahedra reach out to the far vertices. These have huge orthogonal spheres, so every new point is in conflict with many of them, and the cavities are large. Inserting in random order avoids this, but then consecutive points are far apart, and the walks are long. The standard solution is a *biased randomized insertion order* [AmentaChoiRote2003](@cite): we insert the points in rounds, the last round being a random half of the points, the round before a random half of the rest, and so on. Within each round, we sort the points along a space-filling curve, so that consecutive points are close together. We use the Morton curve, which visits the cells of a ``1024^3`` grid in the order given by interleaving the bits of their coordinates.

```julia
#| id: insert
function morton_key(p, lo, scale)
    c = ntuple(a -> UInt64(clamp(floor(Int, (p[a] - lo[a]) * scale), 0, 1023)), 3)
    key = UInt64(0)
    for bit in 9:-1:0, a in 1:3
        key = (key << 1) | ((c[a] >> bit) & 1)
    end
    return key
end

"""
    brio_order(points; seed = 1)
    brio_order(n, position; seed = 1)

A biased randomized insertion order: rounds of doubling size, each sorted along
the Morton curve. The points are given as a vector, or as their number `n` and a
function `position(i)`.
"""
brio_order(points::AbstractVector; seed = 1) = brio_order(length(points), i -> points[i]; seed)

function brio_order(n::Integer, position; seed = 1)
    lo = hi = position(1)
    for i in 2:n
        p = position(i)
        lo, hi = min.(lo, p), max.(hi, p)
    end
    scale = 1024 / (maximum(hi .- lo; init = 0.0) + eps())
    order = shuffle!(Xoshiro(seed), collect(Int32(1):Int32(n)))
    upper = n
    while upper > 0
        lower = upper > 1000 ? upper ÷ 2 : 0
        segment = lower+1:upper
        keyed = [(morton_key(position(order[i]), lo, scale), order[i]) for i in segment]
        sort!(keyed)
        order[segment] .= last.(keyed)
        upper = lower
    end
    return order
end
```


Building the triangulation
--------------------------

The function `triangulate` builds the enclosing tetrahedron and inserts the points. Without weights, the result is the Delaunay triangulation, and its dual the Voronoi diagram, see [Voronoi cells](@ref). No point is hidden then, unless two points coincide. The perturbation lowers the weight of the first one the most, so only the last one is kept.

```julia
#| id: insert
"""
    triangulate(points; order = brio_order(points))
    triangulate(points, weights; ranks = 1:n, order = brio_order(points))
    triangulate(V::VertexSet; order)

The regular triangulation of the weighted points, with symbolic perturbation of
the weights according to `ranks` (the weights of lower ranks are lowered more). Without
`weights`, this is the Delaunay triangulation of the points. Points are
inserted in the order `order`, by default a biased randomized insertion order.
"""
function triangulate(points::AbstractVector{Point}, weights::AbstractVector{<:Real};
                     ranks::AbstractVector{<:Integer} = 1:length(points),
                     order::AbstractVector{<:Integer} = brio_order(points))
    V = PointSet(collect(points), Float64.(weights), Int.(ranks), enclosing_tetrahedron(points),
                 minimum(weights; init = 0.0))
    return triangulate(V; order)
end

triangulate(points::AbstractVector{Point}; order::AbstractVector{<:Integer} = brio_order(points)) =
    triangulate(DelaunaySet(collect(points), enclosing_tetrahedron(points)); order)

function triangulate(V::VertexSet; order::AbstractVector{<:Integer} = brio_order(npoints(V), v -> point(V, v)))
    n = npoints(V)
    n + 4 < typemax(Int32) || error("more than 2³¹ points; use more chunks")
    T = Triangulation(V, fill(false, n + 4), [Int32.((n + 1, n + 2, n + 3, n + 4))],
                      [UInt32.((0, 0, 0, 0))], [true], UInt32[], Int32[0], zeros(Int32, n + 4),
                      Int32(0), 1, 0x2545F4914F6CDD1D,
                      Tuple{Int,Int}[], Int[], Dict{Tuple{Int32,Int32},Tuple{Int,Int}}())
    # a lattice has about six tetrahedra per point; reserving them up front avoids
    # copying the arrays as they grow
    for a in (T.tets, T.neighbours, T.alive, T.mark)
        sizehint!(a, 6n + 16)
    end
    for v in order
        insert!(T, Int(v))
    end
    return T
end

"Four far points that enclose the box `lo`–`hi`, positively oriented."
function enclosing_tetrahedron(lo, hi)
    centre = (lo .+ hi) ./ 2
    S = 10 * (norm(hi .- lo) + 1)
    far = [centre .+ S .* s for s in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    orient(far...) < 0 && ((far[1], far[2]) = (far[2], far[1]))
    return Tuple(far)
end

function enclosing_tetrahedron(points::AbstractVector{Point})
    lo = ntuple(a -> minimum(p[a] for p in points), 3)
    hi = ntuple(a -> maximum(p[a] for p in points), 3)
    return enclosing_tetrahedron(lo, hi)
end

"""
    tetrahedra(T; far = false)

The tetrahedra of the triangulation, as quadruples of point numbers. Without
`far`, tetrahedra with a vertex of the enclosing tetrahedron are left out.
"""
tetrahedra(T::Triangulation; far = false) =
    [T.tets[t] for t in eachindex(T.tets) if T.alive[t] && (far || !any(v -> is_far(T, v), T.tets[t]))]
```


Orthocentres
------------

The orthocentre ``\mathbf{c}`` of a tetrahedron solves ``|\mathbf{c} - \mathbf{q}_i|^2 - w_i = |\mathbf{c} - \mathbf{q}_1|^2 - w_1`` for ``i = 2, 3, 4``, which is the linear system ``2(\mathbf{q}_i - \mathbf{q}_1)\cdot\mathbf{y} = |\mathbf{q}_i - \mathbf{q}_1|^2 - w_i + w_1`` for ``\mathbf{y} = \mathbf{c} - \mathbf{q}_1``. This is a construction, not a predicate, and floating point is almost always good enough.

The exception is a tetrahedron that is nearly flat. These are common when the points are *almost* degenerate, such as a lattice that is rotated: rounding moves the corners of a square out of their plane by about ``10^{-16}``, and the triangulation, which is exact, has a tetrahedron on these four corners. Its orthocentre is well defined, and lies between those of its neighbours, but in floating point the determinant ``D`` is mostly rounding error, or even zero. The error in ``D`` is of the order of ``u`` times the product of the lengths of the three edges. So if ``D`` is less than ``10^{-6}`` times that product, we compute the orthocentre exactly, with the integers of the [Predicates](@ref) chapter, and round the result.

```julia
#| id: insert
"""
    orthocentre(q, w)

The orthocentre of the tetrahedron with vertices `q` and weights `w`, and the
squared radius of the orthogonal sphere.
"""
function orthocentre(q::NTuple{4,Point}, w::NTuple{4,Float64})
    d = ntuple(i -> q[i + 1] .- q[1], 3)
    b = ntuple(i -> (sum(abs2, d[i]) - w[i + 1] + w[1]) / 2, 3)
    D = det3(d...)
    D^2 > 1e-12 * prod(x -> sum(abs2, x), d) || return orthocentre_exact(q, w)
    y = (det3((b[1], d[1][2], d[1][3]), (b[2], d[2][2], d[2][3]), (b[3], d[3][2], d[3][3])),
         det3((d[1][1], b[1], d[1][3]), (d[2][1], b[2], d[2][3]), (d[3][1], b[3], d[3][3])),
         det3((d[1][1], d[1][2], b[1]), (d[2][1], d[2][2], b[2]), (d[3][1], d[3][2], b[3]))) ./ D
    return q[1] .+ y, sum(abs2, y) - w[1]
end

function orthocentre_exact(q, w)
    K, _ = exact_scale(q, w)
    Q = map(x -> to_integer(BigInt, x, K), q)
    W = map(x -> to_integer(BigInt, x, 2K), w)
    d = ntuple(i -> Q[i + 1] .- Q[1], 3)
    b = ntuple(i -> sum(abs2, d[i]) - W[i + 1] + W[1], 3)
    D = BigFloat(2 * det3(d...))
    y = ntuple(a -> Float64(ldexp(BigFloat(det3(ntuple(i -> Base.setindex(d[i], b[i], a), 3)...)) / D, K)), 3)
    return q[1] .+ y, sum(abs2, y) - w[1]
end
```

Performance
-----------

This package was written to compute the adhesion model of cosmic structure formation, in which the weights are proportional to the time ``t``; the timings come from there. On a ``64^3`` lattice, the periodic triangulation takes 15 to 20 seconds on a single core at ``t = 0.5`` and ``t = 1``. With the ghost copies, that is about four million points, at roughly ``4\,\mu\mathrm{s}`` per point. At later times it gets faster, since most points are hidden and need no new tetrahedra. Without weights, the lattice is completely degenerate, and the exact predicates make the triangulation three times slower. The insertion order matters a lot: row by row, the same triangulation is eight times slower than with the biased randomized order. For a ``128^3`` lattice at a late time, with a margin of half the box, the extended lattice has 17.6 million points; the triangulation takes 100 seconds and 3.4 GB of memory in one block, or 53 seconds and 8.5 GB in eight blocks on eight threads.

Validation
----------

To test the algorithm, we check the definition directly. Every tetrahedron must be positively oriented, the neighbour relations must be symmetric, and no point may be in conflict with any tetrahedron. The last check costs ``O(n)`` per tetrahedron, so we only do it for small triangulations.

```julia
#| id: validate
"""
    validate(T; brute_force = true)

Check the triangulation: orientations, neighbours and, with `brute_force`, that
no point is in conflict with any tetrahedron. Returns a list of problems.
"""
function validate(T::Triangulation; brute_force = true)
    problems = String[]
    for t in eachindex(T.tets)
        T.alive[t] || continue
        orient(tet_points(T, t)...) > 0 || push!(problems, "tetrahedron $t is not positively oriented")
        for k in 1:4
            n = Int(T.neighbours[t][k])
            n == 0 && continue
            T.alive[n] || push!(problems, "tetrahedron $t has a dead neighbour")
            count(==(t), T.neighbours[n]) == 1 || push!(problems, "neighbours $t and $n are not symmetric")
            shared = setdiff(T.tets[t], (T.tets[t][k],))
            issubset(shared, T.tets[n]) || push!(problems, "neighbours $t and $n do not share a face")
        end
        if brute_force
            for v in 1:npoints(T) + 4
                v in T.tets[t] && continue
                conflict(T, t, v) && push!(problems, "point $v is in conflict with tetrahedron $t")
            end
        end
    end
    used = falses(npoints(T) + 4)
    for t in eachindex(T.tets)
        T.alive[t] && (used[collect(T.tets[t])] .= true)
    end
    for v in 1:npoints(T)
        used[v] == !T.hidden[v] || push!(problems, "point $v: hidden flag $(T.hidden[v]) but used $(used[v])")
    end
    return problems
end
```

Tests
-----

```julia
#| file: test/triangulation.jl
using Test
using Random
using LinearAlgebra: det
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

@testset "Triangulation" begin
    <<test-triangulation>>
end
```

Random weighted points: the triangulation passes all checks, some points are hidden, and the tetrahedra (including those with a far vertex) fill the enclosing tetrahedron.

```julia
#| id: test-triangulation
@testset "Random points" begin
    rng = Xoshiro(1)
    for n in (10, 100, 400)
        points = [Tuple(rand(rng, 3)) for _ in 1:n]
        weights = 0.01 .* rand(rng, n)
        T = triangulate(points, weights)
        @test isempty(validate(T))
        volume(t) = det(hcat(collect.(map(v -> RT.point(T, v) .- RT.point(T, t[1]), t[2:4]))...)) / 6
        @test sum(volume, tetrahedra(T; far = true)) ≈ volume((n + 1, n + 2, n + 3, n + 4))
        n == 400 && @test 0 < count(T.hidden) < n ÷ 4
    end
end
```

A cubic lattice without weights is as degenerate as it gets. The triangulation is still valid, has no hidden points, and the tetrahedra without far vertices fill the cube.

```julia
#| id: test-triangulation
@testset "Degenerate lattice" begin
    points = [(Float64(i), Float64(j), Float64(k)) for k in 0:3 for j in 0:3 for i in 0:3]
    T = triangulate(points, zeros(length(points)))
    @test isempty(validate(T))
    @test !any(T.hidden[1:64])
    volume(t) = det(hcat(collect.(map(v -> RT.point(T, v) .- RT.point(T, t[1]), t[2:4]))...)) / 6
    @test sum(volume, tetrahedra(T)) ≈ 27
end
```

Without weights, we get the same triangulation as with equal weights, for random points and for a lattice. Of two points that coincide, the first is hidden.

```julia
#| id: test-triangulation
@testset "Without weights" begin
    sorted(T) = sort([Tuple(sort(collect(t))) for t in tetrahedra(T; far = true)])
    rng = Xoshiro(2)
    random = [Tuple(rand(rng, 3)) for _ in 1:300]
    lattice = [(0.1i, 0.1j, 0.1k) for k in 0:4 for j in 0:4 for i in 0:4]
    for points in (random, lattice)
        T = triangulate(points)
        @test isempty(validate(T))
        @test !any(T.hidden)
        @test sorted(T) == sorted(triangulate(points, zeros(length(points))))
    end
    T = triangulate([random; random[1:20]])
    @test isempty(validate(T))
    @test findall(T.hidden) == 1:20
end
```

The orthocentre has the same power distance to all four vertices, also for the nearly flat tetrahedra of a rotated lattice.

```julia
#| id: test-triangulation
@testset "Orthocentres" begin
    rng = Xoshiro(3)
    turn((x, y, z)) = (cos(0.3) * x - sin(0.3) * y, sin(0.3) * x + cos(0.3) * y, z)
    tilt((x, y, z)) = (x, cos(0.3) * y - sin(0.3) * z, sin(0.3) * y + cos(0.3) * z)
    lattice = [tilt(turn((0.1i, 0.1j, 0.1k))) for k in 0:5 for j in 0:5 for i in 0:5]
    random = [Tuple(rand(rng, 3)) for _ in 1:216]
    for (points, weights) in ((lattice, zeros(216)), (random, zeros(216)), (random, 0.01 .* rand(rng, 216)))
        T = triangulate(points, weights)
        errors = map(tetrahedra(T)) do t
            q, w = map(v -> points[v], t), map(v -> weights[v], t)
            c, r² = orthocentre(q, w)
            c₁, r₁² = RT.orthocentre_exact(q, w)
            max(maximum(abs, c .- c₁) / (1 + maximum(abs, c₁)), maximum(i -> abs(sum(abs2, c .- q[i]) - w[i] - r²), 1:4) / (1 + sum(abs2, c)))
        end
        @test maximum(errors) < 1e-9
    end
end
```
