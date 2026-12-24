# ~/~ begin <<docs/src/index.md#src/RegularTriangulations.jl>>[init]
module RegularTriangulations

using LinearAlgebra: norm, dot
using Random: Xoshiro, shuffle!

export orient, power_test, Triangulation, triangulate, tetrahedra, validate, orthocentre
export LatticeBox, PeriodicTriangulation, periodic_triangulation, box_triangulation, power_vertex
export face_neighbours
export Cell, cell, cells, is_far, neighbour, canonical, edge_ring, foreach_edge, foreach_triangle
export VertexIndex, cells_around, vertex_neighbours
export foreach_face, PowerCell, power_cell, cell_volume, cell_volumes

const Point = NTuple{3,Float64}

# ~/~ begin <<docs/src/predicates.md#predicates>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/predicates.md#predicates>>[1]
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
# ~/~ end
# ~/~ begin <<docs/src/predicates.md#predicates>>[2]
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
# ~/~ end
# ~/~ begin <<docs/src/predicates.md#predicates>>[3]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#structure>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#structure>>[1]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#locate>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#insert>>[init]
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
    # ~/~ begin <<docs/src/triangulation.md#insert-star>>[init]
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
    # ~/~ begin <<docs/src/triangulation.md#insert-cleanup>>[init]
    for t in T.cavity
        T.alive[t] = false
        push!(T.free, t)
    end
    for t in T.cavity, u in T.tets[t]
        T.vertex_mark[u] == stamp && (T.hidden[u] = true)
    end
    T.last = created
    # ~/~ end
    # ~/~ end
end
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#insert>>[1]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#insert>>[2]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#insert>>[3]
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
# ~/~ end
# ~/~ begin <<docs/src/triangulation.md#validate>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/periodic.md#periodic>>[init]
"""
    LatticeBox(N, L)

A cubic lattice of `N³` points in a box of size `L`. Lattice point `(i, j, k)`,
counting from zero, lies at `(i, j, k) .* (L / N)`.
"""
struct LatticeBox
    N::Int
    L::Float64
end

"""
    PeriodicTriangulation

The regular triangulation of a periodic lattice of weighted points. Tetrahedra
are given by the unwrapped lattice indices of their vertices; of all copies, we
store the one whose orthocentre lies in the box. `hidden[i, j, k]` tells whether
lattice point `(i - 1, j - 1, k - 1)` is hidden. When `periodic` is false, only
the points in the box were triangulated, without periodic copies.
`neighbours[i][k]` is the tetrahedron across the face opposite vertex `k` of
tetrahedron `i`, possibly as a periodic copy, or 0 if there is none (on the
convex hull of a triangulation without periodic copies).
"""
struct PeriodicTriangulation
    box::LatticeBox
    weights::Array{Float64,3}
    tetrahedra::Vector{NTuple{4,NTuple{3,Int16}}}
    neighbours::Vector{NTuple{4,UInt32}}
    hidden::Array{Bool,3}
    margin::Float64
    periodic::Bool
end

lattice_point(box::LatticeBox, j) = j .* (box.L / box.N)
lattice_weight(w, j) = w[mod(j[1], size(w, 1)) + 1, mod(j[2], size(w, 2)) + 1, mod(j[3], size(w, 3)) + 1]

"""
    LatticeSet

The points of the periodic lattice on `box` with unwrapped indices from `lo` to
`lo .+ dims .- 1`. For each point we keep its lattice index, weight and rank,
18 bytes in all; the position follows from the index.
"""
struct LatticeSet <: VertexSet
    Δq::Float64
    index::Vector{NTuple{3,Int16}}
    weights::Vector{Float64}
    ranks::Vector{Int32}
    far::NTuple{4,Point}
    far_weight::Float64
end

function LatticeSet(box::LatticeBox, w::AbstractArray{<:Real,3}, lo, dims)
    N, Δq = box.N, box.L / box.N
    all(a -> typemin(Int16) <= lo[a] && lo[a] + dims[a] <= typemax(Int16), 1:3) ||
        error("lattice indices do not fit in Int16")
    N^3 < typemax(Int32) || error("lattice ranks do not fit in Int32")
    index = vec([Int16.((lo[1] + i, lo[2] + j, lo[3] + k))
                 for i in 0:dims[1]-1, j in 0:dims[2]-1, k in 0:dims[3]-1])
    weights = [Float64(lattice_weight(w, J)) for J in index]
    ranks = [Int32(mod(J[1], N) + N * mod(J[2], N) + N^2 * mod(J[3], N) + 1) for J in index]
    far = enclosing_tetrahedron(lo .* Δq, (lo .+ dims .- 1) .* Δq)
    return LatticeSet(Δq, index, weights, ranks, far, min(minimum(w), 0.0))
end

npoints(V::LatticeSet) = length(V.index)
lattice_index(V::LatticeSet, v) = V.index[v]
point(V::LatticeSet, v) = v <= npoints(V) ? V.index[v] .* V.Δq : V.far[v - npoints(V)]
weight(V::LatticeSet, v) = v <= npoints(V) ? V.weights[v] : V.far_weight
rank(V::LatticeSet, v) = v <= npoints(V) ? Int(V.ranks[v]) : typemin(Int) ÷ 2
# ~/~ end
# ~/~ begin <<docs/src/periodic.md#periodic>>[1]
"""
    periodic_triangulation(box, w, s; margin = min(4s, L/2) + 2Δq, chunks = 1)

The regular triangulation of the periodic lattice on `box` with weights `w`, where
`s` bounds the gradient of the weights, ``|∇w| ≤ 2s``. The box is split into
`chunks` blocks along each axis, which are triangulated separately, in parallel
when Julia runs with more than one thread. The margin is enlarged until all
tetrahedra are certified.
"""
function periodic_triangulation(box::LatticeBox, w::AbstractArray{<:Real,3}, s::Real;
                                margin::Real = min(4s, box.L / 2) + 2box.L / box.N,
                                chunks::Integer = 1)
    N = box.N
    size(w) == (box.N, box.N, box.N) || throw(DimensionMismatch("the weights must be an N × N × N array with N = $(box.N)"))
    weights = Float64.(w)
    cuts = [round(Int, i * N / chunks) for i in 0:chunks]
    blocks = vec([((cuts[i], cuts[j], cuts[k]), (cuts[i + 1], cuts[j + 1], cuts[k + 1]))
                  for i in 1:chunks, j in 1:chunks, k in 1:chunks])
    parts = Vector{Vector{NTuple{4,NTuple{3,Int16}}}}(undef, length(blocks))
    margins = zeros(length(blocks))
    Threads.@threads :dynamic for b in eachindex(blocks)
        parts[b], margins[b] = triangulate_block(box, weights, s, margin, blocks[b]...)
    end
    tetrahedra = Vector{NTuple{4,NTuple{3,Int16}}}(undef, sum(length, parts))
    i = 0
    for b in eachindex(parts)
        copyto!(tetrahedra, i + 1, parts[b])
        i += length(parts[b])
        parts[b] = NTuple{4,NTuple{3,Int16}}[]
    end
    return PeriodicTriangulation(box, weights, tetrahedra, face_neighbours(tetrahedra, N),
                                 hidden_flags(tetrahedra, box), maximum(margins), true)
end

# triangulate the block of lattice points `lo`–`hi - 1` with a margin around it
function triangulate_block(box, weights, s, margin, lo, hi)
    N, Δq = box.N, box.L / box.N
    while true
        m = ceil(Int, margin / Δq)
        T = triangulate(LatticeSet(box, weights, lo .- m, hi .- lo .+ 2m))
        part, failures, required = collect_periodic(T, box, lo, hi, s, m)
        T = nothing
        GC.gc()   # the triangulation is large: free it before the next one
        failures == 0 && return part, m * Δq
        @info "periodic triangulation: $failures tetrahedra not certified with margin $(m * Δq); enlarging to $required"
        margin = max(required, (m + 1) * Δq)
    end
end

in_box(J, N) = all(a -> 0 <= a < N, J)

# a lattice point is hidden if no copy of it is a vertex of the triangulation
function hidden_flags(tetrahedra, box)
    N = box.N
    hidden = fill(true, N, N, N)
    for tet in tetrahedra, J in tet
        hidden[(mod.(J, N) .+ 1)...] = false
    end
    return hidden
end
# ~/~ end
# ~/~ begin <<docs/src/periodic.md#periodic>>[2]
function collect_periodic(T::Triangulation{LatticeSet}, box::LatticeBox, lo, hi, s, m)
    N, Δq, L = box.N, box.L / box.N, box.L
    result = NTuple{4,NTuple{3,Int16}}[]
    failures = 0
    required = 0.0
    for t in eachindex(T.tets)
        T.alive[t] || continue
        tet = T.tets[t]
        any(v -> is_far(T, v), tet) && continue
        J = map(v -> lattice_index(T.vertices, v), tet)
        # translate so that the smallest vertex lies in the box, then by the period
        # that brings the orthocentre into the box
        J₀ = map(j -> j .- N .* fld.(minimum(J), N), J)
        q₀ = map(j -> lattice_point(box, j), J₀)
        c₀, _ = orthocentre(q₀, map(v -> weight(T, v), tet))
        n = fld.(c₀, L)
        map(j -> j .- N .* n, J₀) == J || continue
        c = c₀ .- n .* L
        # keep it if the orthocentre lies in this block; the outer faces of the
        # box are left open, so that rounding cannot put `c` outside all blocks
        all(a -> (lo[a] == 0 || c[a] >= lo[a] * Δq) && (hi[a] == N || c[a] < hi[a] * Δq), 1:3) || continue
        δ = minimum(q -> norm(c₀ .- q), q₀)
        h = min(2s + δ, L / 2)
        certified = all(a -> c[a] - h > (lo[a] - m - 1) * Δq && c[a] + h < (hi[a] + m) * Δq, 1:3)
        if !certified
            failures += 1
            required = max(required, maximum(a -> max(h - (c[a] - lo[a] * Δq), c[a] + h - hi[a] * Δq), 1:3))
        end
        push!(result, J)
    end
    return result, failures, required
end

"""
    power_vertex(P::PeriodicTriangulation, tet)

The orthocentre of a tetrahedron of a periodic triangulation, in unwrapped
coordinates.
"""
function power_vertex(P::PeriodicTriangulation, tet)
    orthocentre(map(J -> lattice_point(P.box, J), tet), map(J -> Float64(lattice_weight(P.weights, J)), tet))[1]
end
# ~/~ end
# ~/~ begin <<docs/src/periodic.md#periodic>>[3]
"""
    box_triangulation(box, w)

The regular triangulation of the lattice points in `box` with weights `w`,
without periodic copies.
"""
function box_triangulation(box::LatticeBox, w::AbstractArray{<:Real,3})
    N = box.N
    size(w) == (box.N, box.N, box.N) || throw(DimensionMismatch("the weights must be an N × N × N array with N = $(box.N)"))
    weights = Float64.(w)
    T = triangulate(LatticeSet(box, weights, (0, 0, 0), (N, N, N)))
    # number the tetrahedra that we keep, and translate their neighbours
    number = zeros(UInt32, length(T.tets))
    n = 0
    for t in eachindex(T.tets)
        T.alive[t] && !any(v -> is_far(T, v), T.tets[t]) && (number[t] = n += 1)
    end
    tetrahedra = Vector{NTuple{4,NTuple{3,Int16}}}(undef, n)
    neighbours = Vector{NTuple{4,UInt32}}(undef, n)
    for t in eachindex(T.tets)
        number[t] == 0 && continue
        tetrahedra[number[t]] = map(v -> lattice_index(T.vertices, v), T.tets[t])
        neighbours[number[t]] = map(m -> m == 0 ? UInt32(0) : number[m], T.neighbours[t])
    end
    hidden = reshape(T.hidden[1:N^3], N, N, N)
    return PeriodicTriangulation(box, weights, tetrahedra, neighbours, hidden, 0.0, false)
end
# ~/~ end
# ~/~ begin <<docs/src/periodic.md#periodic>>[4]
function sort3(a, b, c)
    a, b = minmax(a, b)
    b, c = minmax(b, c)
    a, b = minmax(a, b)
    return (a, b, c)
end

function face_key(face, N)
    key = UInt128(0)
    for J in face, x in J
        y = x + 2N
        0 <= y < 4096 || error("lattice index $x out of range for a face key")
        key = (key << 12) | UInt128(y)
    end
    return key
end

"""
    face_neighbours(tetrahedra, N)

The neighbours of the tetrahedra of a (periodic) triangulation of a lattice of
`N³` points: element `k` of `neighbours[i]` is the tetrahedron across the face
opposite vertex `k` of tetrahedron `i`, or 0 if there is none.
"""
function face_neighbours(tetrahedra::AbstractVector{NTuple{4,NTuple{3,Int16}}}, N::Integer)
    n = length(tetrahedra)
    4n < typemax(UInt32) || error("too many tetrahedra for face matching")
    faces = Vector{Tuple{UInt128,UInt32}}(undef, 4n)
    for (t, tet) in enumerate(tetrahedra), k in 1:4
        face = others(tet, k)
        shift = N .* fld.(minimum(face), N)
        faces[4(t - 1) + k] = (face_key(sort3(map(J -> Int.(J) .- shift, face)...), N), UInt32(4(t - 1) + k - 1))
    end
    sort!(faces)
    neighbours = fill((UInt32(0), UInt32(0), UInt32(0), UInt32(0)), n)
    i = 1
    while i <= 4n
        if i < 4n && faces[i][1] == faces[i + 1][1]
            (t₁, k₁), (t₂, k₂) = divrem(faces[i][2], 4) .+ 1, divrem(faces[i + 1][2], 4) .+ 1
            neighbours[t₁] = Base.setindex(neighbours[t₁], UInt32(t₂), Int(k₁))
            neighbours[t₂] = Base.setindex(neighbours[t₂], UInt32(t₁), Int(k₂))
            i += 2
        else
            i += 1
        end
    end
    return neighbours
end
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation>>[init]
# ~/~ begin <<docs/src/navigation.md#navigation-cells>>[init]
"""
    Cell

A tetrahedron of a triangulation, as a position to navigate from: its number
`index`, its `vertices`, and the `shift` in whole periods from the stored
tetrahedron to this copy, which is already included in the vertices. The vertices
are point numbers for a `Triangulation`, and unwrapped lattice indices for a
`PeriodicTriangulation`.
"""
struct Cell{V}
    index::Int
    vertices::NTuple{4,V}
    shift::NTuple{3,Int}
end

"""
    cell(T, t)

The [`Cell`](@ref) of tetrahedron number `t`, as it is stored.
"""
cell(T::Triangulation, t::Integer) = Cell(Int(t), map(Int, T.tets[t]), (0, 0, 0))
cell(P::PeriodicTriangulation, t::Integer) = Cell(Int(t), map(J -> Int.(J), P.tetrahedra[t]), (0, 0, 0))

"""
    cells(T)

Iterate over all cells of a triangulation. For a `Triangulation`, this includes
the cells with a far vertex, see [`is_far`](@ref).
"""
cells(T::Triangulation) = (cell(T, t) for t in eachindex(T.tets) if T.alive[t])
cells(P::PeriodicTriangulation) = (cell(P, t) for t in eachindex(P.tetrahedra))

"""
    is_far(T, v)
    is_far(T, c::Cell)

Is `v` one of the four far vertices that enclose the points of a `Triangulation`,
or does the cell `c` have such a vertex? Never true for a `PeriodicTriangulation`.
"""
is_far(::PeriodicTriangulation, v) = false
is_far(T::Triangulation, c::Cell) = any(v -> is_far(T, v), c.vertices)
is_far(::PeriodicTriangulation, ::Cell) = false

"""
    power_vertex(T, c::Cell)

The vertex of the power diagram that is dual to the cell `c`: its orthocentre.
"""
power_vertex(T::Triangulation, c::Cell) = orthocentre(map(v -> point(T, v), c.vertices), map(v -> weight(T, v), c.vertices))[1]
power_vertex(P::PeriodicTriangulation, c::Cell) = power_vertex(P, c.vertices)
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-cells>>[1]
# the number of the tetrahedron across the face opposite vertex `k`, or 0
neighbour_number(T, c::Cell, k) = Int(T.neighbours[c.index][k])

"""
    neighbour(T, c::Cell, k)

The cell across the face opposite vertex `k` of `c`, in the same frame as `c`, or
`nothing` if there is none.
"""
function neighbour(T::Triangulation, c::Cell, k::Integer)
    n = neighbour_number(T, c, k)
    return n == 0 ? nothing : cell(T, n)
end

function neighbour(P::PeriodicTriangulation, c::Cell, k::Integer)
    n = neighbour_number(P, c, k)
    n == 0 && return nothing
    N = P.box.N
    d = cell(P, n)
    face = others(c.vertices, k)
    all(f -> f in d.vertices, face) && return d   # usually there is no shift
    for w in d.vertices
        gap = face[1] .- w
        all(x -> mod(x, N) == 0, gap) || continue
        vertices = map(J -> J .+ gap, d.vertices)
        all(f -> f in vertices, face) && return Cell(d.index, vertices, div.(gap, N))
    end
    throw(ArgumentError("tetrahedra $(c.index) and $n do not share a face"))
end
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-cells>>[2]
"""
    canonical(T, simplex)

Move a tuple of vertices by whole periods, such that the smallest one lies in the
box. Returns the moved simplex, and the number of periods by which `simplex` was
shifted from it. For a `Triangulation` nothing moves.
"""
canonical(::Triangulation, simplex::Tuple) = simplex, (0, 0, 0)
function canonical(P::PeriodicTriangulation, simplex::Tuple)
    N = P.box.N
    n = fld.(minimum(simplex), N)
    return map(J -> J .- N .* n, simplex), n
end
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-edges>>[init]
const EDGES = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))

# the number of vertex `v` in the cell
function vertex_number(c::Cell, v)
    for k in 1:4
        c.vertices[k] == v && return k
    end
    throw(ArgumentError("$v is not a vertex of cell $(c.index)"))
end

# the two vertices of the cell other than `a` and `b`
function opposite_edge(c::Cell, a, b)
    i, j = minmax(vertex_number(c, a), vertex_number(c, b))
    k = i == 1 ? (j == 2 ? 3 : 2) : 1
    return c.vertices[k], c.vertices[10 - i - j - k]
end

# the number of the edge `ab` in the cell
function edge_number(c::Cell, a, b)
    i, j = minmax(vertex_number(c, a), vertex_number(c, b))
    return findfirst(==((i, j)), EDGES)::Int
end

# collect the cells around the edge `ab` in `ring`: true if the ring is closed,
# false if it is open. If `ab` is given as edge number `e` of the first cell, give
# up and return nothing when that cell does not own the edge.
function walk_ring!(ring::Vector{<:Cell}, T, start::Cell, a, b, e = 0)
    empty!(ring)
    push!(ring, start)
    x, y = opposite_edge(start, a, b)
    for side in 1:2
        c, behind, ahead = side == 1 ? (start, x, y) : (start, y, x)
        while true
            k = vertex_number(c, behind)
            # look at the number first: most walks end here
            n = neighbour_number(T, c, k)
            n == 0 && break
            e != 0 && n < start.index && return nothing
            c = neighbour(T, c, k)::typeof(start)
            if n == start.index
                c.shift == start.shift && return true
                e != 0 && edge_number(c, a, b) < e && return nothing
            end
            push!(ring, c)
            u, v = opposite_edge(c, a, b)
            behind, ahead = ahead, (u == ahead ? v : u)
        end
        # an open ring: put the start at the end, and walk the other way
        side == 1 && reverse!(ring)
    end
    return false
end

"""
    edge_ring(T, c::Cell, a, b)

The cells around the edge between the vertices `a` and `b` of the cell `c`, in
order. Returns the cells, and whether the ring is closed. A closed ring starts
with `c`; an open one runs from one face of the convex hull to another.
"""
function edge_ring(T, c::Cell, a, b)
    ring = typeof(c)[]
    return ring, walk_ring!(ring, T, c, a, b)::Bool
end
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-edges>>[1]
"""
    foreach_edge(f, T; select = (a, b) -> true)

Call `f(a, b, ring, closed)` for every edge of the triangulation for which
`select(a, b)` is true, in no particular order. The vector `ring` has the cells
around the edge in order, and `closed` tells whether they go all the way around.
The ring is reused: copy it to keep it. Edges with a far vertex are skipped, but
the ring of an edge on the outside of a `Triangulation` has cells with a far
vertex, see [`is_far`](@ref).

An edge on the convex hull of a triangulation from `box_triangulation` has an
open ring. Where that hull has a dent, the cells around an edge can form more than
one open ring, and `f` is called for each.
"""
function foreach_edge(f, T; select = (a, b) -> true)
    ring = Cell{vertex_type(T)}[]
    for c in cells(T), e in 1:6
        i, j = EDGES[e]
        a, b = c.vertices[i], c.vertices[j]
        (is_far(T, a) || is_far(T, b)) && continue
        select(a, b) || continue
        closed = walk_ring!(ring, T, c, a, b, e)
        closed === nothing || f(a, b, ring, closed)
    end
end

vertex_type(::Triangulation) = Int
vertex_type(::PeriodicTriangulation) = NTuple{3,Int}
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-triangles>>[init]
"""
    foreach_triangle(f, T; select = (a, b, c) -> true)

Call `f(triangle, c, d)` for every triangle of the triangulation for which
`select` is true for its three vertices. The vertices of `triangle` are sorted;
`c` and `d` are the cells on either side. On the convex hull of a triangulation
from `box_triangulation`, `d` is `nothing`. Triangles with a far vertex are
skipped.
"""
function foreach_triangle(f, T; select = (a, b, c) -> true)
    for c in cells(T), k in 1:4
        triangle = sort3(others(c.vertices, k)...)
        any(v -> is_far(T, v), triangle) && continue
        select(triangle...) || continue
        0 < neighbour_number(T, c, k) < c.index && continue
        d = neighbour(T, c, k)
        # a neighbour that is a copy of the same tetrahedron: the lowest face wins
        d !== nothing && d.index == c.index && opposite_vertex(d, triangle) < k && continue
        f(triangle, c, d)
    end
end

# the number of the vertex of the cell that is not in the triangle
opposite_vertex(c::Cell, triangle) = findfirst(v -> !(v in triangle), c.vertices)::Int
# ~/~ end
# ~/~ begin <<docs/src/navigation.md#navigation-vertices>>[init]
"""
    VertexIndex(T)

An index of the triangulation `T` that gives one tetrahedron for every vertex, to
find the cells around a vertex with [`cells_around`](@ref).
"""
struct VertexIndex{D}
    first::Array{UInt32,D}
end

function VertexIndex(T::Triangulation)
    first = zeros(UInt32, npoints(T))
    for c in cells(T), v in c.vertices
        is_far(T, v) || (first[v] = c.index)
    end
    return VertexIndex(first)
end

function VertexIndex(P::PeriodicTriangulation)
    N = P.box.N
    first = zeros(UInt32, N, N, N)
    for (t, tet) in enumerate(P.tetrahedra), J in tet
        first[(mod.(J, N) .+ 1)...] = t
    end
    return VertexIndex(first)
end

# a cell with the vertex `v`, or nothing if `v` is hidden
function start_cell(T::Triangulation, index::VertexIndex, v)
    t = index.first[v]
    return t == 0 ? nothing : cell(T, t)
end

function start_cell(P::PeriodicTriangulation, index::VertexIndex, v)
    N = P.box.N
    t = index.first[(mod.(v, N) .+ 1)...]
    t == 0 && return nothing
    c = cell(P, t)
    # move the copy of `v` in the stored tetrahedron to `v`
    w = c.vertices[findfirst(J -> all(==(0), mod.(J .- v, N)), c.vertices)]
    return Cell(c.index, map(J -> J .+ v .- w, c.vertices), div.(v .- w, N))
end

"""
    cells_around(T, index::VertexIndex, v)

All cells that have the vertex `v`, in no particular order; none if `v` is hidden.
In a periodic triangulation, `v` can be any copy of a lattice point, and the cells
are moved to it. For a point on the convex hull of a triangulation from
`box_triangulation`, where the hull has a dent, some of the cells can be missed.
"""
function cells_around(T, index::VertexIndex, v)
    found = Cell{vertex_type(T)}[]
    start = start_cell(T, index, v)
    start === nothing && return found
    seen = Set([(start.index, start.shift)])
    push!(found, start)
    n_done = 0
    while n_done < length(found)
        c = found[n_done += 1]
        for k in 1:4
            c.vertices[k] == v && continue
            d = neighbour(T, c, k)
            (d === nothing || (d.index, d.shift) in seen) && continue
            push!(seen, (d.index, d.shift))
            push!(found, d)
        end
    end
    return found
end

"""
    vertex_neighbours(T, index::VertexIndex, v)

The vertices that share an edge with `v`: the points whose power cells touch that
of `v`. Far vertices are left out.
"""
function vertex_neighbours(T, index::VertexIndex, v)
    vertices = Set{vertex_type(T)}()
    for c in cells_around(T, index, v), w in c.vertices
        w == v || is_far(T, w) || push!(vertices, w)
    end
    return collect(vertices)
end

"""
    edge_ring(T, index::VertexIndex, a, b)

The cells around the edge `ab`, and whether they form a closed ring. If `a` and
`b` do not share an edge, there are no cells, and the ring is not closed.
"""
function edge_ring(T, index::VertexIndex, a, b)
    around = cells_around(T, index, a)
    k = findfirst(c -> b in c.vertices, around)
    k === nothing && return empty(around), false
    return edge_ring(T, around[k], a, b)
end
# ~/~ end
# ~/~ end
# ~/~ begin <<docs/src/voronoi.md#voronoi>>[init]
# ~/~ begin <<docs/src/voronoi.md#voronoi-faces>>[init]
# the position of a vertex
point(P::PeriodicTriangulation, v) = lattice_point(P.box, v)

cross3(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

"The area of a polygon, as a vector in the direction of its normal."
function area_vector(polygon)
    A = (0.0, 0.0, 0.0)
    for i in 2:length(polygon)-1
        A = A .+ cross3(polygon[i] .- polygon[1], polygon[i + 1] .- polygon[1])
    end
    return A ./ 2
end

# put the corners of the face dual to `ab` in `polygon`; true if the face is bounded
function face_polygon!(polygon, T, ring, closed, a, b)
    empty!(polygon)
    bounded = closed
    for c in ring
        push!(polygon, power_vertex(T, c))
        bounded &= !is_far(T, c)
    end
    dot(area_vector(polygon), point(T, b) .- point(T, a)) < 0 && reverse!(polygon)
    return bounded
end

"""
    foreach_face(f, T; select = (a, b) -> true)

Call `f(a, b, polygon, bounded)` for every face of the Voronoi or power diagram,
between the cells of `a` and `b`, for which `select(a, b)` is true. The vector
`polygon` has the positions of the corners, counterclockwise when seen from `b`.
It is reused: copy it to keep it.

If a face is not `bounded`, some of its corners are missing or stand for a
direction in which the face continues to infinity.
"""
function foreach_face(f, T; select = (a, b) -> true)
    polygon = Point[]
    foreach_edge(T; select) do a, b, ring, closed
        bounded = face_polygon!(polygon, T, ring, closed, a, b)
        f(a, b, polygon, bounded)
    end
end
# ~/~ end
# ~/~ begin <<docs/src/voronoi.md#voronoi-cells>>[init]
"""
    PowerCell

A cell of the Voronoi or power diagram, from [`power_cell`](@ref): the position of
its point `site`, the `neighbours` with which it shares a face, the corners of
these `faces`, counterclockwise when seen from outside, and whether the cell is
`bounded`. A hidden point has a cell without faces.
"""
struct PowerCell{V}
    site::Point
    neighbours::Vector{V}
    faces::Vector{Vector{Point}}
    bounded::Bool
end

"""
    power_cell(T, index::VertexIndex, v)

The cell of the point `v` in the Voronoi or power diagram, see [`PowerCell`](@ref).
In a periodic triangulation, `v` can be any copy of a lattice point.
"""
function power_cell(T, index::VertexIndex, v)
    V = vertex_type(T)
    neighbours, faces = V[], Vector{Point}[]
    around = cells_around(T, index, v)
    bounded = !any(c -> is_far(T, c), around)
    ring = Cell{V}[]
    seen = Set{V}()
    for c in around, w in c.vertices
        (w == v || is_far(T, w) || w in seen) && continue
        push!(seen, w)
        closed = walk_ring!(ring, T, c, v, w)::Bool
        polygon = Point[]
        bounded &= face_polygon!(polygon, T, ring, closed, v, w)
        push!(neighbours, w)
        push!(faces, polygon)
    end
    return PowerCell{V}(point(T, v), neighbours, faces, bounded)
end
# ~/~ end
# ~/~ begin <<docs/src/voronoi.md#voronoi-volumes>>[init]
"""
    cell_volume(c::PowerCell)

The volume of a cell: infinite if it is unbounded, and zero for a hidden point.
"""
cell_volume(c::PowerCell) =
    c.bounded ? sum(p -> dot(area_vector(p), p[1] .- c.site), c.faces; init = 0.0) / 3 : Inf

# where the volume of `v` is stored
slot(::Triangulation, v) = v
slot(P::PeriodicTriangulation, v) = CartesianIndex(mod.(v, P.box.N) .+ 1)

"""
    cell_volumes(T)

The volumes of all cells of the Voronoi or power diagram: a vector for a
`Triangulation`, and an `N × N × N` array for a `PeriodicTriangulation`. Unbounded
cells have an infinite volume, and hidden points have volume zero.
"""
function cell_volumes(T)
    volumes = empty_volumes(T)
    foreach_face(T) do a, b, polygon, bounded
        i, j = slot(T, a), slot(T, b)
        if bounded
            A = area_vector(polygon)
            volumes[i] += dot(A, polygon[1] .- point(T, a)) / 3
            volumes[j] += dot(A, point(T, b) .- polygon[1]) / 3
        else
            volumes[i] = volumes[j] = Inf
        end
    end
    return volumes
end

empty_volumes(P::PeriodicTriangulation) = zeros(size(P.weights))
function empty_volumes(T::Triangulation)
    visible = [!T.hidden[v] for v in 1:npoints(T)]
    # a single point has all of space, but no faces
    return count(visible) == 1 ? ifelse.(visible, Inf, 0.0) : zeros(npoints(T))
end
# ~/~ end
# ~/~ end

end
# ~/~ end
