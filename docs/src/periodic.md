Periodic triangulations
=======================

In many applications the points form a lattice in a periodic box, each with its own weight. Here we compute the regular triangulation of such a lattice, by surrounding the box with copies of the points within a margin.

Triangulations of periodic spaces were studied by [CaroliTeillaud2009, CaroliTeillaud2016](@citet), and their work is the basis of the periodic triangulations in CGAL [CGALPeriodic2018](@cite). They insert the points into a triangulation of the periodic space itself. For this to work, the tetrahedra must be small compared to the box; as long as they are not, the algorithm works in a larger space that has 27 copies of the box. Our approach is simpler, but computes more than is needed: we make an ordinary triangulation of the points and the copies around them, and take one period out of it. The tetrahedra may then be as large as the box, which happens when many points are hidden.

Ghost copies
------------

In a periodic box, every point has infinitely many copies, and the regular triangulation of all of them is periodic. We compute a finite part of it: we add the copies of the points that lie within a *margin* ``m`` of the box, and triangulate the lot. Every tetrahedron of the periodic triangulation appears many times in the result, and we keep one copy: the one whose orthocentre lies in the box.

The decision which copy to keep must not depend on rounding errors, or we might keep two copies of a tetrahedron, or none. So we first translate each tetrahedron by a whole number of periods, such that its lexicographically smallest vertex lies in the box. All copies of a tetrahedron then give exactly the same coordinates. We compute the orthocentre from these, find the number of periods ``\mathbf{n}`` by which it lies outside the box, and keep the copy that is translated by ``-\mathbf{n}L`` from the first one.

But not every tetrahedron that we find is correct: near the edge of the extended region, a tetrahedron may be missing a conflict with a copy that we did not add. We need the margin to be wide enough, and we would like to know this for sure.

How wide the margin has to be
-----------------------------

Take a tetrahedron with orthocentre ``\mathbf{c}`` and orthogonal radius ``r``. A point ``\mathbf{p}`` is in conflict with it if ``|\mathbf{c} - \mathbf{p}|^2 - w_p < r^2``. We want to know how far from ``\mathbf{c}`` such a point can be. Without more information, arbitrarily far, since a large weight can compensate any distance. But often the weights are samples of a smooth function, and we know a bound on its gradient: ``|\nabla w| \le 2s``. The length ``s`` has a direct interpretation. If we write the power distance as ``|\mathbf{x} - \mathbf{q}|^2 - w(\mathbf{q})`` and look for the ``\mathbf{q}`` that minimises it, we find ``\mathbf{x} = \mathbf{q} - \nabla w / 2``: as long as this map is one-to-one, the weights move the cell of ``\mathbf{q}`` by ``-\nabla w / 2``, and ``s`` is the largest displacement.
So ``w_p \le w_q + 2s|\mathbf{p} - \mathbf{q}|`` for any vertex ``\mathbf{q}`` of the tetrahedron. Write ``d = |\mathbf{c} - \mathbf{p}|`` and ``\delta = |\mathbf{c} - \mathbf{q}|``; then ``r^2 = \delta^2 - w_q`` and ``|\mathbf{p} - \mathbf{q}| \le d + \delta``. The conflict condition implies

```math
d^2 - 2s(d + \delta) < \delta^2,
\qquad\text{so}\qquad
d < s + \sqrt{s^2 + 2s\delta + \delta^2} = 2s + \delta.
```

All points that can be in conflict with the tetrahedron lie within ``2s + \delta`` of its orthocentre. Here ``\delta`` is the distance between the orthocentre and a vertex. We can bound it too. A point ``\mathbf{x}`` in the power cell of ``\mathbf{q}`` has ``|\mathbf{x} - \mathbf{q}|^2 - w_q \le |\mathbf{x} - \mathbf{p}|^2 - w_p`` for every lattice point ``\mathbf{p}``, in particular the nearest one, at a distance of at most ``\Delta = \frac{\sqrt{3}}{2}\Delta q``. The same argument then gives ``|\mathbf{x} - \mathbf{q}| \le 2s + \Delta``: a power cell never reaches further from its point than twice the largest displacement, plus half a lattice diagonal. The orthocentre of a tetrahedron is in the (closed) power cells of all its vertices, so ``\delta \le 2s + \Delta``.

A tetrahedron with its orthocentre in the box therefore has all its potential conflicts within ``2s + \delta \le 4s + \Delta`` of the box, and so do its vertices.

Half a box is always enough
---------------------------

There is a second bound, which holds for any weights. All copies of a point have the same weight, so the copy nearest to the orthocentre has the smallest power distance to it. If any copy is in conflict with a tetrahedron, the nearest copy is too, and the nearest copy lies within ``L/2`` of the orthocentre along each axis. The same goes for the vertices of the tetrahedron: if a vertex were not the copy nearest to the orthocentre, the nearest copy would be in conflict. So everything that matters for a tetrahedron lies within ``L/2`` of its orthocentre along each axis, and since we keep the copy with its orthocentre in the box, a margin of ``L/2`` is always enough.

In practice, this bound wins as soon as a substantial part of the points is hidden. If the largest displacement ``s`` is a fifth of the box, ``2s + \delta`` is already about half a box. We might hope to do better by looking at relative displacements only: adding a linear function to all weights does not change the triangulation (it shifts the power diagram as a whole), so what counts is how much the displacement varies over the region around a tetrahedron. But that does not give a useful bound either: points become hidden precisely where the variation of the displacement over a region exceeds the size of the region. The margin we need really is set by the size of the regions of hidden points that a single tetrahedron spans, and the gradient bound only helps when the weights vary little.

Certification
-------------

We choose the margin ``\min(4s, L/2) + 2\Delta q``, and *certify* every tetrahedron afterwards. It is correct if, along each axis, the points within ``h = \min(2s + \delta, L/2)`` of its orthocentre are all present. If any tetrahedron fails, we enlarge the margin to what the failing tetrahedra need, and try again. With a margin of ``L/2 + 2\Delta q``, all tetrahedra pass.

The bound ``s`` is up to the caller. If it comes from finite samples of the gradient, note that between the lattice points the gradient can be slightly larger, and add a safety factor.

Triangulating in blocks
-----------------------

The margin does not have to be wide compared to the box, but when the weights vary strongly it is: with a margin of half the box, the extended lattice has eight times as many points as the box itself. To limit the memory, we can split the box into ``k^3`` blocks and triangulate each block separately, with its own margin. From the triangulation of a block we keep the tetrahedra whose orthocentre lies in that block, and certify them exactly as above, with the faces of the block in place of those of the box. Every tetrahedron of the periodic triangulation has its orthocentre in exactly one block, so together the blocks give each tetrahedron once. The blocks are independent, so they can also be triangulated in parallel, at the cost of the memory of one block per thread.

Since the margin stays the same, smaller blocks mean more overlap: with two blocks along each axis, and a margin of half the box, the blocks together have 3.4 times as many points as the box in one piece, but each block needs only 43 percent of its memory. Which is best depends on the machine: one block when the memory allows it, otherwise as few blocks as fit, and as many threads as the memory allows.

To decide in which block an orthocentre lies, we compare it with the faces of the blocks, which are computed in the same way for both blocks that share them. The outer faces of the box are left open, so that an orthocentre that rounds to exactly ``L`` still lands in a block.

Without periodicity
-------------------

Periodicity is not always what we want: the periodic copies may be an artefact of the way the weights were made, and then the margin spends most of its work making the triangulation near the faces agree with copies that mean nothing. For such a box, we can triangulate just the ``N^3`` lattice points in the box, without a margin. That is eight times fewer points than the periodic triangulation with a margin of half the box.

What do we lose? With a margin of zero, the certification of the previous section only certifies the tetrahedra whose orthocentre lies further than ``h \ge 2s + \delta`` from the faces. That can be a small part of them, since the global bound ``s`` is often far too pessimistic: about 2 percent in a constrained simulation of the Local Universe, on a ``128^3`` lattice in a box of ``180\,h^{-1}\mathrm{Mpc}``. In practice the damage is confined to a thin layer. For that simulation, we compared the triangulation of the box with the periodic one, binning the tetrahedra by the distance of their orthocentre to the nearest face:

| distance to the faces (``h^{-1}\mathrm{Mpc}``) | 0–5 | 5–10 | 10–15 | ≥ 15 |
|:--|:--|:--|:--|:--|
| not in the periodic triangulation | 42 % | 2.9 % | 0.25 % | 0 |

and the deepest lattice point that is hidden in one but not in the other lies ``11\,h^{-1}\mathrm{Mpc}`` from a face. So we do not certify the tetrahedra of the box triangulation. Near the convex hull of the lattice, edges and triangles miss some of their tetrahedra (those with a far vertex), so the power cells there are incomplete.

Implementation
--------------

A `LatticeBox` describes a cubic lattice of ``N^3`` points in a box of size ``L``, and the weights are given as an ``N^3`` array. We store the vertices of the periodic tetrahedra as *unwrapped* integer lattice indices, so that their positions are ``\mathbf{j}\,\Delta q`` and the tetrahedra are not cut by the box boundary.

```julia
#| id: periodic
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
```


The points of the extended lattice are a `LatticeSet`. Their positions follow from their lattice indices, so we only store the index, as three 16-bit integers, the weight, and the rank, which is the linear index of the periodic original. That is 18 bytes per point, against about 220 for its tetrahedra. (Computing the weight and the rank from the index on the fly saves another 12 bytes, but the integer divisions involved make the triangulation more than twice as slow.) `triangulate` inserts the points in the biased randomized order of the [Triangulation](@ref) chapter.

```julia
#| id: periodic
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
```


Collecting the tetrahedra: we keep those whose orthocentre lies in the box, and certify each of them. With ``h = \min(2s + \delta, L/2)``, all lattice points that can be in conflict are present if along each axis ``c_a - h > (-m - 1)\Delta q`` and ``c_a + h < (N + m)\Delta q``.

```julia
#| id: periodic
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
```

Without periodicity, we triangulate the lattice points in the box and keep all tetrahedra without a far vertex. There are no copies, so every tetrahedron is kept once, wherever its orthocentre is.

```julia
#| id: periodic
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
```


Neighbours
----------

To walk through the triangulation, for instance to find the faces of the power diagram around an edge, we need the neighbours of each tetrahedron. Without periodic copies, they come straight from the triangulation. In the periodic triangulation, the neighbour across a face may be a periodic copy of a tetrahedron, and it may come from another block, so we match the faces instead. We move each face by whole periods so that its lexicographically smallest vertex lies in the box, as we did for the tetrahedra, and pack its sorted vertices into a single 128-bit key; sorting the keys puts the two sides of each face next to each other. A face that is found once lies on the convex hull of a triangulation without periodic copies, and gets neighbour 0; so this also works for those, and for stored triangulations that lack the neighbours.

The key holds 12 bits per coordinate, offset by ``2N``: after the move, the coordinates lie within ``(-N, 2N)``, since a tetrahedron spans less than half a box.

```julia
#| id: periodic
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
```

Tests
-----

For the tests we need smooth periodic weights with a known bound on the gradient. We take ``w = 2t\Phi``, with ``\Phi`` a sum of a few random plane waves that fit in the box, scaled such that ``\nabla^2\Phi`` has unit variance. Points then start to be hidden around ``t = 1``. The gradient of ``\Phi`` is known analytically at the lattice points; we multiply the largest value by a safety factor to bound it in between.

```julia
#| file: test/periodic.jl
using Test
using Random
using LinearAlgebra: det, norm
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

"A smooth random potential on the lattice, and a bound on its gradient."
function random_potential(rng, box; modes = 40, m_max = 2, safety = 1.25)
    waves = map(1:modes) do _
        m = (0, 0, 0)
        while m == (0, 0, 0)
            m = Tuple(rand(rng, -m_max:m_max, 3))
        end
        k = 2π / box.L .* m
        (k, randn(rng) / sum(abs2, k), 2π * rand(rng))
    end
    σ = sqrt(sum((a * sum(abs2, k))^2 / 2 for (k, a, _) in waves))
    Φ(q) = sum(a * cos(sum(k .* q) + φ) for (k, a, φ) in waves) / σ
    ∇Φ(q) = reduce((x, y) -> x .+ y, (-a * sin(sum(k .* q) + φ)) .* k for (k, a, φ) in waves) ./ σ
    lattice = [(i, j, k) .* (box.L / box.N) for i in 0:box.N-1, j in 0:box.N-1, k in 0:box.N-1]
    return Φ.(lattice), safety * maximum(norm ∘ ∇Φ, lattice)
end

@testset "Periodic triangulations" begin
    <<test-periodic>>
end
```

The tetrahedra fill the box exactly once: their volumes add up to ``L^3``, and the alternating count of vertices, edges, triangles and tetrahedra is zero, the Euler characteristic of the three-torus. The result does not depend on the margin: with a full copy of the box on every side, we get the same tetrahedra. And the triangulation agrees with the definition of the power diagram: for each position on a grid, we find the lattice point with the smallest power distance by brute force, and that point may not be hidden.

```julia
#| id: test-periodic
function euler_characteristic(P)
    N = P.box.N
    # move a simplex so that its lexicographically smallest vertex lies in the box
    canonical(simplex) = let shift = N .* fld.(minimum(simplex), N)
        Tuple(sort([J .- shift for J in simplex]))
    end
    simplices = [Set{Any}() for _ in 1:3]
    for t in P.tetrahedra, i in 1:4
        push!(simplices[1], canonical([t[i]]))
        for j in i+1:4
            push!(simplices[2], canonical([t[i], t[j]]))
            for k in j+1:4
                push!(simplices[3], canonical([t[i], t[j], t[k]]))
            end
        end
    end
    return length(simplices[1]) - length(simplices[2]) + length(simplices[3]) - length(P.tetrahedra)
end

"The index of the lattice point with the smallest power distance to `x`."
function nearest_point(box, w, x)
    Δq, L = box.L / box.N, box.L
    distance(I) = sum(a -> (mod(x[a] - (I[a] - 1) * Δq + L / 2, L) - L / 2)^2, 1:3) - w[I]
    return argmin(distance, CartesianIndices(w))
end

@testset "Periodic" begin
    box = LatticeBox(8, 16.0)
    Φ, s = random_potential(Xoshiro(2), box)
    Δq = box.L / box.N
    volume(t) = det(hcat(collect.(map(J -> (J .- t[1]) .* Δq, t[2:4]))...)) / 6
    for time in (0.0, 0.5, 2.0)
        w = 2time .* Φ
        P = periodic_triangulation(box, w, time * s)
        @test sum(volume, P.tetrahedra) ≈ box.L^3
        @test euler_characteristic(P) == 0
        time == 0.0 && @test !any(P.hidden)
        time == 2.0 && @test any(P.hidden)
        full = periodic_triangulation(box, w, 0.0; margin = box.L)
        @test Set(Tuple(sort(collect(t))) for t in P.tetrahedra) ==
              Set(Tuple(sort(collect(t))) for t in full.tetrahedra)
        @test P.hidden == full.hidden
        # the neighbours are symmetric, and share a face up to a period
        @test all(t -> all(!=(0), P.neighbours[t]), eachindex(P.tetrahedra))
        @test all(eachindex(P.tetrahedra)) do t
            all(1:4) do k
                n = P.neighbours[t][k]
                face = Set(mod.(J, box.N) for J in RT.others(P.tetrahedra[t], k))
                t in P.neighbours[n] && issubset(face, Set(mod.(J, box.N) for J in P.tetrahedra[n]))
            end
        end
        # triangulating in blocks gives the same tetrahedra, also with blocks of unequal size
        for chunks in (2, 3)
            C = periodic_triangulation(box, w, time * s; chunks)
            @test length(C.tetrahedra) == length(P.tetrahedra)
            @test Set(Tuple(sort(collect(t))) for t in C.tetrahedra) ==
                  Set(Tuple(sort(collect(t))) for t in P.tetrahedra)
        end
        if time > 0
            grid = [(i, j, k) .* (Δq / 2) for i in 0:15, j in 0:15, k in 0:15]
            @test !any(x -> P.hidden[nearest_point(box, w, x)], grid)
        end
    end
end
```

Without periodicity, the tetrahedra are those of the periodic triangulation, except near the faces. In particular, every tetrahedron that the certification of the periodic triangulation would accept with a margin of zero is found, and the ones found that pass it are periodic tetrahedra.

```julia
#| id: test-periodic
@testset "Non-periodic" begin
    box = LatticeBox(16, 64.0)
    Φ, s₁ = random_potential(Xoshiro(3), box)
    N, Δq, L = box.N, box.L / box.N, box.L
    key(t) = Tuple(sort(collect(t)))
    for time in (0.0, 0.1, 0.3)
        w, s = 2time .* Φ, time * s₁
        P = periodic_triangulation(box, w, s)
        B = box_triangulation(box, w)
        @test !B.periodic && all(t -> all(J -> all(j -> 0 <= j < N, J), t), B.tetrahedra)
        @test B.neighbours == face_neighbours(B.tetrahedra, N)
        @test any(t -> any(==(0), t), B.neighbours)
        passes(T, t) = let c = power_vertex(T, t)
            h = min(2s + minimum(J -> norm(c .- J .* Δq), t), L / 2)
            all(a -> c[a] - h > -Δq && c[a] + h < N * Δq, 1:3)
        end
        periodic_set = Set(key(t) for t in P.tetrahedra)
        box_set = Set(key(t) for t in B.tetrahedra)
        @test count(t -> passes(P, t), P.tetrahedra) > 0
        @test all(key(t) in box_set for t in P.tetrahedra if passes(P, t))
        @test all(key(t) in periodic_set for t in B.tetrahedra if passes(B, t))
    end
end
```

Weights that do not match the lattice are an error.

```julia
#| id: test-periodic
@testset "Size of the weights" begin
    @test_throws DimensionMismatch periodic_triangulation(LatticeBox(8, 16.0), zeros(4, 4, 4), 0.0)
    @test_throws DimensionMismatch box_triangulation(LatticeBox(8, 16.0), zeros(16, 16, 16))
end
```
