Navigation
==========

A triangulation is more than a list of tetrahedra. Most applications need to go from one tetrahedron to the next: across a face, around an edge, or around a vertex. In the power diagram, these are the two ends of an edge, the corners of a face, and the corners of a cell. In this chapter we make the steps, for a `Triangulation` of any set of points and for a `PeriodicTriangulation` of a lattice, with the same functions.

```julia
#| id: navigation
<<navigation-cells>>
<<navigation-edges>>
<<navigation-triangles>>
<<navigation-vertices>>
```

Cells
-----

The current position is a `Cell`: a tetrahedron with its number and its vertices. In a periodic triangulation, the neighbour of a tetrahedron may be a periodic copy of the one that is stored, so a cell also has a *shift*, the number of periods by which it is moved from the stored tetrahedron. The vertices of the cell include the shift. So as long as we step from cell to cell, all vertices are in the same frame, and we can compute with them without thinking about the periodicity. For a general triangulation the shift is always zero.

The vertices of a cell are point numbers in a `Triangulation`, and unwrapped lattice indices in a `PeriodicTriangulation`. A cell is a small immutable value, so making one does not allocate memory.

A `Triangulation` lies inside a large tetrahedron with four far vertices, and we do not hide the cells that have a far vertex. That way, there is always a next cell when we walk around an edge or a vertex. The function `is_far` recognises them. The triangulation of a lattice without periodic copies, from `box_triangulation`, no longer has these cells. There, the step across a face on the convex hull gives `nothing`.

```julia
#| id: navigation-cells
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
```

Across a face
-------------

The neighbour across the face opposite vertex ``k`` is stored in the triangulation. In the periodic case, we still need to find the copy that shares the face: we look for a shift by whole periods that puts all three vertices of the face among the vertices of the neighbour.

```julia
#| id: navigation-cells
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
```

Two copies of an edge or triangle that differ by whole periods are the same element of a periodic triangulation. To compare them, or to use them as a key, we need a standard copy: the one with its lexicographically smallest vertex in the box.

```julia
#| id: navigation-cells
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
```

Around an edge
--------------

The tetrahedra around an edge ``ab`` form a ring, and their orthocentres are the corners of a face of the power diagram, in order. To walk around the ring, we start from a cell ``\{a, b, x, y\}`` and step across the face ``aby``, opposite ``x``. This gives a cell ``\{a, b, y, z\}``. Now ``y`` is the vertex behind us, so we step across the face opposite ``y``, and so on, until we are back at the first cell. The walk needs only the neighbours, no table of edges.

In a triangulation without periodic copies, the walk may run into the convex hull. Then the ring is *open*: we go back to the start and walk the other way, so that we have all cells from one end to the other.

The function `walk_ring!` can also end the walk early, when it meets a cell that comes before the first one. We use that below.

```julia
#| id: navigation-edges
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
```

To go through all edges of the triangulation, we go through all cells and their six edges. Then we meet every edge as many times as there are cells around it. We could remember the edges that we have seen, but for a large triangulation that takes a lot of memory. Instead, we let the cell with the lowest number own the edge. We start to walk around the edge from every cell, and give up as soon as we meet a cell with a lower number. On average such a walk ends after a few steps. When a cell meets another copy of itself, the edge with the lowest number within the cell wins; this only happens when a cell spans the whole box.

Often only some of the edges matter. The function `select` decides that from the two vertices, before the walk, which saves most of the work.

```julia
#| id: navigation-edges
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
```

Triangles
---------

A triangle has at most two cells, one on either side. Its dual is the edge of the power diagram between their orthocentres. Again, the cell with the lowest number owns the triangle.

```julia
#| id: navigation-triangles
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
```

Around a vertex
---------------

The orthocentres of the cells around a vertex are the corners of its power cell. To find these cells we need one to start from, so we make a `VertexIndex`, which stores the number of one tetrahedron for every vertex: 4 bytes per point. All other cells around the vertex follow by stepping across the faces that contain it. A hidden point has no cells.

The index also gives a start for the walk around an edge of which we only know the two vertices.

```julia
#| id: navigation-vertices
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
```

Tests
-----

```julia
#| file: test/navigation.jl
using Test
using Random
using LinearAlgebra: norm, dot
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

<<test-navigation-setup>>

@testset "Navigation" begin
    <<test-navigation>>
end
```

We check everything against lists that we make by brute force from the tetrahedra: for every edge and every vertex, which tetrahedra contain it.

```julia
#| id: test-navigation-setup
"The numbers of the cells around each edge, triangle and vertex, by brute force."
function incidence(T)
    edges, triangles, vertices = Dict(), Dict(), Dict()
    standard(simplex) = RT.canonical(T, Tuple(sort(collect(simplex))))[1]
    for c in cells(T)
        v = c.vertices
        for i in 1:4
            push!(get!(vertices, standard((v[i],))[1], Int[]), c.index)
            push!(get!(triangles, standard(RT.others(v, i)), Int[]), c.index)
            for j in i+1:4
                push!(get!(edges, standard((v[i], v[j])), Int[]), c.index)
            end
        end
    end
    real((simplex, _)) = !any(v -> is_far(T, v), simplex)
    return filter(real, edges), filter(real, triangles), filter(((v, _),) -> !is_far(T, v), vertices)
end

"Do two cells share a face?"
share_face(c, d) = length(intersect(c.vertices, d.vertices)) == 3

"Check the rings, triangles and stars of a triangulation. `complete`: no convex hull."
function check_navigation(T; complete)
    edges, triangles, vertices = incidence(T)
    standard(simplex) = RT.canonical(T, Tuple(sort(collect(simplex))))[1]

    n_open = 0
    rings = Dict()
    foreach_edge(T) do a, b, ring, closed
        append!(get!(rings, standard((a, b)), Int[]), (c.index for c in ring))
        n_open += !closed
        @test all(c -> a in c.vertices && b in c.vertices, ring)
        @test all(i -> share_face(ring[i], ring[i + 1]), 1:length(ring)-1)
        closed && @test share_face(ring[end], ring[1])
    end
    @test keys(rings) == keys(edges)
    @test all(sort(rings[e]) == sort(edges[e]) for e in keys(edges))
    @test complete ? n_open == 0 : n_open > 0

    sides = Dict()
    foreach_triangle(T) do triangle, c, d
        key = standard(triangle)
        @test !haskey(sides, key)
        sides[key] = d === nothing ? [c.index] : [c.index, d.index]
        d === nothing || @test issubset(triangle, c.vertices) && issubset(triangle, d.vertices)
    end
    @test keys(sides) == keys(triangles)
    @test all(sort(sides[t]) == sort(triangles[t]) for t in keys(triangles))
    complete && @test all(s -> length(s) == 2, values(sides))

    index = VertexIndex(T)
    for (v, expected) in vertices
        around = cells_around(T, index, v)
        @test all(c -> v in c.vertices, around)
        # at a dent in the convex hull some cells can be missed
        @test complete ? sort([c.index for c in around]) == sort(expected) : issubset([c.index for c in around], expected)
    end
    return index
end
```

A set of random points, with the cells outside the hull; and periodic lattices with the potential of the [Periodic triangulations](@ref) chapter. Without weights, the lattice is degenerate, and at ``t = 2`` many points are hidden. For the lattice without periodic copies, the interior edges have closed rings and the others are open.

```julia
#| id: test-navigation
@testset "Random points" begin
    rng = Xoshiro(4)
    points = [Tuple(rand(rng, 3)) for _ in 1:300]
    T = triangulate(points, 0.02 .* rand(rng, 300))
    index = check_navigation(T; complete = true)
    @test any(T.hidden[1:300])
    @test all(v -> isempty(cells_around(T, index, v)) == T.hidden[v], 1:300)
    # the neighbours of a vertex, and the ring of an edge from its vertices
    v = findfirst(!, T.hidden)
    for w in vertex_neighbours(T, index, v)
        @test v in vertex_neighbours(T, index, w)
        ring, closed = edge_ring(T, index, v, w)
        @test closed && all(c -> v in c.vertices && w in c.vertices, ring)
    end
    @test count(c -> !is_far(T, c), cells(T)) == length(tetrahedra(T))
    hidden = findfirst(T.hidden)
    @test edge_ring(T, index, v, hidden) == (RT.Cell{Int}[], false)
end

@testset "Lattices" begin
    box = LatticeBox(6, 12.0)
    x = (0:5) ./ 6
    Φ = [cospi(2x + 0.3) + cospi(2y + 4z) + cospi(2x - 2y + 0.7) for x in x, y in x, z in x]
    for w in (zeros(6, 6, 6), 2.0 .* Φ, 12.0 .* Φ)
        P = periodic_triangulation(box, w, 0.0; margin = box.L / 2 + 4)
        index = check_navigation(P; complete = true)
        @test all(I -> isempty(cells_around(P, index, Tuple(I) .- 1)) == P.hidden[I], CartesianIndices(w))
        check_navigation(box_triangulation(box, w); complete = false)
        # the cells around a copy of a vertex are copies of the cells
        v = Tuple(findfirst(!, P.hidden)) .- 1
        period = (6, -12, 0)
        moved = Set(map(J -> J .+ period, c.vertices) for c in cells_around(P, index, v))
        @test moved == Set(c.vertices for c in cells_around(P, index, v .+ period))
        # a cell with shift n lies n periods from the stored one
        for c in cells_around(P, index, v .+ period)
            @test c.vertices == map(J -> J .+ 6 .* c.shift, cell(P, c.index).vertices)
        end
    end
    @test count(P -> any(P.hidden), (periodic_triangulation(box, 12.0 .* Φ, 0.0; margin = 10.0),)) == 1
end
```

The geometry: the orthocentres around an edge lie in a plane perpendicular to it, and form a convex polygon. This also tests that the frame of the cells is consistent, since a wrong period would move a corner by the size of the box.

```julia
#| id: test-navigation
@testset "Faces of the power diagram" begin
    box = LatticeBox(8, 16.0)
    x = (0:7) ./ 8
    w = [6 * (cospi(2x + 0.3) + cospi(2y + 0.1) + cospi(2x - 2z + 0.7)) for x in x, y in x, z in x]
    P = periodic_triangulation(box, w, 0.0; margin = box.L / 2 + 4)
    cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
    n_edges = 0
    foreach_edge(P; select = (a, b) -> norm(b .- a) > 1.5) do a, b, ring, closed
        n_edges += 1
        @test closed
        normal = (b .- a) ./ norm(b .- a)
        polygon = [power_vertex(P, c) for c in ring]
        @test all(p -> abs(dot(p .- polygon[1], normal)) < 1e-8, polygon)
        n = length(polygon)
        corners = [dot(cross(polygon[mod1(i + 1, n)] .- polygon[i], polygon[mod1(i + 2, n)] .- polygon[mod1(i + 1, n)]), normal) for i in 1:n]
        @test all(>(-1e-8), corners) || all(<(1e-8), corners)
    end
    @test n_edges > 0
end
```

Going through the edges does not allocate memory for every edge.

```julia
#| id: test-navigation
@testset "Allocations" begin
    x = (0:7) ./ 8
    P = periodic_triangulation(LatticeBox(8, 16.0), [cospi(2x) for x in x, y in x, z in x], 0.0; margin = 12.0)
    function total(P)
        n = Ref(0)
        foreach_edge((a, b, ring, closed) -> (n[] += length(ring)), P)
        foreach_triangle((triangle, c, d) -> (n[] += 1), P)
        return n[]
    end
    @test total(P) == 8 * length(P.tetrahedra)   # six edges per cell, and two triangles
    @test @allocated(total(P)) < 20_000
end
```
