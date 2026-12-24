# ~/~ begin <<docs/src/navigation.md#test/navigation.jl>>[init]
using Test
using Random
using LinearAlgebra: norm, dot
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

# ~/~ begin <<docs/src/navigation.md#test-navigation-setup>>[init]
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
# ~/~ end

@testset "Navigation" begin
    # ~/~ begin <<docs/src/navigation.md#test-navigation>>[init]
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
    # ~/~ end
    # ~/~ begin <<docs/src/navigation.md#test-navigation>>[1]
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
    # ~/~ end
    # ~/~ begin <<docs/src/navigation.md#test-navigation>>[2]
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
    # ~/~ end
end
# ~/~ end
