# ~/~ begin <<docs/src/voronoi.md#test/voronoi.jl>>[init]
using Test
using Random
using LinearAlgebra: dot
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

@testset "Voronoi cells" begin
    # ~/~ begin <<docs/src/voronoi.md#test-voronoi>>[init]
    @testset "Cubes" begin
        turn((x, y, z)) = (cos(0.3) * x - sin(0.3) * y, sin(0.3) * x + cos(0.3) * y, z)
        tilt((x, y, z)) = (x, cos(0.3) * y - sin(0.3) * z, sin(0.3) * y + cos(0.3) * z)
        lattice = [(0.1i, 0.1j, 0.1k) for i in 0:5, j in 0:5, k in 0:5]
        inside = [all(1 .<= Tuple(I) .- 1 .<= 4) for I in CartesianIndices(lattice)]
        for points in (vec(lattice), vec(tilt.(turn.(lattice))))
            T = triangulate(points)
            volumes = reshape(cell_volumes(T), size(lattice))
            @test all(v -> isapprox(v, 1e-3; rtol = 1e-8), volumes[inside])
            @test all(==(Inf), volumes[.!inside])
        end
    end
    # ~/~ end
    # ~/~ begin <<docs/src/voronoi.md#test-voronoi>>[1]
    @testset "Periodic lattices" begin
        N, L = 6, 12.0
        x = (0:N-1) ./ N
        Φ = [cospi(2x + 0.3) + cospi(2y + 4z) + cospi(2x - 2y + 0.7) for x in x, y in x, z in x]
        for w in (zeros(N, N, N), 2.0 .* Φ, 12.0 .* Φ)
            P = periodic_triangulation(LatticeBox(N, L), w, 0.0; margin = L / 2 + 4)
            volumes = cell_volumes(P)
            @test sum(volumes) ≈ L^3
            @test all(>=(-1e-9), volumes)
            @test all(iszero, volumes[P.hidden])
            index = VertexIndex(P)
            for I in CartesianIndices(w)
                c = power_cell(P, index, Tuple(I) .- 1 .+ (N, 0, -2N))
                @test c.bounded
                @test cell_volume(c) ≈ volumes[I] atol = 1e-8
            end
        end
    end
    # ~/~ end
    # ~/~ begin <<docs/src/voronoi.md#test-voronoi>>[2]
    @testset "Random points" begin
        rng = Xoshiro(5)
        n = 200
        points = [Tuple(rand(rng, 3)) for _ in 1:n]
        for weights in (zeros(n), 0.02 .* rand(rng, n))
            T = iszero(weights) ? triangulate(points) : triangulate(points, weights)
            index = VertexIndex(T)
            volumes = cell_volumes(T)
            power(x, v) = sum(abs2, x .- points[v]) - weights[v]
            @test 0 < count(isfinite, volumes) < n
            @test iszero.(volumes) == T.hidden[1:n]
            for v in 1:n
                c = power_cell(T, index, v)
                @test c.site == points[v]
                @test Set(c.neighbours) == Set(vertex_neighbours(T, index, v))
                @test isfinite(volumes[v]) == c.bounded
                c.bounded || continue
                @test cell_volume(c) ≈ volumes[v]
                for (w, face) in zip(c.neighbours, c.faces)
                    @test dot(RT.area_vector(face), points[w] .- points[v]) >= 0
                    @test all(face) do x
                        p = power(x, v)
                        isapprox(p, power(x, w); atol = 1e-8) && all(u -> power(x, u) > p - 1e-8, 1:n)
                    end
                end
            end
            # cells that lie within the unit cube, against random positions
            inside = [isfinite(volumes[v]) && !T.hidden[v] &&
                      all(face -> all(x -> all(0 .<= x .<= 1), face), power_cell(T, index, v).faces) for v in 1:n]
            m = 200_000
            hits = zeros(Int, n)
            for _ in 1:m
                x = Tuple(rand(rng, 3))
                hits[argmin(v -> power(x, v), 1:n)] += 1
            end
            @test count(inside) > 20
            @test all(v -> abs(hits[v] / m - volumes[v]) < 5 * sqrt(volumes[v] / m) + 1e-5, findall(inside))
        end
    end
    # ~/~ end
    # ~/~ begin <<docs/src/voronoi.md#test-voronoi>>[3]
    @testset "Few points, and allocations" begin
        a, b = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)
        @test cell_volumes(triangulate([a])) == [Inf]
        @test cell_volumes(triangulate([a, b])) == [Inf, Inf]
        @test cell_volumes(triangulate([a, a, b])) == [0.0, Inf, Inf]
        rng = Xoshiro(6)
        T = triangulate([Tuple(rand(rng, 3)) for _ in 1:2000])
        cell_volumes(T)
        @test @allocated(cell_volumes(T)) < 400_000
    end
    # ~/~ end
end
# ~/~ end
