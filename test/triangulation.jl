# ~/~ begin <<docs/src/triangulation.md#test/triangulation.jl>>[init]
using Test
using Random
using LinearAlgebra: det
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

@testset "Triangulation" begin
    # ~/~ begin <<docs/src/triangulation.md#test-triangulation>>[init]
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
    # ~/~ end
    # ~/~ begin <<docs/src/triangulation.md#test-triangulation>>[1]
    @testset "Degenerate lattice" begin
        points = [(Float64(i), Float64(j), Float64(k)) for k in 0:3 for j in 0:3 for i in 0:3]
        T = triangulate(points, zeros(length(points)))
        @test isempty(validate(T))
        @test !any(T.hidden[1:64])
        volume(t) = det(hcat(collect.(map(v -> RT.point(T, v) .- RT.point(T, t[1]), t[2:4]))...)) / 6
        @test sum(volume, tetrahedra(T)) ≈ 27
    end
    # ~/~ end
end
# ~/~ end
