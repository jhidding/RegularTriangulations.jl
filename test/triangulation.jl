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
    # ~/~ begin <<docs/src/triangulation.md#test-triangulation>>[2]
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
    # ~/~ end
    # ~/~ begin <<docs/src/triangulation.md#test-triangulation>>[3]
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
    # ~/~ end
end
# ~/~ end
