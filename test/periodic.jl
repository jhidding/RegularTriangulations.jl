# ~/~ begin <<docs/src/periodic.md#test/periodic.jl>>[init]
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
    # ~/~ begin <<docs/src/periodic.md#test-periodic>>[init]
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
    # ~/~ end
    # ~/~ begin <<docs/src/periodic.md#test-periodic>>[1]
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
    # ~/~ end
    # ~/~ begin <<docs/src/periodic.md#test-periodic>>[2]
    @testset "Size of the weights" begin
        @test_throws DimensionMismatch periodic_triangulation(LatticeBox(8, 16.0), zeros(4, 4, 4), 0.0)
        @test_throws DimensionMismatch box_triangulation(LatticeBox(8, 16.0), zeros(16, 16, 16))
    end
    # ~/~ end
end
# ~/~ end
