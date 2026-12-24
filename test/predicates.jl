# ~/~ begin <<docs/src/predicates.md#test/predicates.jl>>[init]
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
# ~/~ end
