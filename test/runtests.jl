# ~/~ begin <<docs/src/index.md#test/runtests.jl>>[init]
using Test

@testset "RegularTriangulations" begin
    include("predicates.jl")
    include("triangulation.jl")
    include("periodic.jl")
    include("navigation.jl")
    include("voronoi.jl")
    include("tutorial.jl")
end
# ~/~ end
