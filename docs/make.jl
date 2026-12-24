using Documenter, DocumenterCitations

bib = CitationBibliography(joinpath(@__DIR__, "refs.bib"); style = :authoryear)

makedocs(
    sitename = "RegularTriangulations.jl",
    remotes = nothing,
    format = Documenter.HTML(assets = ["assets/citations.css"]),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "Predicates" => "predicates.md",
        "Triangulation" => "triangulation.md",
        "Periodic triangulations" => "periodic.md",
        "Navigation" => "navigation.md",
        "Voronoi cells" => "voronoi.md",
        "Example" => "example.md",
        "References" => "references.md",
    ],
    plugins = [bib],
)
