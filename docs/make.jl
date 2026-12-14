using Documenter, SuperLU

DocMeta.setdocmeta!(SuperLU, :DocTestSetup, :(using SuperLU, SparseArrays, LinearAlgebra); recursive=true)

makedocs(;
    modules=[SuperLU],
    doctest=true,
    sitename="SuperLU.jl",
    format=Documenter.HTML(prettyurls=!("local" in ARGS)),
    authors="Kyungmin Lee",
    checkdocs=:all,
    pages=[
        "Home" => "index.md",
        "API" => "api.md",
    ],
)

if !("local" in ARGS)
    deploydocs(;
        repo="github.com/kyungminlee/SuperLU.jl.git",
        devbranch="main",
    )
end
