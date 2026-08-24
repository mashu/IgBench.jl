using Documenter
using IgBench

DocMeta.setdocmeta!(IgBench, :DocTestSetup, :(using IgBench); recursive = true)

makedocs(;
    modules = [IgBench],
    authors = "Mateusz Kaduk",
    sitename = "IgBench.jl",
    repo = Remotes.GitHub("mashu", "IgBench.jl"),
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://mashu.github.io/IgBench.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Extending" => "extending.md",
        "API" => "api.md",
    ],
    checkdocs = :exports,
    warnonly = [:missing_docs, :cross_references],
)

function copy_viewer!()
    dist = normpath(joinpath(@__DIR__, "..", "web", "dist"))
    dst = joinpath(@__DIR__, "build", "viewer")
    if !isdir(dist)
        @info "Skipping WASM viewer (web/dist missing). Build with: cd web && npm ci && npm run build"
        return
    end
    isdir(dst) && rm(dst; recursive=true)
    cp(dist, dst)
    @info "Copied WASM viewer → docs/build/viewer"
end

copy_viewer!()

deploydocs(;
    repo = "github.com/mashu/IgBench.jl",
    devbranch = "main",
    push_preview = true,
)
