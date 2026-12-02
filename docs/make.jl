# Build the documentation locally with
#
#     julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # first time only
#     julia --project=docs docs/make.jl
#
# and open docs/build/index.html in a browser.

using Documenter
using CEF

# Make `using CEF` implicit in every jldoctest block of the docstrings.
DocMeta.setdocmeta!(CEF, :DocTestSetup, :(using CEF, LinearAlgebra); recursive=true)

makedocs(
    sitename = "CEF.jl",
    authors  = "J. A. Hernández",
    modules  = [CEF],
    format   = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        mathengine = Documenter.MathJax3(),
    ),
    pages = [
        "Home" => "index.md",
        "CEF excitons (RPA)" => "excitons.md",
        "Library" => [
            "Public API" => "lib/public.md",
            "Internals"  => "lib/internals.md",
        ],
    ],
    # Warn (instead of erroring) about exported names whose docstrings are not
    # included in any page. Tighten to `checkdocs = :exports` + `warnonly = false`
    # once every export is documented.
    checkdocs = :exports,
    warnonly  = [:missing_docs],
)

# Deploys to the gh-pages branch when run from GitHub Actions; no-op locally.
deploydocs(
    repo      = "github.com/abehersan/CEF.jl.git",
    devbranch = "dev",
    push_preview = true,
)
