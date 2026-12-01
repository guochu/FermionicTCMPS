using FermionicTCMPS
using Documenter

makedocs(;
    modules = [FermionicTCMPS],
    sitename = "FermionicTCMPS",
    authors = "Guo Chu",
    checkdocs = :none,   # the modules document many internal helpers; the
                         # manual covers the public API explicitly
    pages = [
        "Home" => "index.md",
        "Thermo-field route" => "thermofield.md",
        "Density-matrix route" => "densitymatrix.md",
        "Sign conventions" => "conventions.md",
        "Correctness gates" => "gates.md",
        "API" => "api.md",
    ],
)

# No CI deployment configured: build locally with
#   julia --project=docs docs/make.jl
# and serve docs/build/index.html.
