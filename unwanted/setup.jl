using Pkg
Pkg.activate(".")
Pkg.instantiate()
Pkg.add([
    "Gtk",
    "BioSequences",
    "CairoMakie",
    "Cairo",
    "StatsBase",
    "Distributions",
    "Observables"
])
Pkg.precompile()
println("Dependencies installed successfully!")
