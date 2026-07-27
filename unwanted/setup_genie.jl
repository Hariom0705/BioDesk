using Pkg
Pkg.activate(".")
Pkg.add([
    "Genie",
    "GenieFramework", # Includes Stipple, StippleUI, etc.
    "Integers" # Creating a project might need this but usually implicit
])
# We already have BioSequences, CairoMakie, StatsBase, Distributions
Pkg.precompile()
