module MiniFastQC

using Gtk
using BioSequences
using StatsBase
using Distributions
using Observables

# Conditional loading
const PLOTTING_AVAILABLE = Ref(false)
try
    using CairoMakie
    CairoMakie.activate!(type="png")
    PLOTTING_AVAILABLE[] = true
catch e
    println("Warning: CairoMakie failed to load in module.")
end

include("../../src/core.jl")
include("../../src/plots.jl")
include("gui.jl")

export run_app

end # module
