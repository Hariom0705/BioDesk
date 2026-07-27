using Pkg
Pkg.activate(".")
include("app_stipple.jl")

println("Starting Biodesk Pro Web Server on port 8000...")
println("Open your browser at http://localhost:8000")

# Start the server
# Stipple.up() is usually exported or available via Genie
import Genie
Genie.up(8000, async=false)
