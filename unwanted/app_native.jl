
using Gtk
# Include the package logic
include(joinpath(@__DIR__, "src", "MiniFastQC.jl"))
using .MiniFastQC

# Run the app
println("Starting Native GUI...")
win = run_app()

# Keep alive if not interactive
if !isinteractive()
    c = Condition()
    signal_connect(win, "destroy") do widget
        notify(c)
    end
    wait(c)
end
