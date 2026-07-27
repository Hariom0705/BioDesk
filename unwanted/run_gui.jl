println("Loading MiniFastQC source...")

# Include at top level
include(joinpath(@__DIR__, "src", "MiniFastQC.jl"))

# Explicitly use Main.MiniFastQC
using .MiniFastQC
using Gtk

println("Modules loaded. Checking run_app...")

if !isdefined(Main.MiniFastQC, :run_app)
    println("ERROR: run_app is not defined in Main.MiniFastQC module.")
    # Debug what is defined
    println("Names in MiniFastQC: ", names(Main.MiniFastQC))
    exit(1)
end

println("Starting application...")
win = run_app()
println("Window created.")

if !isinteractive()
    c = Condition()
    signal_connect(win, "destroy") do widget
        println("Window closed. Exiting...")
        notify(c)
    end
    println("Waiting for window to close...")
    try
        wait(c)
    catch e
        if e isa InterruptException
            println("Interrupted.")
        else
            rethrow(e)
        end
    end
end
