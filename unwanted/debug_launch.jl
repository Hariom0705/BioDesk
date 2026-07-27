println("Loading MiniFastQC source...")
try
    # We include the file which defines 'module MiniFastQC'
    include("src/MiniFastQC.jl")
    println("Source included.")
    
    # Bring the module into scope. 
    # Since we included it in Main, it is Main.MiniFastQC
    using .MiniFastQC
    println("Used .MiniFastQC")
    
    using Gtk
    
    if isdefined(MiniFastQC, :run_app)
        println("run_app found.")
    else
        println("ERROR: run_app NOT found in MiniFastQC.")
        exit(1)
    end

    println("Starting GUI...")
    global win = run_app()
    println("GUI started. Window object: ", win)

    if !isinteractive()
        println("Entering wait loop...")
        c = Condition()
        signal_connect(win, "destroy") do widget
            println("Window destroyed.")
            notify(c)
        end
        wait(c)
        println("Exiting.")
    end

catch e
    println("CRITICAL ERROR:")
    showerror(stdout, e, catch_backtrace())
    println()
end
