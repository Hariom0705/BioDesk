println("Testing Gtk + CairoMakie compatibility...")
using Gtk
using CairoMakie
println("Modules loaded.")

win = GtkWindow("Compat Test", 200, 200)
println("Window created.")
try
    showall(win)
    println("Window shown.")
catch e
    println("Error showing window: ", e)
end

if !isinteractive()
    c = Condition()
    signal_connect(win, "destroy") do widget
        println("Destroyed.")
        notify(c)
    end
    println("Waiting...")
    wait(c)
    println("Done.")
end
