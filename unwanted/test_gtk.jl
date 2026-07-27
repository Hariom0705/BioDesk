using Gtk
println("Creating window...")
win = GtkWindow("Test Window", 200, 200)
println("Window created.")
showall(win)

if !isinteractive()
    println("Waiting for close...")
    c = Condition()
    signal_connect(win, "destroy") do widget
        notify(c)
    end
    wait(c)
    println("Closed.")
end
