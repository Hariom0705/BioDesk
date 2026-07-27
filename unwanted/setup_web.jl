using Pkg
Pkg.activate(".")
try
    Pkg.add("GenieFramework")
    Pkg.precompile()
    println("GenieFramework installed successfully.")
catch e
    println("Error installing GenieFramework:")
    showerror(stdout, e, catch_backtrace())
    exit(1)
end
