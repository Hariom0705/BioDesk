using Pkg
Pkg.activate(".")
Pkg.add([
    "Dash", 
    "DashHtmlComponents", 
    "DashCoreComponents"
])
Pkg.precompile()
