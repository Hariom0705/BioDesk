using Pkg
Pkg.add("Clustering")
try
    using Clustering
    println("Clustering installed and loaded successfully.")
catch e
    println("Error loading Clustering: $e")
    exit(1)
end
