using CairoMakie
using Statistics
using StatsBase

include("../src/core.jl")
include("../src/plots.jl")

println("Running Automated Demo...")

# 1. Mock Data
seq = repeat("ATGC", 100) * repeat("G", 50) # 450 bp
println("Input Sequence Length: $(length(seq))")

# 2. Analyze
res, clean = analyze_dna(seq)
println("GC Content: $(res["GC"])%")

# 3. Simulate
println("Simulating 500 reads...")
reads, quals = generate_reads(seq, 500, 100)

# 4. Plots
out_dir = joinpath("output", "demo_run")
mkpath(out_dir)

println("Saving plots to $out_dir...")
p1 = plot_read_quality(quals, 100)
save(joinpath(out_dir, "quality.png"), p1)

p2 = plot_gc_content(reads)
save(joinpath(out_dir, "gc_content.png"), p2)

p3 = plot_read_lengths(reads)
save(joinpath(out_dir, "read_lengths.png"), p3)

println("Success!")
try
    run(`explorer $(replace(out_dir, "/" => "\\"))`)
catch
end
