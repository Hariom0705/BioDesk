using CairoMakie
using StatsBase

"""
    plot_read_quality(quals::Vector{Vector{Int}}, read_len::Int)

Returns a Figure showing Mean Quality Score per Base position.
"""
function plot_read_quality(quals::Vector{Vector{Int}}, read_len::Int)
    fig = Figure(size = (600, 400))
    ax = Axis(fig[1, 1], title = "Mean Quality Score per Base", 
              xlabel = "Position in Read (bp)", ylabel = "Phred Score (Q)")
    
    n = length(quals)
    if n == 0
        return fig
    end
    
    # Calculate mean per position
    means = zeros(Float64, read_len)
    
    for p in 1:read_len
        sum_q = 0
        count = 0
        for i in 1:length(quals)
            if p <= length(quals[i])
                sum_q += quals[i][p]
                count += 1
            end
        end
        means[p] = count > 0 ? sum_q / count : 0.0
    end
    
    lines!(ax, 1:read_len, means, color = :blue, linewidth=2)
    # Add a "good quality" threshold line
    hlines!(ax, [20, 28], color = [:red, :green], linestyle = :dash, linewidth=1)
    
    ylims!(ax, 0, 42)
    
    return fig
end

"""
    plot_gc_content(reads::Vector{String})

Returns a Figure showing GC content distribution across all reads.
"""
function plot_gc_content(reads::Vector{String})
    fig = Figure(size = (600, 400))
    ax = Axis(fig[1, 1], title = "GC Content Distribution", 
              xlabel = "GC Content (%)", ylabel = "Count")
    
    if isempty(reads)
        return fig
    end
    
    gc_percents = Float64[]
    for r in reads
        c_g = count(c -> c == 'G' || c == 'g', r)
        c_c = count(c -> c == 'C' || c == 'c', r)
        len = length(r)
        if len > 0
            push!(gc_percents, (c_g + c_c) / len * 100.0)
        end
    end
    
    hist!(ax, gc_percents, bins = 20, color = :cornflowerblue, strokewidth = 1, strokecolor = :black)
    
    return fig
end

"""
    plot_read_lengths(reads::Vector{String})

Returns a Figure showing Read Length Distribution.
"""
function plot_read_lengths(reads::Vector{String})
    fig = Figure(size = (600, 400))
    ax = Axis(fig[1, 1], title = "Read Length Distribution", 
              xlabel = "Length (bp)", ylabel = "Count")
    
    if isempty(reads)
        return fig
    end
    
    lengths = length.(reads)
    
    # Using bar plot if few discrete lengths, or hist if many
    # Usually in this simulation they are fixed, but let's see
    
    hist!(ax, lengths, bins = 10, color = :orange, strokewidth = 1, strokecolor = :black)
    
    return fig
end

"""
    plot_nucleotide_composition(results::Dict)

Creates a bar chart of A, T, G, C counts.
"""
function plot_nucleotide_composition(results::Dict)
    # Extract data
    bases = ["A", "T", "G", "C"]
    counts = [results["A"], results["T"], results["G"], results["C"]]
    
    fig = Figure(size = (600, 400))
    ax = Axis(fig[1, 1], title = "Nucleotide Composition", xlabel = "Base", ylabel = "Count")
    
    barplot!(ax, 1:4, counts, color = [:blue, :orange, :green, :red], strokewidth=1)
    ax.xticks = (1:4, bases)
    
    return fig
end

"""
    plot_gc_skew(x::Vector, y::Vector)

Plots GC Skew as a line graph.
"""
function plot_gc_skew(x::Vector, y::Vector)
    fig = Figure(size = (800, 300))
    ax = Axis(fig[1, 1], title = "GC Skew Plot", xlabel = "Position (bp)", ylabel = "GC Skew")
    
    lines!(ax, x, y, color = :purple, linewidth=2)
    # Add zero line
    hlines!(ax, [0.0], color = :black, linestyle = :dash, linewidth=1)
    
    return fig
end

"""
    plot_drug_comparison(names::Vector, ic50s::Vector, tis::Vector)

Plots two bar charts compared: IC50 and TI for top drugs.
Wraps (splits) long names for better X-axis display.
"""
function plot_drug_comparison(names::Vector, ic50s::Vector, tis::Vector)
    fig = Figure(resolution = (800, 500))
    
    # Wrap Names: Split by first space/hyphen if long
    wrapped_names = String[]
    for n in names
         # If longer than 10 chars, split at first space/hyphen
         if length(n) > 10
             # Simple split at space
             parts = split(n, " ")
             if length(parts) > 1
                 # Join first part with newline and rest
                 push!(wrapped_names, parts[1] * "\n" * join(parts[2:end], " "))
             else
                 # Try splitting at -?
                 parts_h = split(n, "-")
                 if length(parts_h) > 1
                      push!(wrapped_names, parts_h[1] * "-\n" * join(parts_h[2:end], "-"))
                 else
                      push!(wrapped_names, n)
                 end
             end
         else
             push!(wrapped_names, n)
         end
    end
    
    # Top Axis: IC50 (Lower is better usually, but just plotting values)
    ax1 = Axis(fig[1, 1], title="Inhibitory Concentration (IC50) [nM]", ylabel="nM", xticks=(1:length(names), wrapped_names))
    barplot!(ax1, 1:length(names), ic50s, color=:salmon, strokewidth=1)
    
    # Bottom Axis: Therapeutic Index (Higher is better)
    ax2 = Axis(fig[2, 1], title="Therapeutic Index", ylabel="Ratio", xticks=(1:length(names), wrapped_names))
    barplot!(ax2, 1:length(names), tis, color=:lightgreen, strokewidth=1)
    
    return fig
end

"""
    plot_gc_vs_at(reads::Vector{String})

Plots a bar chart comparing mean GC content vs AT content across all reads.
"""
function plot_gc_vs_at(reads::Vector{String})
    total_gc = 0
    total_at = 0
    total_bases = 0
    
    for r in reads
        for b in r
            if b == 'G' || b == 'C' || b == 'g' || b == 'c'
                total_gc += 1
            elseif b == 'A' || b == 'T' || b == 'a' || b == 't'
                total_at += 1
            end
            total_bases += 1
        end
    end
    
    if total_bases == 0
        return Figure(resolution = (400, 300))
    end
    
    pct_gc = (total_gc / total_bases) * 100
    pct_at = (total_at / total_bases) * 100
    
    fig = Figure(resolution = (400, 300))
    ax = Axis(fig[1, 1], title="GC vs AT", ylabel="Percentage (%)",
              xticks=([1, 2], ["GC", "AT"]))
    
    barplot!(ax, [1, 2], [pct_gc, pct_at], color=[:blue, :orange], width=0.5)
    ylims!(ax, 0, 100)
    
    return fig
end
