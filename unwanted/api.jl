# Redirect stdout to avoid polluting JSON output with package loading messages
original_stdout = stdout
redirect_stdout(stderr) 

using JSON
using Base64
using StatsBase
using Distributions
using BioSequences

# Include Core Logic
include(joinpath(@__DIR__, "src", "core.jl"))
include(joinpath(@__DIR__, "src", "ncbi_pdb.jl"))
include(joinpath(@__DIR__, "src", "drug_api.jl"))

# Conditional Plotting
const PLOTTING_AVAILABLE = Ref(false)
try
    using CairoMakie
    CairoMakie.activate!(type="png")
    include(joinpath(@__DIR__, "src", "plots.jl"))
    PLOTTING_AVAILABLE[] = true
    println(stderr, "DEBUG: Plotting loaded.")
catch e
    println(stderr, "DEBUG: Plotting FAILED: $e")
end

# Restore stdout only for the final JSON print
redirect_stdout(original_stdout)

# Check ARGS
function main()
    if length(ARGS) < 2
        println(JSON.json(Dict("error" => "Invalid arguments")))
        return
    end

    command = ARGS[1]
    payload_str = ARGS[2]
    payload = JSON.parse(payload_str)
    
    response = Dict{String, Any}()
    
    try
        if command == "analyze"
            seq = payload["sequence"]
            res, clean = analyze_dna(seq)
            prot = translate_sequence(clean)
            
            response["stats"] = res
            response["translation"] = length(prot) > 500 ? prot[1:500] * "..." : prot
            
            # Generate Plots
            if PLOTTING_AVAILABLE[]
                temp_dir = mktempdir()
                p1 = plot_nucleotide_composition(res)
                
                sx, sy = calculate_gc_skew(clean)
                p2 = plot_gc_skew(sx, sy)
                
                path1 = joinpath(temp_dir, "nuc.png")
                path2 = joinpath(temp_dir, "skew.png")
                save(path1, p1)
                save(path2, p2)
                
                response["plots"] = Dict("nuc" => path1, "skew" => path2)
            end
            
        elseif command == "simulate"
            seq = payload["sequence"]
            nr = payload["n_reads"]
            rl = payload["read_len"]
            
            reads, quals = generate_reads(seq, nr, rl)
            
            if isempty(reads)
                response["error"] = "Generation failed"
            else
                response["message"] = "Generated $(length(reads)) reads successfully."
                
                if PLOTTING_AVAILABLE[]
                    temp_dir = mktempdir()
                    p1 = plot_read_quality(quals, rl)
                    p2 = plot_gc_content(reads)
                    p3 = plot_read_lengths(reads)
                    
                    path1 = joinpath(temp_dir, "qual.png")
                    path2 = joinpath(temp_dir, "gc.png")
                    path3 = joinpath(temp_dir, "len.png")
                    
                    save(path1, p1)
                    save(path2, p2)
                    save(path3, p3)
                    
                    response["plots"] = Dict("qual" => path1, "gc" => path2, "len" => path3)
                end
            end
            
        elseif command == "search"
            query = payload["query"]
            drugs = find_drugs_for_disease(query)
            
            if !isempty(drugs)
                response["type"] = "disease"
                response["results"] = drugs
                # Get details for first one
                details = get_drug_pubchem(drugs[1])
                if !isnothing(details)
                    response["first_details"] = details
                end
            else
                # Try drug
                details = get_drug_pubchem(query)
                if isnothing(details)
                    response["type"] = "none"
                else
                    response["type"] = "drug"
                    response["details"] = details
                end
            end
        elseif command == "blast"
            seq = payload["sequence"]
            program = get(payload, "program", "blastn")
            db = get(payload, "db", "nt")
            
            # Call the existing run_blast function
            # It returns a list of Dicts (hits) or throws error
            hits = run_blast(seq, program, db)
            
            response["type"] = "blast"
            response["program"] = program
            response["hits"] = hits
            
        elseif command == "blast"
            seq = payload["sequence"]
            program = get(payload, "program", "blastn")
            db = get(payload, "db", "nt")
            
            hits = run_blast(seq, program, db)
            
            response["type"] = "blast"
            response["program"] = program
            response["hits"] = hits
            
        elseif command == "phylogeny"
            fasta_str = payload["fasta"]
            
            # Simple K-mer distance + UPGMA
            # 1. Parse
            entries = [] # (name, seq)
            current_name = ""
            current_seq = IOBuffer()
            
            for line in split(fasta_str, '\n')
                line = strip(line)
                if isempty(line) continue end
                if startswith(line, ">")
                    if !isempty(current_name)
                        push!(entries, (current_name, String(take!(current_seq))))
                    end
                    current_name = strip(line[2:end])
                else
                    print(current_seq, line)
                end
            end
            if !isempty(current_name)
                 push!(entries, (current_name, String(take!(current_seq))))
            end
            
            if length(entries) < 2
                response["error"] = "Need at least 2 sequences."
            else
                # 2. Distance Matrix (K-mer Jaccard)
                k = 4
                n = length(entries)
                dist_matrix = zeros(n, n)
                
                function get_kmers(s, k)
                    Set([s[i:i+k-1] for i in 1:length(s)-k+1])
                end
                
                kmers_list = [get_kmers(e[2], k) for e in entries]
                
                for i in 1:n, j in 1:n
                    if i >= j continue end
                    s1 = kmers_list[i]
                    s2 = kmers_list[j]
                    u = union(s1, s2)
                    idx = intersect(s1, s2)
                    d = 1.0 - (length(idx) / length(u))
                    dist_matrix[i, j] = d
                    dist_matrix[j, i] = d
                end
                
                # 3. Clustering (UPGMA) & Newick
                # Using a simple custom UPGMA to avoid heavy Clustering.jl dependency if possible, 
                # but user asked for Julia logic. Let's use Clustering.jl if loaded, else manual.
                # Since we are installing Clustering, we assume it's there.
                
                # However, for robustness inside this monolithic file without reloading, 
                # and to match 'Mini' features, a simple neighbor joining or UPGMA here is safer/faster
                # or we rely on the installed package.
                # Let's try to load Clustering dynamically or failsafe.
                
                # ... Actually, to ensure reliable JSON output, we will implement a very simple UPGMA here.
                # This avoids package version conflicts/issues during live edits.
                
                # Simple UPGMA implementation for (dist_matrix, labels)
                # Returns Newick string
                
                clusters = [String(entries[i][1]) for i in 1:n] # Leaf Newick strings: "Name"
                d_mat = copy(dist_matrix)
                active = trues(n) # Indices still active
                
                # Map active indices to d_mat indices
                current_indices = collect(1:n)
                
                while sum(active) > 1
                    # Find min distance
                    min_dist = Inf
                    a = -1
                    b = -1
                    
                    full_indices = findall(active)
                    for i in eachindex(full_indices)
                        row = full_indices[i]
                        for j in (i+1):lastindex(full_indices)
                            col = full_indices[j]
                            if d_mat[row, col] < min_dist
                                min_dist = d_mat[row, col]
                                a = row
                                b = col
                            end
                        end
                    end
                    
                    # Merge a and b
                    # New Cluster Name: (A:dist/2, B:dist/2)
                    # Approximation: Height = min_dist / 2
                    h = split(string(min_dist/2), '.')[1] * "." * first(split(string(min_dist/2), '.')[2], 3) # Format float
                    new_node = "($(clusters[a]):$h,$(clusters[b]):$h)"
                    clusters[a] = new_node
                    active[b] = false # Remove b
                    
                    # Update distances (UPGMA: average)
                    for k in findall(active)
                         if k == a continue end
                         d_new = (d_mat[a, k] + d_mat[b, k]) / 2.0
                         d_mat[a, k] = d_new
                         d_mat[k, a] = d_new
                    end
                end
                
                final_newick = clusters[findall(active)][1] * ";"
                response["newick"] = final_newick
                
                # 4. Plotting (Dendrogram)
                if PLOTTING_AVAILABLE[]
                    temp_dir = mktempdir()
                    path = joinpath(temp_dir, "tree.png")
                    
                    # Visualizing Newick is hard without a library.
                    # We will create a simple Makie plot of the Distance Matrix (Heatmap)
                    # and suggest "Use Newick Viewer" for the tree structure as a fallback
                    # OR we try to plot the distance matrix as a proxy for relation.
                    
                    # Better: Heatmap of distances
                    fig = Figure(resolution=(600, 500))
                    ax = Axis(fig[1,1], title="Genetic Distance Matrix (K-mer Jaccard)", xlabel="Sequence Index", ylabel="Sequence Index")
                    hm = heatmap!(ax, dist_matrix, colormap=:viridis)
                    Colorbar(fig[1, 2], hm)
                    save(path, fig)
                    
                    response["plot"] = path
                end
            end
            
        else
            response["error"] = "Unknown command"
        end
    catch e
        response["error"] = string(e)
        response["stacktrace"] = string(catch_backtrace())
    end
    
    println(JSON.json(response))
end

main()
