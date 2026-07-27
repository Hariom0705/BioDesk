module App
using GenieFramework
const div = GenieFramework.div
using StippleUI
using BioSequences
using Base64
using JSON
using HTTP
using StatsBase
using Distributions

# Include Core Logic
const ROOT = @__DIR__
include(joinpath(ROOT, "..", "src", "core.jl"))
include(joinpath(ROOT, "..", "src", "ncbi_pdb.jl"))
include(joinpath(ROOT, "..", "src", "drug_api.jl"))

# Conditional Plotting
const PLOTTING_AVAILABLE = Ref(false)
try
    using CairoMakie
    CairoMakie.activate!(type="png")
    include(joinpath(ROOT, "..", "src", "plots.jl"))
    PLOTTING_AVAILABLE[] = true
catch e
    @warn "Plotting not available: $e"
end

# --- Phylogeny Helper ---
function run_phylogeny(fasta_str::String)
    entries = Tuple{String, String}[]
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
        return (newick="", plot="", error="Need at least 2 sequences.")
    end
    
    k = 4
    n = length(entries)
    dist_matrix = zeros(n, n)
    get_kmers(s, k) = Set([s[i:i+k-1] for i in 1:length(s)-k+1])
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
    
    clusters = [String(entries[i][1]) for i in 1:n]
    d_mat = copy(dist_matrix)
    active = trues(n)
    
    while sum(active) > 1
        min_dist = Inf
        a = -1; b = -1
        full_indices = findall(active)
        for i in eachindex(full_indices)
            row = full_indices[i]
            for j in (i+1):lastindex(full_indices)
                col = full_indices[j]
                if d_mat[row, col] < min_dist
                    min_dist = d_mat[row, col]
                    a = row; b = col
                end
            end
        end
        h = split(string(min_dist/2), '.')[1] * "." * first(split(string(min_dist/2), '.')[2], 3)
        new_node = "($(clusters[a]):$h,$(clusters[b]):$h)"
        clusters[a] = new_node
        active[b] = false
        for k in findall(active)
             if k == a continue end
             d_new = (d_mat[a, k] + d_mat[b, k]) / 2.0
             d_mat[a, k] = d_new
             d_mat[k, a] = d_new
        end
    end
    final_newick = clusters[findall(active)][1] * ";"
    
    plot_path_rel = ""
    if PLOTTING_AVAILABLE[]
        try
            public_dir = joinpath(Genie.config.server_document_root, "plots")
            mkpath(public_dir)
            t = string(Int(round(time() * 1000)))
            fn = "tree_$t.png"
            path = joinpath(public_dir, fn)
            fig = Figure(resolution=(600, 500))
            ax = Axis(fig[1,1], title="Genetic Distance Matrix (K-mer Jaccard)", xlabel="Sequence Index", ylabel="Sequence Index")
            hm = heatmap!(ax, dist_matrix, colormap=:viridis)
            Colorbar(fig[1, 2], hm)
            save(path, fig)
            plot_path_rel = "/plots/$fn"
        catch e
            @warn "Tree plotting failed: $e"
        end
    end
    return (newick=final_newick, plot=plot_path_rel, error="")
end

@genietools

@app begin
    @out app_title = "Biodesk Pro"
    @in selected_tab = "analysis"
    @in left_drawer_open = true
    
    @in dna_input = "ATGC..."
    @out dna_stats = Dict{String, Any}()
    @out dna_translation = ""
    @out dna_plot_url_nuc = ""
    @out dna_plot_url_skew = ""
    @out dna_error = ""
    @in dna_trigger = false
    @out dna_loading = false

    @in sim_n_reads = 1000
    @in sim_read_len = 100
    @out sim_plot_qual = ""
    @out sim_plot_gc = ""
    @out sim_plot_len = ""
    @out sim_message = ""
    @in sim_trigger = false
    @out sim_loading = false

    @in search_query = ""
    @out search_results = Vector{Dict{String,Any}}() 
    @out search_details = Dict{String,Any}()
    @out search_type = "none" 
    @out search_error = ""
    @in search_trigger = false
    @out search_loading = false

    @in blast_seq = ""
    @in blast_prog = "blastn"
    @in blast_db = "nt"
    @out blast_hits_display = Vector{Dict{String,Any}}() 
    @out blast_error = ""
    @in blast_trigger = false
    @out blast_loading = false

    @in phylo_fasta = ">SeqA\nATGCATGC\n>SeqB\nATGCATGG\n>SeqC\nGGGGCCCC"
    @out phylo_newick = ""
    @out phylo_plot = ""
    @out phylo_error = ""
    @in phylo_trigger = false
    @out phylo_loading = false

    @onchange dna_trigger begin
        if dna_trigger
            dna_loading = true
            dna_error = ""
            try
                if isempty(strip(dna_input)) || startswith(dna_input, "Paste")
                     dna_error = "Please enter a valid sequence properly."
                else
                    res, clean = analyze_dna(dna_input)
                    dna_stats = res
                    prot = translate_sequence(clean)
                    dna_translation = length(prot) > 500 ? prot[1:500] * "..." : prot
                    
                    if PLOTTING_AVAILABLE[]
                        public_dir = joinpath(Genie.config.server_document_root, "plots")
                        mkpath(public_dir)
                        t = string(Int(round(time() * 1000)))
                        p1 = plot_nucleotide_composition(res)
                        sx, sy = calculate_gc_skew(clean)
                        p2 = plot_gc_skew(sx, sy)
                        save(joinpath(public_dir, "nuc_$t.png"), p1)
                        save(joinpath(public_dir, "skew_$t.png"), p2)
                        dna_plot_url_nuc = "/plots/nuc_$t.png"
                        dna_plot_url_skew = "/plots/skew_$t.png"
                    end
                end
            catch e
                dna_error = string(e)
            end
            dna_loading = false; dna_trigger = false
        end
    end

    @onchange sim_trigger begin
        if sim_trigger
            sim_loading = true; sim_message = ""
            try
                 input_seq = strip(dna_input)
                 if isempty(input_seq) || startswith(input_seq, "Paste")
                     input_seq = join([rand(['A','T','G','C']) for _ in 1:2000])
                     sim_message = "Used synthetic random sequence (2kb) as input was empty."
                 end
                 reads, equals = generate_reads(input_seq, sim_n_reads, sim_read_len)
                 if isempty(reads)
                     sim_message = "Generation failed. Input too short?"
                 else
                     sim_message = isempty(sim_message) ? "Generated $(length(reads)) reads." : sim_message
                     if PLOTTING_AVAILABLE[]
                        public_dir = joinpath(Genie.config.server_document_root, "plots")
                        mkpath(public_dir)
                        t = string(Int(round(time() * 1000)))
                        save(joinpath(public_dir, "qual_$t.png"), plot_read_quality(equals, sim_read_len))
                        save(joinpath(public_dir, "gc_$t.png"), plot_gc_content(reads))
                        save(joinpath(public_dir, "len_$t.png"), plot_read_lengths(reads))
                        sim_plot_qual = "/plots/qual_$t.png"
                        sim_plot_gc = "/plots/gc_$t.png"
                        sim_plot_len = "/plots/len_$t.png"
                     end
                 end
            catch e
                sim_message = "Error: $e"
            end
            sim_loading = false; sim_trigger = false
        end
    end

    @onchange search_trigger begin
        if search_trigger
            search_loading = true; search_error = ""; search_results = Vector{Dict{String,Any}}()
            search_details = Dict{String,Any}(); search_type = "none"
            try
                q = strip(search_query)
                if isempty(q)
                    search_error = "Please enter a query."
                else
                    drugs = find_drugs_for_disease(q)
                    if !isempty(drugs)
                        search_type = "list"
                        for d in drugs; push!(search_results, Dict("name"=>d, "type"=>"Generic")); end
                        first_d = drugs[1]
                        det = get_drug_pubchem(first_d)
                        if !isnothing(det); search_details = det; end
                    else
                        det = get_drug_pubchem(q)
                        if !isnothing(det); search_type = "detail"; search_details = det
                        else; search_error = "No results found for '$q'."
                        end
                    end
                end
            catch e
                search_error = "Error: $e"
            end
            search_loading = false; search_trigger = false
        end
    end

    @onchange blast_trigger begin
        if blast_trigger
            blast_loading = true; blast_error = ""; blast_hits_display = Vector{Dict{String,Any}}()
            try
                if isempty(strip(blast_seq))
                    blast_error = "Please paste a sequence."
                else
                    hits = run_blast(blast_seq, blast_prog, blast_db)
                    if isempty(hits)
                         blast_error = "No hits found."
                    else
                        count = 0
                        for h in hits
                             count += 1; if count > 10 break end
                             desc_list = get(h, "description", [])
                             if isempty(desc_list) continue end
                             title = get(desc_list[1], "title", "Unknown")
                             acc = get(desc_list[1], "accession", "Unknown")
                             hsps = get(h, "hsps", [])
                             evalue = isempty(hsps) ? "N/A" : string(get(hsps[1], "evalue", "N/A"))
                             if length(title) > 60; title = title[1:57] * "..."; end
                             link = "https://www.ncbi.nlm.nih.gov/nucleotide/$acc"
                             if blast_prog == "blastp" || blast_prog == "blastx"
                                 link = "https://www.ncbi.nlm.nih.gov/protein/$acc"
                             end
                             push!(blast_hits_display, Dict("accession" => acc, "title" => title, "evalue" => evalue, "link" => link))
                        end
                    end
                end
            catch e
                blast_error = "Error: $e"
            end
            blast_loading = false; blast_trigger = false
        end
    end

    @onchange phylo_trigger begin
        if phylo_trigger
            phylo_loading = true; phylo_error = ""; phylo_plot = ""; phylo_newick = ""
            try
                res = run_phylogeny(phylo_fasta)
                if !isempty(res.error)
                    phylo_error = res.error
                else
                    phylo_newick = res.newick
                    phylo_plot = res.plot
                end
            catch e
                phylo_error = "Error: $e"
            end
            phylo_loading = false; phylo_trigger = false
        end
    end
end

function ui()
    qlayout([
        qheader([
            qtoolbar([
                qbtn(icon="menu", dense=true, flat=true, round=true, @click("left_drawer_open = !left_drawer_open")),
                qtoolbartitle("Biodesk Pro")
            ])
        ], class="bg-primary text-white"),

        qdrawer([
            qlist([
                qitem([
                    qitemsection([qicon(name="biotech")], avatar=true),
                    qitemsection("DNA Analysis")
                ], clickable=true, v__ripple=true, @click("selected_tab = 'analysis'")),
                
                qitem([
                    qitemsection([qicon(name="science")], avatar=true),
                    qitemsection("NGS Simulation")
                ], clickable=true, v__ripple=true, @click("selected_tab = 'sim'")),
                
                qitem([
                    qitemsection([qicon(name="search")], avatar=true),
                    qitemsection("Disease & Drug DB")
                ], clickable=true, v__ripple=true, @click("selected_tab = 'search'")),
                
                qitem([
                    qitemsection([qicon(name="public")], avatar=true),
                    qitemsection("NCBI BLAST")
                ], clickable=true, v__ripple=true, @click("selected_tab = 'blast'")),
                
                qitem([
                    qitemsection([qicon(name="account_tree")], avatar=true),
                    qitemsection("Phylogeny")
                ], clickable=true, v__ripple=true, @click("selected_tab = 'phylo'"))
            ])
        ], v__model="left_drawer_open", side="left", bordered=true, content__class="bg-grey-9"),

        qpage_container([
            qpage([
                
                # --- DNA Analysis Tab ---
                div([
                    h1("DNA Sequence Analysis", class="text-h4"),
                    qinput(v__model="dna_input", type="textarea", label="Sequence", filled=true, dark=true, rows=10),
                    qbtn("Analyze", color="primary", class="q-mt-md", @click("dna_trigger = true"), loading=:dna_loading),
                    
                    div([
                        qbanner(:dna_error, class="bg-negative text-white")
                    ], class="q-mt-lg", v__if="dna_error != ''"),
                    
                    div([
                        div([
                            qcard([
                                qcardsection([
                                    div("Statistics", class="text-h6"),
                                    div("Length: {{ dna_stats.Len }}"),
                                    div("GC Content: {{ dna_stats.GC }}%"),
                                    div("Counts: A={{ dna_stats.A }} T={{ dna_stats.T }} G={{ dna_stats.G }} C={{ dna_stats.C }}")
                                ])
                            ], class="bg-grey-9 text-white")
                        ], class="col-12 col-md-6"),
                        div([
                            qcard([
                                qcardsection([
                                    div("Translation (First 500 AA)", class="text-h6"),
                                    div(:dna_translation, class="text-body2", style="word-break: break-all;")
                                ])
                            ], class="bg-grey-9 text-white")
                        ], class="col-12")
                    ], class="row q-col-gutter-md q-mt-md"),
                    
                    div([
                        div([
                            qimg(src=:dna_plot_url_nuc, style="height: 300px; background-color: #333", fit="contain")
                        ], class="col-12 col-md-6"),
                        div([
                            qimg(src=:dna_plot_url_skew, style="height: 300px; background-color: #333", fit="contain")
                        ], class="col-12 col-md-6")
                    ], class="row q-col-gutter-md q-mt-md")
                ], v__if="selected_tab == 'analysis'"),
                
                # --- Simulation Tab ---
                div([
                    h1("NGS Simulation", class="text-h4"),
                    div([
                        div([
                            qinput(v__model="sim_n_reads", label="Number of Reads", type="number", filled=true, dark=true)
                        ], class="col-12 col-md-6"),
                        div([
                            qinput(v__model="sim_read_len", label="Read Length", type="number", filled=true, dark=true)
                        ], class="col-12 col-md-6")
                    ], class="row q-col-gutter-md"),
                    qbtn("Simulate", color="secondary", class="q-mt-md", @click("sim_trigger = true"), loading=:sim_loading),
                    
                    div(:sim_message, class="q-mt-md text-positive"),
                    
                    div([
                        div([
                            qcard([qcardsection("Quality Scores"), qimg(src=:sim_plot_qual)], class="bg-grey-9")
                        ], class="col-12 col-md-4"),
                        div([
                            qcard([qcardsection("GC Content"), qimg(src=:sim_plot_gc)], class="bg-grey-9")
                        ], class="col-12 col-md-4"),
                         div([
                            qcard([qcardsection("Read Lengths"), qimg(src=:sim_plot_len)], class="bg-grey-9")
                        ], class="col-12 col-md-4")
                    ], class="row q-col-gutter-md q-mt-md")
                ], v__if="selected_tab == 'sim'"),
                
                # --- Search Tab ---
                div([
                    h1("Disease & Drug Search", class="text-h4"),
                    div("Powered by OpenFDA & PubChem"),
                    qinput(v__model="search_query", label="Enter Disease or Drug Name", filled=true, dark=true, class="q-mt-md"),
                    qbtn("Search", color="accent", class="q-mt-md", @click("search_trigger = true"), loading=:search_loading),
                    
                    div([
                        qbanner(:search_error, class="bg-negative text-white")
                    ], class="q-mt-lg", v__if="search_error != ''"),
                    
                     div([
                         div("Indications Found:", class="text-h6"),
                         qlist([
                             qitem([
                                 qitemsection("{{ item.name }}")
                             ], v__for="item in search_results", var":key"="item.name")
                         ], bordered=true, separator=true, class="bg-grey-9")
                     ], v__if="search_type == 'list'", class="q-mt-md"),
                     
                    div([
                        qcard([
                            qcardsection([
                                div("{{ search_query }} (Drug Details)", class="text-h5"),
                                div("CID: {{ search_details.CID }}"),
                                div("Formula: {{ search_details.Formula }}"),
                                div("MW: {{ search_details.MW }}"),
                                qseparator(class="q-my-md"),
                                qimg(src=Symbol("search_details.Image"), style="width: 200px; background-color: white", fit="contain", class="rounded-borders"),
                                div([
                                    qbtn("Open PubChem", type="a", href=Symbol("search_details.Link"), target="_blank", color="primary", class="q-mr-xs"),
                                    qbtn("Safety Info", type="a", href=Symbol("search_details.ToxLink"), target="_blank", color="negative")
                                ], class="q-mt-md")
                            ])
                        ], class="bg-grey-9 text-white")
                    ], v__if="search_details.CID", class="q-mt-md")
                ], v__if="selected_tab == 'search'"),
                
                # --- BLAST Tab ---
                div([
                     h1("NCBI BLAST", class="text-h4"),
                     qinput(v__model="blast_seq", type="textarea", label="Sequence", filled=true, dark=true),
                     div([
                         div([qselect(v__model="blast_prog", options=["blastn", "blastp", "blastx"], label="Program", filled=true, dark=true)], class="col-6"),
                         div([qselect(v__model="blast_db", options=["nt", "nr", "pdb"], label="Database", filled=true, dark=true)], class="col-6")
                     ], class="row q-col-gutter-md q-mt-md"),
                     qbtn("Run BLAST", color="primary", class="q-mt-md", @click("blast_trigger = true"), loading=:blast_loading),
                     
                     div([
                        qbanner(:blast_error, class="bg-negative text-white")
                    ], class="q-mt-lg", v__if="blast_error != ''"),
                    
                    div([
                        qlist([
                            qitem([
                                qitemsection([
                                    qitemlabel("{{ hit.accession }}: {{ hit.title }}"),
                                    qitemlabel("E-Value: {{ hit.evalue }}", caption=true)
                                ]),
                                qitemsection([
                                    qbtn("View", type="a", href=Symbol("hit.link"), target="_blank", flat=true, color="primary")
                                ], side=true)
                            ], v__for="hit in blast_hits_display", var":key"="hit.accession")
                        ], bordered=true, separator=true, class="bg-grey-9")
                    ], class="q-mt-md")
                ], v__if="selected_tab == 'blast'"),
                
                # --- Phylo Tab ---
                div([
                    h1("Phylogenetic Tree", class="text-h4"),
                    qinput(v__model="phylo_fasta", type="textarea", label="FASTA Input", filled=true, dark=true, rows=10),
                    qbtn("Generate Tree", color="primary", class="q-mt-md", @click("phylo_trigger = true"), loading=:phylo_loading),
                    
                     div([
                        qbanner(:phylo_error, class="bg-negative text-white")
                    ], class="q-mt-lg", v__if="phylo_error != ''"),
                    
                    div([
                        div([
                            qcard([
                                qcardsection("Newick Format"),
                                qinput(v__model="phylo_newick", type="textarea", filled=true, dark=true, readonly=true)
                            ], class="bg-grey-9")
                        ], class="col-12 col-md-6"),
                        div([
                           qcard([
                                qcardsection("Distance Matrix Heatmap"),
                                qimg(src=:phylo_plot)
                           ], class="bg-grey-9")
                        ], class="col-12 col-md-6")
                    ], class="row q-col-gutter-md q-mt-md")
                ], v__if="selected_tab == 'phylo'")
                
            ], class="q-pa-md")
        ])
    ], view="hHh lpR fFf", class="bg-grey-10 text-white")
end

@page("/", ui)
end

println("STIPPLE_OK")
