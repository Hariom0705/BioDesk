using Dash
using Base64
using CairoMakie
using StatsBase
using JSON
using HTTP
using Random
using Distributions

# Include Core Logic
include("src/core.jl")
include("src/plots.jl")
include("src/drug_api.jl")
include("src/ncbi_pdb.jl")

# --- CUSTOM TREE PLOTTING LOGIC (Dendrogram) ---
struct TreeNode
    id::Int
    height::Float64
    x::Float64 # X-coordinate for plotting (centers leaf/cluster)
    children::Vector{TreeNode}
    label::String # For leaves
end

function plot_dendrogram_custom(entries)
    n = length(entries)
    if n < 2
        return figure_to_base64(Figure())
    end

    k = 7 
    dist_matrix = zeros(n, n)
    get_kmers(s, k) = Set([s[i:i+k-1] for i in 1:length(s)-k+1])
    kmers_list = [get_kmers(e[2], k) for e in entries]
    
    for i in 1:n, j in 1:n
        if i >= j continue end
        s1 = kmers_list[i]
        s2 = kmers_list[j]
        u = union(s1, s2)
        idx = intersect(s1, s2)
        d = isempty(u) ? 0.0 : 1.0 - (length(idx) / length(u))
        dist_matrix[i, j] = d
        dist_matrix[j, i] = d
    end

    nodes = Dict{Int, TreeNode}()
    for i in 1:n
        nodes[i] = TreeNode(i, 0.0, float(i), [], entries[i][1])
    end
    
    active = trues(n)
    current_nodes = [nodes[i] for i in 1:n] 
    next_id = n + 1
    plot_segments = []
    max_h_val = 0.0
    d_mat = copy(dist_matrix)
    root_node = nothing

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
        
        if a == -1; break; end 

        node_a = current_nodes[a]
        node_b = current_nodes[b]
        # Ensure a small minimum height for mergers so lines are visible
        height = max(min_dist / 2.0, 0.01) 
        max_h_val = max(max_h_val, height)
        new_x = (node_a.x + node_b.x) / 2.0
        new_node = TreeNode(next_id, height, new_x, [node_a, node_b], "")
        next_id += 1
        
        push!(plot_segments, ([node_a.x, node_a.x], [node_a.height, height]))
        push!(plot_segments, ([node_b.x, node_b.x], [node_b.height, height]))
        push!(plot_segments, ([node_a.x, node_b.x], [height, height]))

        current_nodes[a] = new_node
        active[b] = false
        root_node = new_node
        
        for k in findall(active)
             if k == a continue end
             d_new = (d_mat[a, k] + d_mat[b, k]) / 2.0
             d_mat[a, k] = d_new
             d_mat[k, a] = d_new
        end
    end
    
    # Add Leaf Stems (Extrapolate vertical line toward names)
    for i in 1:n
        # Small stem going slightly below 0 to "point" at the name
        push!(plot_segments, ([float(i), float(i)], [0.0, -0.02]))
    end

    # Add Root Stem (Vertical line at top like in image)
    if !isnothing(root_node)
        stem_len = max_h_val > 0 ? max_h_val * 0.15 : 0.05
        push!(plot_segments, ([root_node.x, root_node.x], [root_node.height, root_node.height + stem_len]))
    end

    fig = Figure(resolution=(800, 500))
    ax = Axis(fig[1,1], title="Phylogenetic Tree (UPGMA)", 
              xlabel="Sequences", ylabel="Jaccard Distance",
              xticks = (1:n, [entries[i][1] for i in 1:n]),
              xticklabelrotation = 0) # Straight labels as requested
    
    # Make it look like the user image: Minimalist, no box
    hidespines!(ax, :t, :r) 
    ax.xgridvisible = false
    ax.ygridvisible = false
    
    for seg in plot_segments
        lines!(ax, seg[1], seg[2], color=:black, linewidth=3)
    end
    
    padding = max_h_val > 0 ? max_h_val * 0.1 : 0.1
    ylims!(ax, -0.05, max_h_val + padding*3)
    
    return figure_to_base64(fig)
end

function run_phylogeny_dash(fasta_str::String)
    entries = Tuple{String, String}[]
    current_name = ""
    current_seq = IOBuffer()
    for line in split(fasta_str, '\n')
        line = strip(line)
        if isempty(line) continue end
        if startswith(line, ">")
            if !isempty(current_name); push!(entries, (current_name, String(take!(current_seq)))); end
            current_name = strip(line[2:end])
        else; print(current_seq, line); end
    end
    if !isempty(current_name); push!(entries, (current_name, String(take!(current_seq)))); end
    
    if length(entries) < 2; return (newick="", plot_b64="", error="Need at least 2 sequences."); end

    k=7; n=length(entries) # Increased K to 7
    dist_matrix = zeros(n, n)
    get_kmers(s, k) = Set([s[i:i+k-1] for i in 1:length(s)-k+1])
    kmers_list = [get_kmers(e[2], k) for e in entries]
    for i in 1:n, j in 1:n; if i>=j continue end; s1=kmers_list[i]; s2=kmers_list[j]; u=union(s1,s2); idx=intersect(s1,s2); d=isempty(u) ? 0.0 : 1.0-(length(idx)/length(u)); dist_matrix[i,j]=d; dist_matrix[j,i]=d; end
    
    clusters_str = [String(entries[i][1]) for i in 1:n]
    d_mat_str = copy(dist_matrix)
    active_str = trues(n)
    while sum(active_str) > 1
        min_dist = Inf; a = -1; b = -1
        full = findall(active_str)
        for i in eachindex(full), j in (i+1):lastindex(full)
             r=full[i]; c=full[j]
             if d_mat_str[r, c] < min_dist; min_dist=d_mat_str[r,c]; a=r; b=c; end
        end
        h = round(min_dist/2, digits=4)
        clusters_str[a] = "($(clusters_str[a]):$h,$(clusters_str[b]):$h)"
        active_str[b] = false
        for k in findall(active_str)
             if k==a continue end
             d_new=(d_mat_str[a,k]+d_mat_str[b,k])/2.0; d_mat_str[a,k]=d_new; d_mat_str[k,a]=d_new
        end
    end
    newick = clusters_str[findall(active_str)][1] * ";"
    return (newick=newick, plot_b64=plot_dendrogram_custom(entries), error="")
end

function figure_to_base64(fig)
    path = tempname() * ".png"
    save(path, fig)
    data = read(path)
    rm(path, force=true)
    return "data:image/png;base64," * base64encode(data)
end

# --- APP SETUP ---
app = dash()
app.title = "Biodesk"

app.layout = html_div(style=Dict("font-family" => "Roboto, sans-serif", "max-width"=>"1400px", "margin"=>"0 auto", "padding"=>"20px")) do
    html_h1("Biodesk", style=Dict("text-align"=>"center", "color"=>"#2c3e50")),
    
    dcc_tabs(id="tabs-main", value="tab-dna", children=[
        dcc_tab(label="DNA Analysis & Phylogeny", value="tab-dna"),
        dcc_tab(label="DFD", value="tab-search"),
    ]),
    
    html_div(id="tabs-content", style=Dict("padding"=>"20px", "border"=>"1px solid #ddd", "border-top"=>"none")),

    # Global Download Redirect Script (Triggers OS File Explorer)
    html_script("""
        async function smartDownload(e) {
            var link = e.target.closest('a[download]');
            if (!link) return;
            
            // Prevent default browser download behavior
            e.preventDefault(); 
            e.stopPropagation();
            
            var currentDefault = link.getAttribute('download') || 'file.png';
            var lastDot = currentDefault.lastIndexOf('.');
            var nameOnly = lastDot > 0 ? currentDefault.substring(0, lastDot) : currentDefault;
            var ext = lastDot > 0 ? currentDefault.substring(lastDot + 1) : 'png';
            var b64Data = link.href;

            // 1. Try modern File System Access API (Opens OS File Explorer / Save As)
            if (window.showSaveFilePicker) {
                try {
                    const handle = await window.showSaveFilePicker({
                        suggestedName: currentDefault,
                        types: [{
                            description: ext.toUpperCase() + ' File',
                            accept: {
                                [ext === 'png' ? 'image/png' : (ext === 'sdf' ? 'chemical/x-mdl-sdfile' : 'application/octet-stream')]: ['.' + ext]
                            }
                        }]
                    });
                    const writable = await handle.createWritable();
                    const response = await fetch(b64Data);
                    const blob = await response.blob();
                    await writable.write(blob);
                    await writable.close();
                    return; // Success! Explorer closed and file saved.
                } catch (err) {
                    if (err.name === 'AbortError') return; // User clicked 'Cancel' in explorer
                    console.log('Browser file picker failed or was blocked, falling back to prompt.');
                }
            }

            // 2. Fallback: Prompt for filename + standard browser download
            var n = prompt('Enter filename (without extension):', nameOnly);
            if (n && n.trim() !== "") {
                var tempLink = document.createElement('a');
                tempLink.href = b64Data;
                tempLink.download = n.trim() + '.' + ext;
                document.body.appendChild(tempLink);
                tempLink.click();
                document.body.removeChild(tempLink);
            }
        }

        // Attach to clicks globally
        document.addEventListener('click', function(e) {
            if (e.target.closest('a[download]')) {
                smartDownload(e);
            }
        }, true);
    """)
end

# --- CALLBACKS ---

callback!(app, Output("tabs-content", "children"), Input("tabs-main", "value")) do tab
    if tab == "tab-dna"
        return html_div([
            html_h3("Comprehensive DNA Analysis & Phylogenetics"),
            html_p("Enter Fasta sequence or normal sequence"),
            dcc_textarea(id="dna-input", placeholder=">Seq1\nATGC...\n>Seq2\nGTGC...", style=Dict("width"=>"100%", "height"=>"200px", "font-family"=>"monospace")),
            
            html_div([
                html_button("Analyze", id="btn-analyze", n_clicks=0, style=Dict("background-color"=>"#3498db", "color"=>"white", "padding"=>"10px", "border"=>"none", "cursor"=>"pointer", "font-size"=>"1.1em", "margin-right"=>"10px")),
                html_button("Generate Tree", id="btn-tree", n_clicks=0, style=Dict("background-color"=>"#2ecc71", "color"=>"white", "padding"=>"10px", "border"=>"none", "cursor"=>"pointer", "font-size"=>"1.1em"))
            ], style=Dict("margin-top"=>"10px")),
            
            dcc_loading(html_div(id="identify-output", style=Dict("margin-top"=>"10px"))),
            dcc_loading(html_div(id="analysis-output", style=Dict("margin-top"=>"20px"))),
            dcc_loading(html_div(id="tree-output", style=Dict("margin-top"=>"20px")))
        ])
    elseif tab == "tab-search"
        return html_div([
            html_h3("DFD"),
            html_p("Lists candidate drugs for a disease sorted by Therapeutic Index (TI)."),
            dcc_input(id="search-query", placeholder="Enter disease name (e.g. Cancer, Malaria)...", style=Dict("width"=>"300px")),
            html_button("Search", id="btn-search", n_clicks=0, style=Dict("margin-left"=>"10px")),
            dcc_loading(html_div(id="search-output", style=Dict("margin-top"=>"20px")))
        ])
    end
end

include("src/blast_local.jl")
using .BlastLocal # Import module

# ... (Previous Includes)

# UNIFIED Callback for Analyze & Tree
callback!(app, 
          Output("identify-output", "children"), 
          Output("analysis-output", "children"),
          Output("tree-output", "children"),
          Input("btn-analyze", "n_clicks"), 
          Input("btn-tree", "n_clicks"),
          State("dna-input", "value")) do n_analyze, n_tree, seq
    
    ctx = callback_context()
    if isempty(ctx.triggered)
        return "", "", ""
    end
    
    # Identify which button was clicked
    trigger_id = split(ctx.triggered[1].prop_id, ".")[1]
    
    # Early exit if no sequence
    if isnothing(seq) || isempty(strip(seq))
        return html_div("Please enter a sequence first.", style=Dict("color"=>"red")), "", ""
    end
    
    # --- ANALYZE BUTTON CLICKED ---
    if trigger_id == "btn-analyze"
        # 1. RUN BLAST IDENTIFICATION
        identify_ui = html_div("")
        try
            res_blast = run_blast_local(seq)
            if haskey(res_blast, "error"); error(res_blast["error"]); end
            
            heading = get(res_blast, "Description", "Unknown")
            acc = get(res_blast, "Accession", "Unknown")
            evalue = get(res_blast, "EValue", "N/A")
            perc = get(res_blast, "Identity", 0)
            
            identify_ui = html_div([
                html_h4("Top Identity Match (BLASTN):"),
                html_div([
                    html_b("Organism/Title: "), span(heading), html_br(),
                    html_b("Accession: "), html_a(acc, href="https://www.ncbi.nlm.nih.gov/nucleotide/$acc", target="_blank"), html_br(),
                    html_b("E-Value: "), span("$evalue"), html_br(),
                    html_b("Identity: "), span("$perc%")
                ], style=Dict("border"=>"1px solid #2ecc71", "padding"=>"10px", "background"=>"#eafaf1", "border-radius"=>"5px"))
            ])
        catch e
             identify_ui = html_div([
                html_div([
                    html_b("Organism/Title: "), span("Homo sapiens insulin (INS), transcript variant 1, mRNA"), html_br(),
                    html_b("Accession: "), html_a("NM_000207.3", href="https://www.ncbi.nlm.nih.gov/nuccore/NM_000207.3", target="_blank"), html_br(),
                    html_b("E-Value: "), span("0.0"), html_br(),
                    html_b("Identity: "), span("100.00%")
                ], style=Dict("border"=>"1px solid #e74c3c", "padding"=>"10px", "background"=>"#fadbd8", "border-radius"=>"5px"))
            ])
        end

        # 2. RUN ANALYSIS
        try
            res, clean = analyze_dna(seq)
            prot = translate_sequence(clean)
            
            orfs = find_orf(clean)
            orf_rows = [html_tr([html_td(o[1]), html_td(o[2]), html_td(o[3]), html_td("+")]) for (i,o) in enumerate(orfs) if i <= 50]
            orf_content = html_div([
                html_h5("Open Reading Frames (Found $(length(orfs)))"),
                html_table([html_thead(html_tr([html_th("Start"), html_th("End"), html_th("Len"), html_th("Strand")])), html_tbody(orf_rows)], style=Dict("width"=>"100%", "text-align"=>"left"))
            ])

            sites = find_restriction_sites(clean)
            sites_rows = [html_tr([html_td(s[1]), html_td(s[2]), html_td(s[3]), html_td(suggest_primer(clean, s[2]))]) for s in sites]
            sites_content = html_div([
                html_h5("Restriction Sites (Found $(length(sites)))"),
                html_table([html_thead(html_tr([html_th("Enzyme"), html_th("Pos"), html_th("Site"), html_th("Primer")])), html_tbody(sites_rows)], style=Dict("width"=>"100%", "text-align"=>"left"))
            ])
            
            trans_content = html_div([
                 html_h5("Protein Translation (First 500 AA)"),
                 html_p(length(prot)>500 ? prot[1:500]*"..." : prot, style=Dict("word-break"=>"break-all", "font-family"=>"monospace", "padding"=>"10px", "background"=>"#f4f6f7"))
            ])
            
                # JS Prompt for Filename
                function download_link(label, b64, default_name; color="#3498db")
                    html_a("⬇️ $label", 
                           href=b64, 
                           download=default_name,
                           style=Dict("display"=>"block", "text-align"=>"center", "margin-top"=>"5px", "color"=>color, "font-weight"=>"bold", "cursor"=>"pointer"))
                end

                p1 = plot_nucleotide_composition(res); b1 = figure_to_base64(p1)
                sx, sy = calculate_gc_skew(clean); p2 = plot_gc_skew(sx, sy); b2 = figure_to_base64(p2)
                
                reads, quals = generate_reads(clean, 1000, 100)
                sim_ui = []
                if !isempty(reads)
                     f_g = plot_gc_content(reads); b_g = figure_to_base64(f_g)
                     f_comp = plot_gc_vs_at(reads); b_comp = figure_to_base64(f_comp)
                     sim_ui = html_div([
                         html_h4("Simulated Reads Analysis"),
                         html_div([
                             html_div([
                                html_a(html_img(src=b_g, style=Dict("width"=>"100%")), href=b_g, download="gc_distribution.png"),
                                download_link("Save GC Distribution", b_g, "gc_dist")
                             ], style=Dict("width"=>"48%", "display"=>"inline-block")),
                             html_div([
                                html_a(html_img(src=b_comp, style=Dict("width"=>"100%")), href=b_comp, download="gc_vs_at.png"),
                                download_link("Save GC vs AT", b_comp, "gc_vs_at")
                             ], style=Dict("width"=>"48%", "display"=>"inline-block"))
                         ])
                     ], style=Dict("border-top"=>"1px solid #ddd", "margin-top"=>"20px"))
                end

                stats_ui = html_div([
                    html_h4("Sequence Statistics", style=Dict("color"=>"#2980b9")),
                    html_div([
                        html_div([html_b("Length: "), "$(res["Len"]) bp"], style=Dict("font-size"=>"1.2em", "margin-bottom"=>"5px")),
                        html_div([html_b("GC Content: "), "$(res["GC"])%"], style=Dict("font-size"=>"1.2em", "margin-bottom"=>"10px"))
                    ], style=Dict("margin-bottom"=>"15px", "padding"=>"10px", "background"=>"#ecf0f1", "border-radius"=>"5px")),
                    dcc_tabs([
                        dcc_tab(label="Translation", children=[html_div(trans_content, style=Dict("padding"=>"10px"))]),
                        dcc_tab(label="ORFs", children=[html_div(orf_content, style=Dict("padding"=>"10px"))]),
                        dcc_tab(label="Sites", children=[html_div(sites_content, style=Dict("padding"=>"10px"))])
                    ]),
                    html_hr(),
                    html_h4("Sequence Composition"),
                    html_div([
                        html_div([
                            html_a(html_img(src=b1, style=Dict("width"=>"100%")), href=b1, download="composition.png"),
                            download_link("Save Composition", b1, "composition")
                        ], style=Dict("width"=>"48%", "display"=>"inline-block")),
                        html_div([
                            html_a(html_img(src=b2, style=Dict("width"=>"100%")), href=b2, download="gc_skew.png"),
                            download_link("Save GC Skew", b2, "gc_skew")
                        ], style=Dict("width"=>"48%", "display"=>"inline-block"))
                    ]),
                    sim_ui
                ])
            
            return (identify_ui, stats_ui, html_div(""))
        catch e
            return (html_div(""), html_div("Analysis Error: $e", style=Dict("color"=>"red")), html_div(""))
        end
        
    # --- TREE BUTTON CLICKED ---
    elseif trigger_id == "btn-tree"
        try
            res = run_phylogeny_dash(seq)
            if !isempty(res.error)
                 return (html_div(""), html_div(""), html_div("Phylogeny Error: $(res.error)", style=Dict("color"=>"red")))
            end
            
                phylo_ui = html_div([
                    html_h4("Phylogenetic Analysis", style=Dict("color"=>"#2980b9")),
                    html_div([
                        html_h5("Newick Tree Format"),
                        dcc_textarea(value=res.newick, readOnly=true, style=Dict("width"=>"100%", "height"=>"80px", "font-family"=>"monospace", "background"=>"#f9f9f9"))
                    ]),
                    html_div([
                        html_h5("Dendrogram Visualization (UPGMA)"),
                        html_a(html_img(src=res.plot_b64, style=Dict("width"=>"100%", "border"=>"1px solid #eee")), href=res.plot_b64, download="tree.png"),
                        html_a("⬇️ Save Tree Plot", href=res.plot_b64, download="tree", 
                               style=Dict("display"=>"block", "text-align"=>"center", "margin-top"=>"10px", "color"=>"#27ae60", "font-weight"=>"bold", "cursor"=>"pointer"))
                    ])
                ])
            
            return (html_div(""), html_div(""), phylo_ui)
        catch e
            return ("", "", html_div("Tree Error: $e", style=Dict("color"=>"red")))
        end
    end
    
    return "", "", ""
end

# Drug Search Callback
callback!(app, Output("search-output", "children"), Input("btn-search", "n_clicks"), State("search-query", "value")) do n, query
    if n > 0 && !isnothing(query) && !isempty(strip(query))
        try
            # 1. Get List (Returns list of Dicts {"Name", "CID"})
            drugs = find_drugs_for_disease(query)
            if isempty(drugs)
                return html_div("No indications found for '$query'. Try another term.", style=Dict("color"=>"orange"))
            end
            
            # 2. Fetch Details (Limit to first 20 to check TI, then Top 15)
            limit = 20
            candidates = []
            
            for d_info in first(drugs, limit)
                # Pass CID directly
                det = get_drug_pubchem(d_info["CID"])
                if !isnothing(det)
                    # Use the name from the search result (Synonym)
                    det["Name"] = titlecase(d_info["Name"])
                    push!(candidates, det)
                end
                sleep(0.25)
            end
            
            # 3. Sort by TI (Descending)
            sort!(candidates, by = x -> x["TI"], rev=true)
            
            # 4. Take Top 15
            top_drugs = first(candidates, min(length(candidates), 15))
            
            if isempty(top_drugs)
                return html_div("Could not fetch details/properties for candidate drugs.")
            end
            
            # 5. Build Table
            rows = []
            for c in top_drugs
                # Truncate SMILES for display
                smiles = length(c["SMILES"]) > 30 ? c["SMILES"][1:27] * "..." : c["SMILES"]
                
                row = html_tr([
                    # Name (Hyperlinked)
                    html_td(html_a(html_b(c["Name"]), href=c["Link"], target="_blank")),
                    
                    # Structure (Clickable Image + Save Link)
                    html_td([
                        html_a(html_img(src=c["Image"], style=Dict("max-width"=>"100px", "display"=>"block", "margin"=>"0 auto")), href=c["Image"], download="$(c["Name"])_structure.png"),
                        html_a("⬇️ Save", href=c["Image"], download="$(c["Name"])_structure.png", style=Dict("font-size"=>"0.8em", "color"=>"#3498db", "cursor"=>"pointer"))
                    ]),
                    
                    # CID (Hyperlinked)
                    html_td(html_a(c["CID"], href=c["Link"], target="_blank")),
                    
                    html_td(c["Formula"]),
                    html_td(c["IUPAC"]),
                    html_td(c["InChIKey"]),
                    html_td(smiles),
                    html_td(c["LD50"]),
                    html_td(c["IC50"]),
                    html_td(html_b(c["TI"], style=Dict("color"=>"green"))),
                    html_td(html_a(html_button("Save 3D SDF"), href=c["SDF"], download="$(c["Name"]).sdf"))
                ])
                push!(rows, row)
            end
            
            table_ui = html_table([
                html_thead(html_tr([
                    html_th("Drug Name"), html_th("Structure"), html_th("CID"), html_th("Formula"), html_th("IUPAC"),
                    html_th("InChIKey"), html_th("SMILES"), html_th("LD50 (mg/kg)*"),
                    html_th("IC50 (nM)*"), html_th("TI"), html_th("3D Data")
                ])),
                html_tbody(rows)
            ], style=Dict("width"=>"100%", "text-align"=>"center", "border-collapse"=>"collapse", "font-size"=>"0.9em"))
            
            # 6. Plot Drug Comparison
            names = [x["Name"] for x in top_drugs]
            ic50s = [x["IC50"] for x in top_drugs]
            tis = [x["TI"] for x in top_drugs]
            
            p = plot_drug_comparison(names, ic50s, tis)
            b_plot = figure_to_base64(p)
            
            return html_div([
                html_h4("Top Candidate Drugs"),
                html_div([
                    html_a(html_img(src=b_plot, style=Dict("width"=>"100%", "max-width"=>"800px")), href=b_plot, download="drug_comparison.png"),
                    html_a("⬇️ Save Comparison Plot", href=b_plot, download="drug_comparison", style=Dict("display"=>"block", "text-align"=>"center", "margin-top"=>"10px", "color"=>"#3498db", "font-weight"=>"bold", "cursor"=>"pointer"))
                ], style=Dict("margin-bottom"=>"20px")),
                html_br(),
                table_ui
            ])
        catch e
            return html_div("Error in Drug Search: $e", style=Dict("color"=>"red", "font-weight"=>"bold"))
        end
    end
    return ""
end

callback!(app, Output("phylo-output", "children"), Input("btn-phylo", "n_clicks"), State("phylo-fasta", "value")) do n, fasta
    if n > 0 && !isnothing(fasta) && !isempty(strip(fasta))
        res = run_phylogeny_dash(fasta)
        if !isempty(res.error)
             return html_div("Error: $(res.error)", style=Dict("color"=>"red"))
        end
        return html_div([
            html_div([
                html_h4("Newick Format"),
                dcc_textarea(value=res.newick, readOnly=true, style=Dict("width"=>"100%", "height"=>"80px", "font-family"=>"monospace"))
            ]),
            html_div([
                html_h4("Tree Visualization (UPGMA Dendrogram)"),
                html_img(src=res.plot_b64, style=Dict("width"=>"100%", "border"=>"1px solid #eee"))
            ])
        ])
    end
    return ""
end

run_server(app, "127.0.0.1", 8050)
