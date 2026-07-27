
using Gtk
using CairoMakie
using FileIO

function run_app()
    # Create Window
    win = GtkWindow("Mini FastQC - Native Desktop", 1000, 700)
    
    # Store temporary images to prevent GC issues?
    # GtkImage loads from file, so we just need valid paths.
    temp_dir = mktempdir()
    
    # Main Layout: Notebook
    nb = GtkNotebook()
    push!(win, nb)
    
    # helper for async msg
    function show_msg(parent, text)
        msg = GtkMessageDialog(parent, Gtk.GtkDialogFlags.DESTROY_WITH_PARENT, Gtk.GtkMessageType.INFO, Gtk.GtkButtonsType.OK, text)
        run(msg)
        destroy(msg)
    end
    
    # ==========================
    # Tab 1: DNA Analysis
    # ==========================
    vbox_analysis = GtkBox(:v)
    
    lbl_input = GtkLabel("Enter DNA Sequence (FASTA or raw):")
    txt_input = GtkTextView()
    scroller_input = GtkScrolledWindow()
    push!(scroller_input, txt_input)
    set_gtk_property!(scroller_input, :height_request, 150)
    
    btn_analyze = GtkButton("Analyze Sequence")
    
    # Results Area (Text + Plots)
    # We use a Paned or Box.
    hbox_res = GtkBox(:h)
    
    # Left: Text stats
    lbl_results = GtkLabel("Results will appear here...")
    set_gtk_property!(lbl_results, :xalign, 0.0)
    set_gtk_property!(lbl_results, :selectable, true)
    scroller_res = GtkScrolledWindow()
    push!(scroller_res, lbl_results)
    set_gtk_property!(scroller_res, :width_request, 400)
    
    # Right: Plots
    # We'll use GtkImage.
    img_nuc = GtkImage()
    img_skew = GtkImage()
    
    vbox_plots = GtkBox(:v)
    push!(vbox_plots, GtkLabel("Nucleotide Composition"))
    push!(vbox_plots, img_nuc)
    push!(vbox_plots, GtkLabel("GC Skew"))
    push!(vbox_plots, img_skew)
    
    scroller_plots = GtkScrolledWindow()
    push!(scroller_plots, vbox_plots)
    
    push!(hbox_res, scroller_res)
    push!(hbox_res, scroller_plots)
    set_gtk_property!(hbox_res, :homogeneous, true)
    
    push!(vbox_analysis, lbl_input, scroller_input, btn_analyze, GtkSeparator(:h), hbox_res)
    set_gtk_property!(vbox_analysis, :margin, 10); set_gtk_property!(vbox_analysis, :spacing, 10)
    
    push!(nb, vbox_analysis, "DNA Analysis")
    
    # ==========================
    # Tab 2: NGS Simulation
    # ==========================
    vbox_qc = GtkBox(:v)
    hbox_ctrl = GtkBox(:h)
    
    ent_nreads = GtkEntry(); set_gtk_property!(ent_nreads, :text, "1000")
    ent_len = GtkEntry(); set_gtk_property!(ent_len, :text, "100")
    
    push!(hbox_ctrl, GtkLabel("Reads:"), ent_nreads, GtkLabel("Length:"), ent_len, GtkButton("Generate & QC"))
    set_gtk_property!(hbox_ctrl, :spacing, 10)
    
    btn_gen = hbox_ctrl[5] # Get button back
    
    # Plots grid
    grid_plots = GtkGrid()
    img_qual = GtkImage()
    img_gc_dist = GtkImage()
    img_len_dist = GtkImage()
    
    grid_plots[1,1] = img_qual
    grid_plots[2,1] = img_gc_dist
    grid_plots[1,2] = img_len_dist
    
    push!(vbox_qc, hbox_ctrl, GtkSeparator(:h), grid_plots)
    push!(nb, vbox_qc, "NGS Simulation")
    
    # ==========================
    # Tab 3: Disease Search
    # ==========================
    vbox_search = GtkBox(:v)
    
    hbox_query = GtkBox(:h)
    ent_query = GtkEntry()
    btn_search = GtkButton("Search Disease/Drug")
    push!(hbox_query, GtkLabel("Query:"), ent_query, btn_search)
    
    lbl_search_res = GtkLabel("Search results...")
    set_gtk_property!(lbl_search_res, :xalign, 0.0)
    set_gtk_property!(lbl_search_res, :selectable, true)
    scroller_search = GtkScrolledWindow()
    push!(scroller_search, lbl_search_res)
    
    push!(vbox_search, hbox_query, scroller_search)
    push!(nb, vbox_search, "Search")
    
    # ==========================
    # Callbacks
    # ==========================
    
    # --- Analyze ---
    signal_connect(btn_analyze, "clicked") do widget
        buffer = get_gtk_property(txt_input, :buffer, GtkTextBuffer)
        seq = get_gtk_property(buffer, :text, String)
        
        if isempty(seq)
            show_msg(win, "Please enter a sequence.")
            return
        end
        
        try
            res, clean = analyze_dna(seq)
            prot = translate_sequence(clean)
            
            # Text Stats
            txt = "Length: $(res["Len"])\nGC: $(res["GC"])%\nA:$(res["A"]) T:$(res["T"]) G:$(res["G"]) C:$(res["C"])\n\n"
            txt *= "Translation (first 200 AA):\n$(length(prot) > 200 ? prot[1:200]*"..." : prot)"
            set_gtk_property!(lbl_results, :label, txt)
            
            # Plots
            if isdefined(Main, :CairoMakie) || isdefined(MiniFastQC, :CairoMakie)
                p1 = plot_nucleotide_composition(res)
                p2_x, p2_y = calculate_gc_skew(clean)
                p2 = plot_gc_skew(p2_x, p2_y)
                
                path1 = joinpath(temp_dir, "nuc.png")
                path2 = joinpath(temp_dir, "skew.png")
                save(path1, p1)
                save(path2, p2)
                
                set_gtk_property!(img_nuc, :file, path1)
                set_gtk_property!(img_skew, :file, path2)
            end
        catch e
            show_msg(win, "Error: $e")
            showerror(stdout, e, catch_backtrace())
        end
    end
    
    # --- Simulate ---
    signal_connect(btn_gen, "clicked") do widget
        buffer = get_gtk_property(txt_input, :buffer, GtkTextBuffer)
        seq = get_gtk_property(buffer, :text, String)
        if isempty(seq)
             # Try use sample if empty? No, prompt user.
             show_msg(win, "Please enter a Sequence in Tab 1 first (or random one).")
             return
        end
        
        nr = parse(Int, get_gtk_property(ent_nreads, :text, String))
        rl = parse(Int, get_gtk_property(ent_len, :text, String))
        
        reads, quals = generate_reads(seq, nr, rl)
        
        if isempty(reads)
            show_msg(win, "Generation failed.")
            return
        end
        
        # Plotting
        p1 = plot_read_quality(quals, rl)
        p2 = plot_gc_content(reads)
        p3 = plot_read_lengths(reads)
        
        path1 = joinpath(temp_dir, "qual.png")
        path2 = joinpath(temp_dir, "gc.png")
        path3 = joinpath(temp_dir, "len.png")
        
        save(path1, p1)
        save(path2, p2)
        save(path3, p3)
        
        set_gtk_property!(img_qual, :file, path1)
        set_gtk_property!(img_gc_dist, :file, path2)
        set_gtk_property!(img_len_dist, :file, path3)
        
        show_msg(win, "Simulation complete.")
    end
    
    # --- Search ---
    signal_connect(btn_search, "clicked") do widget
        query = get_gtk_property(ent_query, :text, String)
        if isempty(query); return; end
        
        set_gtk_property!(lbl_search_res, :label, "Searching... (this may take a moment)")
        
        # Async to not freeze
        @async begin
            try
                drugs = find_drugs_for_disease(query)
                
                if !isempty(drugs)
                    txt = "Found Drugs/Indications for '$query':\n\n" * join(drugs, "\n")
                    
                    # Fetch first one details
                    d1 = drugs[1]
                    details = get_drug_pubchem(d1)
                    if !isnothing(details)
                        txt *= "\n\nDetails for $d1:\n$(details["Formula"]), MW: $(details["MW"])\nLink: $(details["Link"])"
                    end
                else
                    # Try as drug
                    details = get_drug_pubchem(query)
                    if isnothing(details)
                        txt = "No results found for '$query'."
                    else
                        txt = "Drug Details for '$query':\n"
                        txt *= "CID: $(details["CID"])\nFormula: $(details["Formula"])\nLink: $(details["Link"])"
                    end
                end
                
                # Update UI on main thread
                Gtk.GLib.g_idle_add(nothing) do user_data
                    set_gtk_property!(lbl_search_res, :label, txt)
                    return false
                end
            catch e
                Gtk.GLib.g_idle_add(nothing) do user_data
                    set_gtk_property!(lbl_search_res, :label, "Error: $e")
                    return false
                end
            end
        end
    end
    
    showall(win)
    return win
end
