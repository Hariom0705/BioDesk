using Gtk
# using CairoMakie # DISABLING FOR STABILITY
using Cairo
using StatsBase
using Distributions
using Random

# --- CORE LOGIC DIRECT INCLUSION ---
include("../src/core.jl")

# --- GUI LOGIC DIRECT DEFINITION ---

function run_app_local()
    println("DEBUG: run_app_local started")
    try
        # Create Window
        win = GtkWindow("Mini FastQC - Julia (Standalone)", 1000, 700)
        println("DEBUG: Window created")
        
        # Main Layout: Notebook (Tabs)
        nb = GtkNotebook()
        push!(win, nb)
        
        # --- Tab 1: DNA Analysis ---
        vbox_analysis = GtkBox(:v)
        
        # Input Area
        lbl_input = GtkLabel("Enter DNA Sequence (FASTA or raw):")
        txt_input = GtkTextView()
        scroller_input = GtkScrolledWindow()
        push!(scroller_input, txt_input)
        set_gtk_property!(scroller_input, :height_request, 150)
        
        btn_analyze = GtkButton("Analyze Sequence")
        
        # Results Area
        lbl_results = GtkLabel("Results will appear here...")
        set_gtk_property!(lbl_results, :xalign, 0.0) 
        set_gtk_property!(lbl_results, :selectable, true)
        
        push!(vbox_analysis, lbl_input)
        push!(vbox_analysis, scroller_input)
        push!(vbox_analysis, btn_analyze)
        push!(vbox_analysis, GtkSeparator(:h))
        
        scroller_res = GtkScrolledWindow()
        push!(scroller_res, lbl_results)
        push!(vbox_analysis, scroller_res)
        
        set_gtk_property!(vbox_analysis, :margin, 10)
        set_gtk_property!(vbox_analysis, :spacing, 10)
        
        push!(nb, vbox_analysis, "DNA Analysis")
        
        # --- Tab 2: NGS Generation & QC ---
        vbox_qc = GtkBox(:v)
        
        # Controls
        hbox_ctrl = GtkBox(:h)
        
        lbl_nreads = GtkLabel("Num Reads:")
        ent_nreads = GtkEntry()
        set_gtk_property!(ent_nreads, :text, "1000")
        
        lbl_len = GtkLabel("Read Layout:")
        ent_len = GtkEntry()
        set_gtk_property!(ent_len, :text, "100")
        
        btn_gen = GtkButton("Generate & QC")
        
        push!(hbox_ctrl, lbl_nreads, ent_nreads, lbl_len, ent_len, btn_gen)
        set_gtk_property!(hbox_ctrl, :spacing, 5)
        
        push!(vbox_qc, hbox_ctrl)
        
        # Plots Area - Placeholder
        nb_plots = GtkNotebook()
        
        can_qual = GtkCanvas()
        can_gc = GtkCanvas()
        can_len = GtkCanvas()
        
        push!(nb_plots, can_qual, "Quality Scores")
        push!(nb_plots, can_gc, "GC Content")
        push!(nb_plots, can_len, "Read Lengths")
        
        push!(vbox_qc, nb_plots)
        
        push!(nb, vbox_qc, "NGS Simulation & QC")
        
        # --- Logic ---
        
        current_reads = String[]
        current_quals = Vector{Int}[]
        
        signal_connect(btn_analyze, "clicked") do widget
            println("Analyze Clicked")
            buffer = get_gtk_property(txt_input, :buffer, GtkTextBuffer)
            content = get_gtk_property(buffer, :text, String)
            
            if isempty(content)
                set_gtk_property!(lbl_results, :label, "Please enter a sequence.")
                return
            end
            
            res, clean = analyze_dna(content)
            prot = translate_sequence(clean)
            orfs = find_orf(clean)
            
            out_str = "Analysis Results for $(res["Len"]) bp:\n"
            out_str *= "GC: $(res["GC"])%\n"
            out_str *= "Protein: $(length(prot) > 50 ? prot[1:50]*"..." : prot)\n"
            
            set_gtk_property!(lbl_results, :label, out_str)
        end
        
        signal_connect(btn_gen, "clicked") do widget
            println("Generate Clicked")
            buffer = get_gtk_property(txt_input, :buffer, GtkTextBuffer)
            content = get_gtk_property(buffer, :text, String)
             if isempty(content)
                msg = GtkMessageDialog(win, 0, 2, 2, "Please enter a DNA sequence first.")
                run(msg); destroy(msg); return
            end
            
            n_r = parse(Int, get_gtk_property(ent_nreads, :text, String))
            len_r = parse(Int, get_gtk_property(ent_len, :text, String))
            
            reads, quals = generate_reads(content, n_r, len_r)
            
            msg = GtkMessageDialog(win, 0, 2, 1, "Generated $(length(reads)) reads! (Plots disabled)")
            run(msg); destroy(msg)
        end
        
        showall(win)
        return win
    catch e
        println("ERROR in run_app: ")
        showerror(stdout, e, catch_backtrace())
        return nothing
    end
end

println("Starting Standalone App...")
win = run_app_local()
println("Local app returned.")

if !isinteractive()
    if win !== nothing
        c = Condition()
        signal_connect(win, "destroy") do widget
            println("Destroyed")
            notify(c)
        end
        try
            wait(c)
            println("Exiting cleanly.")
        catch e
             if e isa InterruptException
                println("Interrupted.")
            else
                rethrow(e)
            end
        end
    else
        println("Window was null, exiting.")
    end
end
