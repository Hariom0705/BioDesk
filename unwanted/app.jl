using GenieFramework
using Genie.Renderer.Html
@genietools

# Include core logic
include("../src/core.jl")
# Include plots logic for helper functions
include("../src/plots.jl")

# We need to bridge Makie plots to UI.
# GenieFramework supports `q-img` src = "data:image/png;base64,..."
using Base64
using CairoMakie

function figure_to_base64(fig)
    # io = IOBuffer()
    # save({io, format=:png}, fig) 
    
    # Use temp file approach
    path = tempname() * ".png"
    save(path, fig)
    data = read(path)
    rm(path, force=true)
    return "data:image/png;base64," * base64encode(data)
end

@app begin
    @in input_dna = "ATGC"
    @in num_reads = 1000
    @in read_len = 100
    
    @out analysis_output = "Results will appear here..."
    @out plot_qual_url = ""
    @out plot_gc_url = ""
    @out plot_len_url = ""
    
    @onchange input_dna begin
        # Auto-analyze when input changes? Or button? 
        # Let's do a reactive UI where we have a button or just updates.
        # For simplicity, let's make it reactive on button, but Stipple is reactive.
        # Let's add a trigger for analysis.
    end
    
    @in analyze_btn = false
    @onchange analyze_btn begin
        if analyze_btn
            res, clean = analyze_dna(input_dna)
            prot = translate_sequence(clean)
            orfs = find_orf(clean)
            
            s = "<b>Analysis Results:</b><br>"
            s *= "Length: $(res["Len"]) bp<br>"
            s *= "GC Content: $(res["GC"])%<br>"
            s *= "Translation: $(length(prot) > 50 ? prot[1:50]*"..." : prot)<br>"
            analysis_output = s
            analyze_btn = false
        end
    end
    
    @in gen_btn = false
    @onchange gen_btn begin
        if gen_btn
            reads, quals = generate_reads(input_dna, num_reads, read_len)
            
            if !isempty(reads)
                # Generate Plots
                # Qual
                fig_q = plot_read_quality(quals, read_len)
                plot_qual_url = figure_to_base64(fig_q)
                
                # GC
                fig_g = plot_gc_content(reads)
                plot_gc_url = figure_to_base64(fig_g)
                
                # Len
                fig_l = plot_read_lengths(reads)
                plot_len_url = figure_to_base64(fig_l)
            end
            
            gen_btn = false
        end
    end
end

ui() = [
    h1("Mini FastQC - Web")
    
    row([
        cell(class="st-module", [
            h4("1. DNA Input")
            textfield("Sequence", :input_dna, type="textarea", rows=5)
            btn("Analyze", @click("analyze_btn = true"))
            p(Genie.Renderer.Html.div(v__html=:analysis_output))
        ])
        
        cell(class="st-module", [
            h4("2. NGS Simulation")
            textfield("Number of Reads", :num_reads, type="number")
            textfield("Read Length", :read_len, type="number")
            btn("Generate & QC", @click("gen_btn = true"))
        ])
    ])
    
    row([
        cell(class="st-module", [
            h4("Quality Scores")
            imageview(src=:plot_qual_url, style="width:100%")
        ])
        cell(class="st-module", [
            h4("GC Content")
            imageview(src=:plot_gc_url, style="width:100%")
        ])
    ])
]

# Standard Genie Launch
@page("/", ui)
up(8000, async=false) 
