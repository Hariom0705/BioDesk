using Statistics
using StatsBase
using HTTP
using JSON
using Unicode

# Explicitly include source files
include("../src/core.jl")
include("../src/ncbi_pdb.jl")
include("../src/drug_api.jl")

# Conditional Loading of Plotting
const PLOTTING_AVAILABLE = Ref(false)
try
    import CairoMakie
    CairoMakie.activate!(type="png")
    include("../src/plots.jl")
    PLOTTING_AVAILABLE[] = true
    println("Plotting libraries loaded.")
catch e
    println("[Warning] Plotting disabled.")
    global plot_nucleotide_composition(args...) = nothing
    global plot_gc_skew(args...) = nothing
    global plot_read_quality(args...) = nothing
    global plot_gc_content(args...) = nothing
    global plot_read_lengths(args...) = nothing
    global save(path, fig) = println("[Mock] Save $path")
end

function clear_screen()
    try
        run(`cmd /c cls`)
    catch
        println("\n\n")
    end
end

function run_cli()
    while true
        # clear_screen() # Optional: clearing screen can hide error messages from previous iteration
        println("\n=========================================")
        println("      Mini FastQC - CLI Mode")
        println("      (Robust Offline Version)")
        println("=========================================")
        println("1. Analyze DNA Sequence")
        println("2. Simulate NGS Reads & QC (Generates Plots)")
        println("3. Disease & Drug Search (OpenFDA/PubChem)")
        println("4. Exit")
        println("-----------------------------------------")
        print("Select option (1-4): ")
        
        opt = strip(readline())
        
        if opt == "1"
            println("\n[Tip: You can paste raw sequence or a file path]")
            print("Enter DNA Sequence: ")
            input = strip(readline())
            
            # Check if file
            if isfile(input)
                 println("Reading from file...")
                 input = read(input, String)
            end
            
            seq_name = "Input Sequence"
            if startswith(input, ">")
                 lines = split(input, "\n")
                 seq_name = strip(lines[1][2:end])
                 input = join(lines[2:end])
                 input = replace(input, r"\s+" => "")
            end
            println("Processing: $seq_name")
            
            if isempty(input)
                println("Error: Empty input.")
            else
                try
                    res, clean = analyze_dna(input)
                    prot = translate_sequence(clean)
                    
                    println("\n--- Analysis Results ---")
                    println("Length: $(res["Len"]) bp")
                    println("GC Content: $(round(res["GC"], digits=2))%")
                    println("Base Counts: A=$(res["A"]), T=$(res["T"]), G=$(res["G"]), C=$(res["C"])")
                    println("\nTranslation (first 100 AA):")
                    println(length(prot) > 100 ? prot[1:100] * "..." : prot)
                    println("------------------------\n")
                    
                    try
                         println("Generating Nucleotide Plot...")
                         p_nuc = plot_nucleotide_composition(res)
                         
                         println("Calculating GC Skew...")
                         sx, sy = calculate_gc_skew(input)
                         p_skew = plot_gc_skew(sx, sy)
                         
                         t = Int(round(time()))
                         out_dir = joinpath("output", "analysis_$t")
                         mkpath(out_dir)
                         
                         save(joinpath(out_dir, "nucleotide_dist.png"), p_nuc)
                         save(joinpath(out_dir, "gc_skew.png"), p_skew)
                         
                         println("Plots (Nucleotide, GC Skew) saved to $out_dir")
                         run(`explorer $(replace(out_dir, "/" => "\\"))`)
                    catch e
                         println("Plotting failed: $e")
                    end
                    
                    println("\nDetecting Restriction Sites...")
                    re_sites = find_restriction_sites(input)
                    
                    if isempty(re_sites)
                        println("No common restriction sites found (EcoRI, BamHI, HindIII, NotI, XhoI, AluI).")
                    else
                        println("Found $(length(re_sites)) sites:")
                        println(rpad("Enzyme",10) * rpad("Pos",8) * rpad("Site",10) * "Suggested Primer (20nt)")
                        println("-"^60)
                        for (name, pos, site) in re_sites
                            primer = suggest_primer(input, pos)
                            println(rpad(name,10) * rpad(string(pos),8) * rpad(site,10) * primer)
                        end
                    end
                    
                    println("\nPerform Deep Scan (BLAST Identity + PDB Structure)? (y/n)")
                    if readline() == "y"
                        println("\n--- Step 1: Identifying Gene (BLASTn vs nt) ---")
                        hits_n = run_blast(clean, "blastn", "nt")
                        if isempty(hits_n)
                            println("No significant gene matches found.")
                        else
                            println("\nTop 5 Nucleotide Matches:")
                            println(rpad("#", 4) * rpad("Accession", 15) * rpad("Match", 10) * "Description")
                            println("-"^80)
                            
                            for i in 1:min(5, length(hits_n))
                                h = hits_n[i]
                                acc = h["description"][1]["accession"]
                                title = get(h["description"][1], "title", "Unknown")
                                if length(title) > 45; title = title[1:42] * "..."; end
                                
                                hsp = h["hsps"][1]
                                pct = round(hsp["identity"] / hsp["align_len"] * 100, digits=1)
                                
                                url = "https://www.ncbi.nlm.nih.gov/nuccore/$acc"
                                
                                println(rpad("$i.", 4) * rpad(acc, 15) * rpad("$pct%", 10) * title)
                                println("    Link: $url")
                            end
                        end
                        
                        println("\n--- Step 2: Finding Protein Structure (BLASTx vs pdb) ---")
                        hits_p = run_blast(clean, "blastx", "pdb")
                        if isempty(hits_p)
                            println("No structures found in PDB.")
                        else
                             println("\nTop 5 Protein Structure Matches:")
                             println(rpad("#", 4) * rpad("PDB ID", 15) * rpad("Match", 10) * "Description")
                             println("-"^80)
                             
                             for i in 1:min(5, length(hits_p))
                                 h = hits_p[i]
                                 acc = h["description"][1]["accession"]
                                 clean_acc = split(acc, "_")[1] # 4INS_A -> 4INS
                                 title = get(h["description"][1], "title", "Unknown")
                                 if length(title) > 45; title = title[1:42] * "..."; end
                                 
                                 hsp = h["hsps"][1]
                                 pct = round(hsp["identity"] / hsp["align_len"] * 100, digits=1)
                                 
                                 url = "https://www.rcsb.org/structure/$clean_acc"
                                 
                                 println(rpad("$i.", 4) * rpad(acc, 15) * rpad("$pct%", 10) * title)
                                 println("    Link: $url")
                             end
                             
                             # Process logic for TOP hit only
                             println("\n--- Fetching Details for Top Hit ---")
                             top_p = hits_p[1]
                             acc = top_p["description"][1]["accession"]
                             details = get_pdb_details(acc)
                             
                             if isnothing(details)
                                 println("Detailed PDB info unavailable for $acc")
                             else
                                 println("\nTop Structure Hit:")
                                 println("Protein Name: $(details["Title"])")
                                 println("PDB ID:       $acc")
                                 println("Method:       $(details["Method"])")
                                 println("Resolution:   $(details["Resolution"])")
                                 println("FASTA Seq:    $(details["FastaLink"])")
                                 println("2D Structure: $(details["Image"])")
                                 
                                 println("\n(Downloading PDB & opening links...)")
                                 try
                                     run(`cmd /c start $(details["Image"])`)
                                     run(`cmd /c start $(details["FastaLink"])`)
                                 catch
                                 end
                             end
                             
                             t = Int(round(time()))
                             out_dir = joinpath("output", "structure_$t")
                             mkpath(out_dir)
                             path = download_pdb_file(acc, out_dir)
                             if !isnothing(path)
                                 println("Structure saved to: $path")
                                 run(`explorer $(replace(out_dir, "/" => "\\"))`)
                             end
                        end
                    end
                    
                catch e
                    println("\nError: Invalid input or processing error: $e")
                end
            end
            println("Press Enter to continue...")
            readline()
            
        elseif opt == "2"
            println("\n[Tip: Paste raw sequence, file path, or type 'sample' to use test data]")
            print("Enter DNA Sequence: ")
            input = strip(readline())
            
            if input == "sample"
                println("Loading synthetic sample data (2kb random DNA)...")
                input = join([rand("ATGC") for _ in 1:2000])
            elseif isfile(input)
                 input = read(input, String)
                 if startswith(input, ">")
                     lines = split(input, "\n")
                     input = join(lines[2:end])
                     input = replace(input, r"\s+" => "")
                 end
            end
            
            # ... Simulation Logic ...
            if isempty(input)
                println("Error: Empty input.")
            else
                print("Number of Reads (default 1000): ")
                nr_str = readline()
                nr = isempty(nr_str) ? 1000 : tryparse(Int, nr_str)
                if isnothing(nr); nr = 1000; end
                
                print("Read Length (default 100): ")
                rl_str = readline()
                rl = isempty(rl_str) ? 100 : tryparse(Int, rl_str)
                if isnothing(rl); rl = 100; end
                
                try
                    reads, quals = generate_reads(input, nr, rl)
                    if isempty(reads)
                        println("Generation failed (Input shorter than read length?)")
                    else
                        t = Int(round(time()))
                        out_dir = joinpath("output", "run_$t")
                        mkpath(out_dir)
                        p1 = plot_read_quality(quals, rl); save(joinpath(out_dir, "quality.png"), p1)
                        p2 = plot_gc_content(reads); save(joinpath(out_dir, "gc_content.png"), p2)
                        p3 = plot_read_lengths(reads); save(joinpath(out_dir, "read_lengths.png"), p3)
                        println("Plots saved cleanly to $out_dir")
                        try; run(`explorer $(replace(out_dir, "/" => "\\"))`); catch; end
                    end
                catch e
                    println("Simulation error: $e")
                end
            end
            println("Press Enter to continue...")
            readline()
            
        elseif opt == "3"
             # WRAPPED IN TRY CATCH
             try
                println("\n--- Disease & Drug Search ---")
                println("(Powered by OpenFDA & PubChem)")
                
                print("Enter Disease (to find drugs) OR Drug Name: ")
                query = strip(readline())
                
                if isempty(query)
                    println("Error: Empty input.")
                else
                    # 1. Try OpenFDA (Disease Search)
                    println("Queries OpenFDA for indications...")
                    drugs = find_drugs_for_disease(query)
                    
                    selected_drug = nothing
                    
                    if !isempty(drugs)
                        println("\nFound suitable drugs (via OpenFDA):")
                        for (i, d) in enumerate(drugs)
                            println("$i. $d")
                        end
                        println("$((length(drugs)+1)). None of these (Search '$query' as Drug directly)")
                        
                        print("\nSelect a Drug (1-$(length(drugs)+1)): ")
                        idx_str = readline()
                        idx = tryparse(Int, idx_str)
                        
                        if !isnothing(idx) && 1 <= idx <= length(drugs)
                            selected_drug = drugs[idx]
                        elseif idx == length(drugs) + 1
                            selected_drug = query # Fallback
                        end
                    else
                        println("No specific disease indications found. Trying query as a Drug Name directly...")
                        selected_drug = query
                    end
                    
                    # 2. Fetch Details via PubChem
                    if !isnothing(selected_drug)
                        println("Fetching details for '$selected_drug' from PubChem...")
                        details = get_drug_pubchem(selected_drug)
                        
                        if isnothing(details)
                            println("Could not find '$selected_drug' in PubChem.")
                            println("Check spelling or try a more specific chemical name.")
                        else
                            println("\n--- Drug Details ---")
                            println("Name:      $selected_drug")
                            println("CID:       $(details["CID"])")
                            println("Formula:   $(details["Formula"])")
                            println("Mol. Wt:   $(details["MW"]) g/mol")
                            println("\n--- Links ---")
                            println("PubChem:   $(details["Link"])")
                            println("Safety:    $(details["ToxLink"])")
                            
                            println("\n(Opening links...)")
                            try
                                run(`cmd /c start $(details["Image"])`)
                                run(`cmd /c start $(details["Link"])`)
                                run(`cmd /c start $(details["ToxLink"])`)
                            catch
                            end
                        end
                    end
                end
             catch e
                 println("Error in Search: $e")
             end
             println("\nPress Enter to continue...")
             readline()
             
        elseif opt == "4"
            println("Exiting.")
            exit()
        else
            println("Invalid option.")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    try
        run_cli()
    catch e
        if e isa InterruptException
            println("\nExiting.")
        else
            rethrow(e)
        end
    end
end
