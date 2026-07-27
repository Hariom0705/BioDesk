using BioSequences
# We need to make sure we are not redefining module or anything.
# Just include the core functions.
include("../src/core.jl")

println("--- DEBUG START ---")
try
    seq = "ATGC"
    println("Input: $seq")
    res, clean = analyze_dna(seq)
    println("Analysis Result: $res")
    
    println("Translating...")
    prot = translate_sequence(seq)
    println("Protein: $prot")
    
    println("Generating Reads...")
    reads, quals = generate_reads(seq, 2, 4)
    println("Reads: $reads")

catch e
    println("CAUGHT ERROR:")
    showerror(stdout, e, catch_backtrace())
    println()
end
println("--- DEBUG END ---")
