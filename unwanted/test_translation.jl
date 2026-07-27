
using BioSequences

try
    seq = "ATGCATGCATGC"
    dna = LongDNA{4}(seq)
    prot = translate(dna)
    println("Translation Success: ", prot)
catch e
    println("Translation Failed: ", e)
end
