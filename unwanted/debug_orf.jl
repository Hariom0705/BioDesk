include("../src/core.jl")

println("Testing ORF Finder...")

# Test Case 1: Simple short ORF
# ATG (Start), CGT (Arg), TAA (Stop) -> ATGCGTTAA
seq1 = "ATGCGTTAA" 
orfs1 = find_orf(seq1)
println("Seq1: $seq1")
println("ORFs: $orfs1")
if !isempty(orfs1) && orfs1[1] == (1, 9, 9)
    println("PASS: Found simple ORF.")
else
    println("FAIL: Did not find simple ORF.")
end

# Test Case 2: Frame Shift
# A ATGCGTTAA (Start at 2)
seq2 = "AATGCGTTAA"
orfs2 = find_orf(seq2)
println("\nSeq2: $seq2")
println("ORFs: $orfs2")
if !isempty(orfs2) && orfs2[1][1] == 2
    println("PASS: Found shifted ORF.")
else
     println("FAIL: Did not find shifted ORF.")
end

# Test Case 3: No Stop
seq3 = "ATGCGT" 
orfs3 = find_orf(seq3)
println("\nSeq3: $seq3")
println("ORFs: $orfs3")
if isempty(orfs3)
    println("PASS: Correctly found no ORF (no stop).")
else
    println("FAIL: Found fake ORF?")
end
