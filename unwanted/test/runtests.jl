using Test
using BioSequences

include("../src/core.jl")

@testset "MiniFastQC Core Logic" begin

    @testset "DNA Analysis" begin
        seq = "ATGC"
        res, clean = analyze_dna(seq)
        @test clean == "ATGC"
        @test res["A"] == 1
        @test res["T"] == 1
        @test res["G"] == 1
        @test res["C"] == 1
        @test res["Len"] == 4
        @test res["GC"] == 50.0

        # Empty
        res, clean = analyze_dna("")
        @test res["Len"] == 0
    end

    @testset "Translation" begin
        # ATG -> Met (M)
        seq = "ATG"
        prot = translate_sequence(seq)
        @test prot == "M"
        
        # Stop
        seq = "TAA"
        prot = translate_sequence(seq)
        @test prot == "*"
    end

    @testset "ORF Finding" begin
        # simple ATG ... TAA
        seq = "AAATGCCTTAAGGG" 
        # Indices: 123 456 789 012 345
        #          AAA TGC CTT AAG GG
        #          AAA M   P   *
        # ATG at 3 (if 1-based, wait.. "A" is 1. "A" is 2. "A" is 3. "T" is 4. "G" is 5.)
        # Correct: A(1)A(2)A(3)T(4)G(5)C(6)C(7)T(8)T(9)A(10)A(11)G(12)G(13)G(14)
        # ATG starts at 3? No.
        # "A" "A" "A" "T" "G"
        # 1   2   3   4   5
        # Wait, ATG is at 3,4,5.
        # Let's check my manual parsing logic.
        
        # My implementation:
        # starts = findall("ATG", dna)
        # If seq = "AAATGCCTTAAGGG"
        # DNA:     A A A T G C C T T A A G G G
        # Idx:     1 2 3 4 5 6 7 8 9 0 1 2 3 4
        # ATG at 3..5.
        # Stop TAA at 10..12?
        # 3 (A), 4 (T), 5 (G) -> codon 1
        # 6 (C), 7 (C), 8 (T) -> codon 2
        # 9 (T), 10(A), 11(A) -> codon 3 ?? 
        # Wait: 3+3 = 6. 6+3=9. 
        # i=3. codon at 3:3+2 (3,4,5).
        # next check: i=6. codon at 6:8.
        # next check: i=9. codon at 9:11 -> TAA. FOUND.
        # So ORF is 3 to 11. Length 9.
        
        orfs = find_orf("AAATGCCTTAAGGG")
        @show orfs
        @test length(orfs) >= 1
        # Check first ORF
        # (start, end, len)
        @test orfs[1][1] == 3
        
        # Check actual length calculation in logic vs mental model
        # Logic: push!(orfs, (start, i+2, (i+2 - start + 1)))
        # End is 11. Start is 3. Len = 11 - 3 + 1 = 9. Correct.
    end
    
    @testset "Read Generation" begin
        seq = "ATGC" ^ 50 # 200 bp
        reads, quals = generate_reads(seq, 10, 50)
        
        @test length(reads) == 10
        @test length(quals) == 10
        @test length(reads[1]) == 50
        @test length(quals[1]) == 50
    end

end
