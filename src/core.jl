using BioSequences
using StatsBase
using Distributions
using Random

"""
    analyze_dna(sequence_str::String)

Returns a dictionary with nucleotide counts and GC content.
Handles both Raw DNA and Single-Sequence FASTA (strips header).
"""
function analyze_dna(sequence_str::AbstractString)
    input = stripped(sequence_str)
    
    # Handle FASTA: If starts with '>', remove first line
    if startswith(input, ">")
        # Split into lines
        lines_arr = split(input, '\n')
        # Filter out the first line if it is the header
        if length(lines_arr) > 0 && startswith(strip(lines_arr[1]), ">")
            # Join the rest
            input = join(lines_arr[2:end], "")
        end
    end

    # Sanitize input: remove newlines/whitespace, uppercase
    clean_seq = uppercase(replace(input, r"\s+" => ""))
    
    # Check for empty
    if isempty(clean_seq)
        return Dict("A"=>0, "T"=>0, "G"=>0, "C"=>0, "GC"=>0.0, "Len"=>0), ""
    end

    # Create LongDNA
    seq = LongDNA{4}(clean_seq)
    
    count_A = count(x -> x == DNA_A, seq)
    count_T = count(x -> x == DNA_T, seq)
    count_G = count(x -> x == DNA_G, seq)
    count_C = count(x -> x == DNA_C, seq)
    
    len = length(seq)
    gc_percent = len > 0 ? ((count_G + count_C) / len) * 100 : 0.0
    
    results = Dict(
        "A" => count_A,
        "T" => count_T,
        "G" => count_G,
        "C" => count_C,
        "GC" => round(gc_percent, digits=2),
        "Len" => len
    )
    
    return results, clean_seq
end

# Helper
stripped(s) = strip(s)

"""
    translate_sequence(sequence_str::String)

Translates DNA to Protein. Returns the protein sequence string.
"""
function translate_sequence(sequence_str::String)
    clean_seq = uppercase(replace(sequence_str, r"\s+" => ""))
    if isempty(clean_seq)
        return ""
    end
    
    try
        # BioSequences translate requires BioSequence
        dna = LongDNA{4}(clean_seq)
        prot = translate(dna)
        return String(prot)
    catch e
        return "Error in translation: " * string(e)
    end
end

"""
    find_orf(sequence_str::String)

Simple ORF finder: looks for start codon (ATG) and stop codons.
Returns a list of detected ORFs (start_index, end_index, length).
"""
function find_orf(sequence_str::String)
    clean_seq = uppercase(replace(sequence_str, r"\s+" => ""))
    dna = LongDNA{4}(clean_seq)
    
    orfs = []
    len = length(dna)
    
    # Naive search for ATG
    # This is a simplified educational implementation
    # A real tool would use BioSequences' find_orfs or similar if available/robust
    
    # We will just scan for ATG and the nearest in-frame STOP
    # This is O(N^2) worst case but fine for demo
    
    starts = findall(ExactSearchQuery(LongDNA{4}("ATG")), dna)
    
    if isempty(starts)
         return Any[] # Caller should handle "No Start Codon"
    end
    
    for start_idx in starts
        # Search for stop codon in frame
        # Stop codons: TAA, TAG, TGA
        found_stop = false
        for i in (first(start_idx)+3):3:len-2
            codon = dna[i:i+2]
            if codon == LongDNA{4}("TAA") || codon == LongDNA{4}("TAG") || codon == LongDNA{4}("TGA")
                push!(orfs, (first(start_idx), i+2, (i+2 - first(start_idx) + 1)))
                found_stop = true
                break
            end
        end
    end
    
    # Sort by length descending
    sort!(orfs, by = x -> x[3], rev=true)
    
    return orfs
end

"""
    generate_reads(sequence_str::String, n_reads::Int, read_len::Int)

Simulates FASTQ reads from the reference sequence with errors and quality scores.
Returns a tuple (reads, quality_scores_phred).
"""
function generate_reads(sequence_str::String, n_reads::Int, read_len::Int)
    clean_seq = uppercase(replace(sequence_str, r"\s+" => ""))
    if length(clean_seq) < read_len
        # If sequence is too short, just repeat it or padding? 
        # For simplicity, we just return empty if valid seq is impossible
        return [], []
    end
    
    dna = LongDNA{4}(clean_seq)
    seq_len = length(dna)
    
    reads = Vector{String}(undef, n_reads)
    quals = Vector{Vector{Int}}(undef, n_reads)
    
    # Error definition: Phred scores 0-40.
    # We simulate a typical Illumina profile: high quality at start, dropping at end.
    
    for i in 1:n_reads
        # Pick random start pos
        start_pos = rand(1:(seq_len - read_len + 1))
        fragment = dna[start_pos : start_pos + read_len - 1]
        
        # Introduce errors and generate quality
        # Probability of error increases with position
        
        current_read_chars = Vector{Char}(undef, read_len)
        current_quals = Vector{Int}(undef, read_len)
        
        for p in 1:read_len
            # Base quality drops as p increases
            # Mean quality 35 at start, 25 at end
            mean_q = 35.0 - (10.0 * (p / read_len))
            q_score = round(Int, rand(Normal(mean_q, 5.0)))
            q_score = clamp(q_score, 2, 40) # Clamp between 2 and 40
            
            current_quals[p] = q_score
            
            # Error probability P = 10^(-Q/10)
            p_err = 10.0 ^ (-q_score / 10.0)
            
            nt = fragment[p]
            if rand() < p_err
                # Mutate
                w = rand(1:3)
                if nt == DNA_A
                    current_read_chars[p] = (w==1 ? 'T' : (w==2 ? 'G' : 'C'))
                elseif nt == DNA_T
                    current_read_chars[p] = (w==1 ? 'A' : (w==2 ? 'G' : 'C'))
                elseif nt == DNA_G
                    current_read_chars[p] = (w==1 ? 'A' : (w==2 ? 'T' : 'C'))
                else # C
                    current_read_chars[p] = (w==1 ? 'A' : (w==2 ? 'T' : 'G'))
                end
            else
                current_read_chars[p] = Char(nt)
            end
        end
        
        reads[i] = String(current_read_chars)
        quals[i] = current_quals
    end
    
    return reads, quals
end

"""
    calculate_gc_skew(sequence_str::AbstractString; window::Int=100, step::Int=10)

Calculates GC Skew (G-C)/(G+C) across the sequence in sliding windows.
Returns vectors for x (positions) and y (skew values).
"""
function calculate_gc_skew(sequence_str::AbstractString; window::Int=0, step::Int=0)
    clean_seq = uppercase(replace(sequence_str, r"\s+" => ""))
    len = length(clean_seq)
    
    # Auto-adjust window/step if 0
    if window == 0
        window = max(10, div(len, 20)) # 5% of length
    end
    if step == 0
        step = max(1, div(window, 2)) # Half overlap
    end
    
    x_pos = Int[]
    y_skew = Float64[]
    
    # Sliding window
    for i in 1:step:(len - window + 1)
        sub = view(clean_seq, i:(i+window-1))
        
        g = count(x -> x == 'G', sub)
        c = count(x -> x == 'C', sub)
        
        skew = (g + c) > 0 ? (g - c) / (g + c) : 0.0
        
        push!(x_pos, i + div(window, 2)) # Center
        push!(y_skew, skew)
    end
    
    # If sequence is smaller than window, plain calc
    if isempty(x_pos) && len > 0
        g = count(x -> x == 'G', clean_seq)
        c = count(x -> x == 'C', clean_seq)
        skew = (g+c)>0 ? (g-c)/(g+c) : 0.0
        return [div(len,2)], [skew]
    end
    
    return x_pos, y_skew
end

# Common Restriction Enzymes
const RESTRICTION_ENZYMES = Dict(
    "EcoRI" => "GAATTC",
    "BamHI" => "GGATCC",
    "HindIII" => "AAGCTT",
    "NotI" => "GCGGCCGC",
    "XhoI" => "CTCGAG",
    "AluI" => "AGCT",
    "SmaI" => "CCCGGG",
    "BglII" => "AGATCT",
    "ClaI" => "ATCGAT",
    "EcoRV" => "GATATC",
    "HaeIII" => "GGCC",
    "KpnI" => "GGTACC",
    "MluI" => "ACGCGT",
    "NcoI" => "CCATGG",
    "NdeI" => "CATATG",
    "NheI" => "GCTAGC",
    "PstI" => "CTGCAG",
    "SacI" => "GAGCTC",
    "SalI" => "GTCGAC",
    "SpeI" => "ACTAGT",
    "SphI" => "GCATGC",
    "StuI" => "AGGCCT",
    "XbaI" => "TCTAGA"
)

"""
    find_restriction_sites(dna::AbstractString)

Finds sites for common restriction enzymes.
Returns list of tuples: (EnzymeName, Position, SiteSeq)
"""
function find_restriction_sites(dna::AbstractString)
    sites = []
    clean_dna = uppercase(dna)
    
    for (name, site_seq) in RESTRICTION_ENZYMES
        # findall returns ranges
        matches = findall(site_seq, clean_dna)
        for m in matches
            push!(sites, (name, first(m), site_seq))
        end
    end
    
    # Sort by position
    sort!(sites, by = x -> x[2])
    return sites
end

"""
    suggest_primer(dna::AbstractString, pos::Int; len::Int=20)

Generates a forward primer sequence (5'->3') covering the restriction site.
Typically used for sequencing or cloning verification.
"""
function suggest_primer(dna::AbstractString, pos::Int; len::Int=20)
    # Arbitrary design: Start 5bp upstream of the site to bracket it
    # P = Pos of site start.
    # Start primer at P - 5.
    
    s_idx = max(1, pos - 5)
    e_idx = min(length(dna), s_idx + len - 1)
    
    # If we hit end of dna, shift start back
    if (e_idx - s_idx + 1) < len
        s_idx = max(1, e_idx - len + 1)
    end
    
    return dna[s_idx:e_idx]
end
