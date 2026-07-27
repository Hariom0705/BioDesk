module BlastLocal

using BioSequences
using DataFrames
using CSV
using JSON

export run_blast_local

"""
    run_blast_local(input_seq::AbstractString)

Performs a local BLASTN search using CLI.
1. Detects if input is FASTA or Raw.
2. Validates sequence using BioSequences.
3. Runs `blastn -db nt ... -outfmt 6`.
4. Parses output into a DataFrame.
5. Returns the top hit details as a Dict.
"""
function run_blast_local(input_seq::AbstractString)
    # 1. Prepare Input
    clean_seq = strip(input_seq)
    is_fasta = startswith(clean_seq, ">")
    
    query_str = ""
    if is_fasta
        query_str = clean_seq
    else
        # Validate logic: Try converting to LongDNA to check for invalid chars
        # (BioSequences will throw if invalid, which is good for strictness, 
        #  but we might want to be lenient and just clean it).
        # Remove whitespace/newlines for raw seq
        raw = replace(clean_seq, r"\s+" => "")
        try
            # strict validation using BioSequences
            dna = LongDNA{4}(raw) 
            query_str = ">QuerySequence\n$raw"
        catch e
            return Dict("error" => "Invalid DNA Sequence characters detected.")
        end
    end

    # 2. Run BLAST
    # Output Format 6 Columns: 
    # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle
    # We add 'stitle' to get the description (Gene Name / Organism)
    cmd = `blastn -db nt -remote -outfmt "6 qseqid sseqid pident length evalue bitscore stitle" -max_target_seqs 5`
    
    # println("Running BLAST command...")
    
    try
        # Write query to stdin, read stdout
        io_in = IOBuffer()
        write(io_in, query_str)
        seekstart(io_in)
        
        io_out = IOBuffer()
        
        # Use open() pipeline to write stdin
        process = open(cmd, "r+")
        write(process, query_str)
        close(process.in) # Close stdin to signal EOF
        
        output = read(process, String)
        # close(process) # 'read' closes it usually?
        
        if isempty(output)
            return Dict("error" => "No output from BLAST (or no hits).")
        end
        
        # 3. Parse into DataFrame
        # Columns must match outfmt string
        header = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "stitle"]
        
        df = CSV.read(IOBuffer(output), DataFrame; header=header, delim='\t')
        
        if nrow(df) == 0
            return Dict("error" => "No hits found.")
        end
        
        # 4. Extract Top Hit
        top = df[1, :]
        
        # Parse 'stitle' for organism/gene
        # Format usually: "Organism name gene name..."
        desc = top.stitle
        
        return Dict(
            "Accession" => top.sseqid,
            "Description" => desc,
            "EValue" => top.evalue,
            "Identity" => top.pident,
            "BitScore" => top.bitscore,
            "raw_dataframe" => df # For debugging if needed
        )
        
    catch e
        return Dict("error" => "BLAST execution failed: $e")
    end
end

end
