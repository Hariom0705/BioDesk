using HTTP
using JSON

# Load configuration if available
const CONFIG_PATH = joinpath(@__DIR__, "..", "config.jl")
if isfile(CONFIG_PATH)
    include(CONFIG_PATH)
else
    if !isdefined(@__MODULE__, :NCBI_API_KEY)
        const NCBI_API_KEY = "YOUR_NCBI_API_KEY"
    end
end

"""
    run_blast(query_seq::String, program::String, db::String)

Runs a BLAST search and returns the top hits.
program: "blastn" (nucleotide) or "blastx" (translated vs protein).
db: "nt" (nucleotide collection) or "pdb" (protein data bank).
"""
function run_blast(query_seq::String, program::String, db::String)
    try
        println("  [BLAST] Submitting $program job against '$db'...")
        res_post = HTTP.post("https://blast.ncbi.nlm.nih.gov/Blast.cgi", 
            ["Content-Type" => "application/x-www-form-urlencoded"],
            "CMD=Put&PROGRAM=$program&DATABASE=$db&QUERY=$query_seq&FORMAT_TYPE=JSON2&api_key=$NCBI_API_KEY"
        )
        
        # Extract RID
        rid_match = match(r"RID = (\w+)", String(res_post.body))
        if isnothing(rid_match)
             println("  [Error] Could not get Job ID (RID).")
             return []
        end
        rid = rid_match[1]
        println("  [BLAST] Job ID: $rid. Waiting...",)
        
        # Poll with timeout
        start_time = time()
        while (time() - start_time) < 90 # 90s timeout
            sleep(5)
            res_status = HTTP.get("https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID=$rid&api_key=$NCBI_API_KEY")
            body = String(res_status.body)
            
            # Print status for debug
            if contains(body, "Status=READY")
                 println(" [READY]")
                 break
            elseif contains(body, "Status=WAITING")
                 print(".")
            elseif contains(body, "Status=FAILED") || contains(body, "Status=UNKNOWN")
                 println("\n  [Error] BLAST Search Failed. Status: $body")
                 return []
            else
                 print("?")
            end
        end
        
        if (time() - start_time) >= 90
            println("\n  [Error] BLAST Request Timed out (90s). NCBI might be busy.")
            return []
        end
        
        println("\n  [BLAST] retrieving results...")
        
        # Get Results
        res_json = HTTP.get("https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=JSON2&RID=$rid&api_key=$NCBI_API_KEY")
        body_raw = res_json.body
        
        json_str = ""
        # Check for ZIP signature (PK followed by 0x03 0x04)
        if length(body_raw) > 4 && body_raw[1] == 0x50 && body_raw[2] == 0x4b
             println("  [BLAST] Received ZIP response. Unzipping...")
             zip_path = "temp_blast.zip"
             extract_dir = "temp_blast_extract"
             rm(extract_dir, force=true, recursive=true) # Clean prev
             write(zip_path, body_raw)
             mkpath(extract_dir)
             
             # Unzip using PowerShell (Windows)
             try
                 # Use -Force and wait
                 cmd = `powershell -NoProfile -Command "Expand-Archive -Path '$zip_path' -DestinationPath '$extract_dir' -Force"`
                 run(cmd)
                 
                 # Find JSON file
                 files = readdir(extract_dir)
                 json_files = filter(x -> endswith(x, ".json") || endswith(x, ".JSON"), files)
                 
                 if !isempty(json_files)
                     target = joinpath(extract_dir, json_files[1])
                     println("  [BLAST] Parsed: $target")
                     json_str = read(target, String)
                 else
                     println("  [Error] Unzip successful but no JSON found in: $extract_dir. Files: $files")
                     return []
                 end
             catch e
                 println("  [Error] Unzip failed: $e")
                 return []
             end
        else
             json_str = String(body_raw)
        end

        data = JSON.parse(json_str)
        
        if haskey(data, "BlastOutput2")
             return data["BlastOutput2"][1]["report"]["results"]["search"]["hits"]
        end
        return []
    catch e
        println("  [Error] BLAST failed: $e")
        return []
    end
end

"""
    get_pdb_details(pdb_id::String)

Fetches Title, Resolution, Method, and Image URL.
"""
function get_pdb_details(pdb_id::String)
    try
        clean_id = uppercase(split(pdb_id, "_")[1]) # E.g. 4INS from 4INS_A
        
        url = "https://data.rcsb.org/rest/v1/core/entry/$clean_id"
        res = HTTP.get(url)
        data = JSON.parse(String(res.body))
        
        # Basic Info
        title = get(data["struct"], "title", "Unknown Title")
        title = lowercase(title) |> titlecase
        
        # Method
        method = "Unknown"
        if haskey(data, "exptl") && !isempty(data["exptl"])
            method = get(data["exptl"][1], "method", "Unknown")
        end
        
        # Resolution
        resolution = "N/A"
        if haskey(data, "rcsb_entry_info") && haskey(data["rcsb_entry_info"], "resolution_combined")
             res_list = data["rcsb_entry_info"]["resolution_combined"]
             if !isempty(res_list)
                 resolution = "$(res_list[1]) Å"
             end
        end
        
        # Image link
        img_url = "https://cdn.rcsb.org/images/structures/$(lowercase(clean_id))_assembly-1.jpeg"
        fasta_url = "https://www.rcsb.org/fasta/entry/$clean_id"
        
        return Dict(
            "Title" => title,
            "Method" => method,
            "Resolution" => resolution,
            "Image" => img_url,
            "FastaLink" => fasta_url
        )
    catch
        return nothing
    end
end

"""
    download_pdb_file(pdb_id::String, out_dir::String)

Downloads the PDB file.
"""
function download_pdb_file(pdb_id::String, out_dir::String)
    try
        clean_id = split(pdb_id, "_")[1]
        url = "https://files.rcsb.org/download/$clean_id.pdb"
        dest = joinpath(out_dir, "$clean_id.pdb")
        
        HTTP.download(url, dest)
        return dest
    catch e
        return nothing
    end
end
