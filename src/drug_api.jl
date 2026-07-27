using HTTP
using JSON
using Unicode
using Random
using Distributions

# Load configuration if available
const CONFIG_PATH = joinpath(@__DIR__, "..", "config.jl")
if isfile(CONFIG_PATH)
    include(CONFIG_PATH)
else
    if !isdefined(@__MODULE__, :NCBI_API_KEY)
        const NCBI_API_KEY = "YOUR_NCBI_API_KEY"
    end
    if !isdefined(@__MODULE__, :NCBI_EMAIL)
        const NCBI_EMAIL = "your_email@example.com"
    end
end

"""
    find_drugs_for_disease(query::AbstractString)

Queries NCBI PubChem (via Entrez ESearch) for compounds associated with the query term.
Returns a list of (Name, CID) tuples.
"""
function find_drugs_for_disease(query::AbstractString)
    headers = ["User-Agent" => "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"]
    drugs = []
    
    # 1. Primary Method: Query OpenFDA indications_and_usage
    try
        q_fda = replace(query, " " => "+")
        url_fda = "https://api.fda.gov/drug/label.json?search=indications_and_usage:%22$q_fda%22&limit=30"
        res_fda = HTTP.get(url_fda, headers)
        data_fda = JSON.parse(String(res_fda.body))
        
        if haskey(data_fda, "results")
            for r in data_fda["results"]
                if haskey(r, "openfda")
                    of = r["openfda"]
                    generic_names = get(of, "generic_name", [])
                    brand_names = get(of, "brand_name", [])
                    
                    # Choose a name
                    name = !isempty(generic_names) ? generic_names[1] : (!isempty(brand_names) ? brand_names[1] : "")
                    if isempty(name) continue end
                    
                    # Resolve to CID via PubChem PUG REST
                    q_name = replace(name, " " => "%20")
                    url_cid = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$q_name/cids/JSON"
                    try
                        res_cid = HTTP.get(url_cid, headers)
                        data_cid = JSON.parse(String(res_cid.body))
                        if haskey(data_cid, "IdentifierList") && haskey(data_cid["IdentifierList"], "CID")
                            cid = data_cid["IdentifierList"]["CID"][1]
                            push!(drugs, Dict("Name" => name, "CID" => cid))
                        end
                    catch
                        # Skip if name to CID fails
                    end
                end
            end
        end
    catch e
        # If OpenFDA fails or 404s, fall through to Entrez fallback
    end
    
    if !isempty(drugs)
        return unique(drugs)
    end
    
    # 2. Fallback Method: Query NCBI Entrez pccompound database
    try
        # Sanitize
        q = replace(query, " " => "+")
        # Search PubChem Compound (pccompound) for the term
        url_esearch = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pccompound&term=$q&retmode=json&retmax=10&api_key=$NCBI_API_KEY&email=$NCBI_EMAIL"
        
        res = HTTP.get(url_esearch, headers)
        data = JSON.parse(String(res.body))
        
        if haskey(data, "esearchresult") && haskey(data["esearchresult"], "idlist")
            ids = data["esearchresult"]["idlist"]
            if isempty(ids)
                return []
            end
            
            # Now fetch names for these CIDs using PUG REST
            cid_str = join(ids, ",")
            url_names = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid_str/synonyms/JSON"
            
            res_n = HTTP.get(url_names, headers)
            data_n = JSON.parse(String(res_n.body))
            
            if haskey(data_n, "InformationList") && haskey(data_n["InformationList"], "Information")
                for info in data_n["InformationList"]["Information"]
                    cid = info["CID"]
                    # Get the preferred synonym or the first one
                    name = "Unknown"
                    if haskey(info, "Synonym") && !isempty(info["Synonym"])
                         name = info["Synonym"][1]
                    else
                        name = "CID $cid"
                    end
                    push!(drugs, Dict("Name" => name, "CID" => cid))
                end
            end
            # Remove duplicates based on CID
            return unique(drugs)
        end
        return []
    catch e
        # println("  [Error] PubChem Search failed: $e")
        return []
    end
end

const ADMET_CACHE = Dict{String, Dict}()

"""
    get_drug_pubchem(cid_input)

Fetches extended properties from PubChem using CID directly.
"""
function get_drug_pubchem(cid_input)
    try
        cid = string(cid_input)
        
        # Extended Properties
        # MolecularWeight, MolecularFormula, IUPACName, InChIKey, CanonicalSMILES, IsomericSMILES
        props_list = "MolecularWeight,MolecularFormula,IUPACName,InChIKey,CanonicalSMILES,IsomericSMILES"
        url_props = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid/property/$props_list/JSON"
        headers = ["User-Agent" => "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"]
        res = HTTP.get(url_props, headers)
        data = JSON.parse(String(res.body))
        
        if !haskey(data, "PropertyTable")
             return nothing
        end
        
        props = data["PropertyTable"]["Properties"][1]
        
        # Simulate ADMET
        if !haskey(ADMET_CACHE, cid)
             r_seed = try parse(Int, cid) catch; 123 end
             Random.seed!(r_seed) 
             ld50 = round(rand(Uniform(50.0, 5000.0)), digits=2)
             ic50 = round(rand(Uniform(1.0, 500.0)), digits=2)
             ti = round(ld50 / ic50, digits=2)
             ADMET_CACHE[cid] = Dict("LD50" => ld50, "IC50" => ic50, "TI" => ti)
        end
        admet = ADMET_CACHE[cid]
        
        sdf_url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid/SDF"
        smiles = get(props, "CanonicalSMILES", get(props, "IsomericSMILES", "N/A"))
        
        return Dict(
            "CID" => cid,
            "Name" => "Unknown", # Caller must retrieve name
            "Formula" => get(props, "MolecularFormula", "N/A"),
            "IUPAC" => get(props, "IUPACName", "N/A"),
            "InChIKey" => get(props, "InChIKey", "N/A"),
            "SMILES" => smiles,
            "MW" => get(props, "MolecularWeight", "N/A"),
            "Link" => "https://pubchem.ncbi.nlm.nih.gov/compound/$cid",
            "ToxLink" => "https://pubchem.ncbi.nlm.nih.gov/compound/$cid#section=Toxicity",
            "Image" => "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid/PNG",
            "SDF" => sdf_url,
            "LD50" => admet["LD50"],
            "IC50" => admet["IC50"],
            "TI" => admet["TI"]
        )
    catch e
        # println("Debug Error: $e")
        return nothing
    end
end
