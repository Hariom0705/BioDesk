using HTTP
using JSON

function debug_drug_2step(name)
    println("--- Debugging 2-Step: $name ---")
    safe_name = replace(name, " " => "%20")
    
    # 1. Get CID
    url_cid = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$safe_name/cids/JSON"
    try
        res = HTTP.get(url_cid)
        data = JSON.parse(String(res.body))
        if haskey(data, "IdentifierList") && haskey(data["IdentifierList"], "CID")
            cids = data["IdentifierList"]["CID"]
            cid = cids[1]
            println("Found CID: $cid")
            
            # 2. Get Properties for CID
            props_list = "MolecularWeight,MolecularFormula,IUPACName,InChIKey,CanonicalSMILES,IsomericSMILES"
            url_props = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid/property/$props_list/JSON"
            println("Props URL: $url_props")
            
            res_p = HTTP.get(url_props)
            data_p = JSON.parse(String(res_p.body))
            props = data_p["PropertyTable"]["Properties"][1]
            
            println("Keys: ", collect(keys(props)))
            println("SMILES: ", get(props, "CanonicalSMILES", "NA"))
        else
            println("No CID found.")
        end
    catch e
        println("Error: $e")
    end
    println("\n")
end

debug_drug_2step("Metformin")
debug_drug_2step("Aspirin")
