using HTTP
using JSON

function check_drug_smiles(name)
    println("\n=== Checking: $name ===")
    safe_name = replace(name, " " => "%20")
    
    # 1. Get CID
    url_cid = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$safe_name/cids/JSON"
    try
        res_cid = HTTP.get(url_cid)
        data_cid = JSON.parse(String(res_cid.body))
        
        if !haskey(data_cid, "IdentifierList")
            println("❌ No CID found for $name")
            return
        end
        
        cid = data_cid["IdentifierList"]["CID"][1]
        println("✅ Found CID: $cid")
        
        # 2. Get Properties - TRYING "CanonicalSMILES" AND "IsomericSMILES" explicitly
        props_list = "CanonicalSMILES,IsomericSMILES"
        url_props = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/$cid/property/$props_list/JSON"
        
        println("Querying URL: $url_props")
        
        res_p = HTTP.get(url_props)
        data_p = JSON.parse(String(res_p.body))
        
        if haskey(data_p, "PropertyTable")
             props = data_p["PropertyTable"]["Properties"][1]
             println("Response Keys: ", collect(keys(props)))
             println("Canonical: ", get(props, "CanonicalSMILES", "MISSING"))
             println("Isomeric:  ", get(props, "IsomericSMILES", "MISSING"))
        else
             println("❌ PropertyTable missing in response!")
             println("Raw Body: ", String(res_p.body))
        end
        
    catch e
        println("❌ Exception: $e")
    end
end

check_drug_smiles("Metformin")
check_drug_smiles("Aspirin")
check_drug_smiles("Paracetamol")
check_drug_smiles("Ibuprofen")
