using HTTP
using JSON

function debug_drug(name)
    println("--- Debugging: $name ---")
    safe_name = replace(name, " " => "%20")
    # Exact URL from code
    props_list = "MolecularWeight,MolecularFormula,IUPACName,InChIKey,CanonicalSMILES,IsomericSMILES"
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/$safe_name/property/$props_list/JSON"
    
    println("URL: $url")
    try
        res = HTTP.get(url)
        println("Status: $(res.status)")
        json_str = String(res.body)
        data = JSON.parse(json_str)
        
        if haskey(data, "PropertyTable")
            props = data["PropertyTable"]["Properties"][1]
            println("Keys found: ", collect(keys(props)))
            println("CanonicalSMILES: ", get(props, "CanonicalSMILES", "MISSING"))
            println("IsomericSMILES: ", get(props, "IsomericSMILES", "MISSING"))
        else
            println("No PropertyTable found.")
            println("Raw: ", json_str)
        end
    catch e
        println("Error: $e")
    end
    println("\n")
end

debug_drug("Metformin")
debug_drug("Aspirin")
debug_drug("Atorvastatin")
