import subprocess
import json
import os

JULIA_CMD = ["julia", "--project=.", "api.jl"]

def test_phylo():
    fasta = ">A\nATGCATGC\n>B\nATGCATGG\n>C\nGGGGCCCC"
    payload = {"fasta": fasta}
    cmd = "phylogeny"
    
    print(f"Testing {cmd}...")
    
    try:
        json_payload = json.dumps(payload)
        result = subprocess.run(
            JULIA_CMD + [cmd, json_payload],
            capture_output=True,
            text=True,
            encoding='utf-8',
            cwd=os.getcwd()
        )
        
        if result.returncode == 0:
            lines = result.stdout.strip().split('\n')
            for line in reversed(lines):
                try:
                    js = json.loads(line)
                    print("Newick:", js.get("newick"))
                    print("Plot:", js.get("plot"))
                    return
                except:
                    continue
            print("Failed to find JSON in stdout.")
            print("STDERR:", result.stderr)
        else:
            print("Error Code:", result.returncode)
            print("STDERR:", result.stderr)
            
    except Exception as e:
        print("Exception:", e)

if __name__ == "__main__":
    test_phylo()
