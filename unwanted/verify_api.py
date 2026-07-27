import subprocess
import json
import os

JULIA_CMD = ["julia", "--project=.", "api.jl"]

def test_api():
    payload = {"sequence": "ATGCATGCATGC"}
    cmd = "analyze"
    
    print(f"Testing {cmd} with {payload}...")
    
    try:
        json_payload = json.dumps(payload)
        result = subprocess.run(
            JULIA_CMD + [cmd, json_payload],
            capture_output=True,
            text=True,
            encoding='utf-8',
            cwd=os.getcwd()
        )
        
        print("Return Code:", result.returncode)
        print("STDERR:", result.stderr)
        print("STDOUT:", result.stdout)
        
        if result.returncode == 0:
            lines = result.stdout.strip().split('\n')
            for line in reversed(lines):
                try:
                    js = json.loads(line)
                    print("Parsed JSON Success!")
                    print("Translation:", js.get("translation"))
                    print("Plots:", js.get("plots"))
                    return
                except:
                    continue
            print("Failed to find JSON in stdout.")
            
    except Exception as e:
        print("Exception:", e)

if __name__ == "__main__":
    test_api()
