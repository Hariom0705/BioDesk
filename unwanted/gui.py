import tkinter as tk
from tkinter import ttk, messagebox, scrolledtext
import subprocess
import json
import os
import sys

# Constants
JULIA_CMD = ["julia", "--project=.", "api.jl"]

class MiniFastQCApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Mini FastQC - Python GUI")
        self.root.geometry("1100x800")
        
        # Tabs
        self.notebook = ttk.Notebook(root)
        self.notebook.pack(expand=True, fill='both')
        
        self.create_analysis_tab()
        self.create_sim_tab()
        self.create_search_tab()
        
    def call_julia(self, command, payload):
        try:
            json_payload = json.dumps(payload)
            # Run Julia script
            # On Windows, we need to be careful with environment
            result = subprocess.run(
                JULIA_CMD + [command, json_payload],
                capture_output=True,
                text=True,
                encoding='utf-8',
                cwd=os.getcwd()
            )
            
            if result.returncode != 0:
                print("Julia Error:", result.stderr)
                return {"error": f"Process exited with code {result.returncode}\n{result.stderr}"}
                
            try:
                # The script prints JSON to stdout
                # There might be other prints (warnings), so we look for the last line usually
                lines = result.stdout.strip().split('\n')
                # Filter for valid JSON
                for line in reversed(lines):
                    try:
                        return json.loads(line)
                    except:
                        continue
                return {"error": "No valid JSON response from Julia."}
            except Exception as e:
                return {"error": f"JSON Parse Error: {e}\nRaw: {result.stdout}"}
                
        except Exception as e:
            return {"error": f"Execution Error: {e}"}

    def create_analysis_tab(self):
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="DNA Analysis")
        
        # Input
        lbl = ttk.Label(tab, text="Enter DNA Sequence:")
        lbl.pack(pady=5)
        
        self.txt_input = scrolledtext.ScrolledText(tab, height=5, width=100)
        self.txt_input.pack(pady=5)
        
        btn = ttk.Button(tab, text="Analyze", command=self.run_analysis)
        btn.pack(pady=5)
        
        # Results
        self.lbl_ana_res = ttk.Label(tab, text="Results will appear here...", justify="left", font=("Consolas", 10))
        self.lbl_ana_res.pack(pady=10, fill='x', padx=10)
        
        # Images Frame
        self.frame_ana_imgs = ttk.Frame(tab)
        self.frame_ana_imgs.pack(fill='both', expand=True)

    def run_analysis(self):
        seq = self.txt_input.get("1.0", tk.END).strip()
        if not seq:
            messagebox.showwarning("Input", "Please enter a sequence.")
            return
            
        self.lbl_ana_res.config(text="Analyzing...")
        self.root.update()
        
        res = self.call_julia("analyze", {"sequence": seq})
        
        if "error" in res:
            self.lbl_ana_res.config(text=f"Error: {res['error']}")
            return
            
        stats = res.get("stats", {})
        txt = f"Length: {stats.get('Len')} bp\n"
        txt += f"GC Content: {stats.get('GC')}%\n"
        txt += f"Base Counts: A={stats.get('A')}, T={stats.get('T')}, G={stats.get('G')}, C={stats.get('C')}\n\n"
        txt += f"Translation:\n{res.get('translation')}"
        
        self.lbl_ana_res.config(text=txt)
        
        # Plots
        for widget in self.frame_ana_imgs.winfo_children():
            widget.destroy()
            
        plots = res.get("plots")
        if plots:
            self.open_plots(plots, self.frame_ana_imgs)

    def create_sim_tab(self):
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="NGS Simulation")
        
        frame = ttk.Frame(tab)
        frame.pack(pady=10)
        
        ttk.Label(frame, text="Sequence (from Tab 1) or Random").pack()
        
        frame_ctrl = ttk.Frame(tab)
        frame_ctrl.pack(pady=5)
        
        ttk.Label(frame_ctrl, text="N Reads:").pack(side='left')
        self.ent_nr = ttk.Entry(frame_ctrl, width=10)
        self.ent_nr.insert(0, "1000")
        self.ent_nr.pack(side='left', padx=5)
        
        ttk.Label(frame_ctrl, text="Length:").pack(side='left')
        self.ent_len = ttk.Entry(frame_ctrl, width=10)
        self.ent_len.insert(0, "100")
        self.ent_len.pack(side='left', padx=5)
        
        ttk.Button(frame_ctrl, text="Generate", command=self.run_sim).pack(side='left', padx=10)
        
        self.lbl_sim_res = ttk.Label(tab, text="")
        self.lbl_sim_res.pack(pady=5)
        
        self.frame_sim_imgs = ttk.Frame(tab)
        self.frame_sim_imgs.pack(fill='both', expand=True)
        
    def run_sim(self):
        # reuse seq from tab 1 if possible
        seq = self.txt_input.get("1.0", tk.END).strip()
        if not seq:
            # use random
            seq = "ATGC" * 50 # minimal fallback
        
        try:
            nr = int(self.ent_nr.get())
            dl = int(self.ent_len.get())
        except:
            messagebox.showerror("Error", "Invalid numbers")
            return
            
        self.lbl_sim_res.config(text="Simulating...")
        self.root.update()
        
        res = self.call_julia("simulate", {"sequence": seq, "n_reads": nr, "read_len": dl})
        
        if "error" in res:
            self.lbl_sim_res.config(text=f"Error: {res['error']}")
            return
            
        self.lbl_sim_res.config(text=res.get("message"))
        
        # Plots
        for widget in self.frame_sim_imgs.winfo_children():
            widget.destroy()
            
        plots = res.get("plots")
        if plots:
            self.open_plots(plots, self.frame_sim_imgs)

    def create_search_tab(self):
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="Search")
        
        frame = ttk.Frame(tab)
        frame.pack(pady=10)
        
        ttk.Label(frame, text="Disease or Drug Name:").pack(side='left')
        self.ent_query = ttk.Entry(frame, width=30)
        self.ent_query.pack(side='left', padx=5)
        
        ttk.Button(frame, text="Search", command=self.run_search).pack(side='left')
        
        self.txt_search = scrolledtext.ScrolledText(tab, height=20, width=100)
        self.txt_search.pack(pady=10)

    def run_search(self):
        query = self.ent_query.get().strip()
        if not query: return
        
        self.txt_search.delete("1.0", tk.END)
        self.txt_search.insert(tk.END, "Searching...\n")
        self.root.update()
        
        res = self.call_julia("search", {"query": query})
        
        if "error" in res:
            self.txt_search.insert(tk.END, f"Error: {res['error']}")
            return
            
        typ = res.get("type")
        txt = ""
        
        if typ == "disease":
            txt += f"Found indications for '{query}':\n"
            for d in res.get("results", []):
                txt += f"- {d}\n"
            
            det = res.get("first_details")
            if det:
                txt += f"\nDetails for first drug:\nCID: {det['CID']}\nFormula: {det['Formula']}\nLink: {det['Link']}"
                
        elif typ == "drug":
            det = res.get("details")
            txt += f"Drug Details for '{query}':\n"
            txt += f"CID: {det['CID']}\nFormula: {det['Formula']}\nMW: {det['MW']}\nLink: {det['Link']}"
            
        else:
            txt += f"No results found for '{query}'."
            
        self.txt_search.delete("1.0", tk.END)
        self.txt_search.insert(tk.END, txt)

    def open_plots(self, plots_dict, parent_frame):
        # Tkinter doesn't easily show complex PNGs without PIL (Pillow) which might not be installed.
        # So we will add Buttons to open them in the OS default viewer.
        
        frame = ttk.Frame(parent_frame)
        frame.pack(pady=10)
        
        for name, path in plots_dict.items():
            btn = ttk.Button(frame, text=f"Open {name} Plot", command=lambda p=path: self.open_file(p))
            btn.pack(side='left', padx=5)
            
    def open_file(self, path):
        if sys.platform == 'win32':
            os.startfile(path)
        else:
            subprocess.call(['open', path]) # mac/linux

if __name__ == "__main__":
    root = tk.Tk()
    app = MiniFastQCApp(root)
    root.mainloop()
