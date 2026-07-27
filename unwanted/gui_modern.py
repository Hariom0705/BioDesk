import customtkinter as ctk
import tkinter as tk
from tkinter import messagebox
import subprocess
import json
import os
import sys
from PIL import Image, ImageTk

# Constants
JULIA_CMD = ["julia", "--project=.", "api.jl"]

# Theme Settings
ctk.set_appearance_mode("Dark")  # Modes: "System" (standard), "Dark", "Light"
ctk.set_default_color_theme("dark-blue")  # Themes: "blue" (standard), "green", "dark-blue"

class MiniFastQCModern(ctk.CTk):
    def __init__(self):
        super().__init__()

        self.title("Biodesk Pro")
        self.geometry("1100x700")

        # Layout: 1x2 Grid (Sidebar, Main Content)
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)

        self.create_sidebar()
        self.create_main_frames()
        self.select_frame("analysis")

    def create_sidebar(self):
        self.sidebar_frame = ctk.CTkFrame(self, width=200, corner_radius=0)
        self.sidebar_frame.grid(row=0, column=0, sticky="nsew")
        self.sidebar_frame.grid_rowconfigure(5, weight=1)

        self.logo_label = ctk.CTkLabel(self.sidebar_frame, text="Biodesk", font=ctk.CTkFont(size=24, weight="bold"))
        self.logo_label.grid(row=0, column=0, padx=20, pady=(20, 10))
        
        self.lbl_ver = ctk.CTkLabel(self.sidebar_frame, text="v3.0 Phylogeny", font=ctk.CTkFont(size=12))
        self.lbl_ver.grid(row=1, column=0, padx=20, pady=(0, 20))

        self.sidebar_btn_1 = ctk.CTkButton(self.sidebar_frame, text="DNA Analysis", command=self.show_analysis_frame)
        self.sidebar_btn_1.grid(row=2, column=0, padx=20, pady=10)
        
        self.sidebar_btn_2 = ctk.CTkButton(self.sidebar_frame, text="NGS Simulation", command=self.show_sim_frame)
        self.sidebar_btn_2.grid(row=3, column=0, padx=20, pady=10)
        
        self.sidebar_btn_3 = ctk.CTkButton(self.sidebar_frame, text="Search DB", command=self.show_search_frame)
        self.sidebar_btn_3.grid(row=4, column=0, padx=20, pady=10)
        
        self.sidebar_btn_4 = ctk.CTkButton(self.sidebar_frame, text="BLAST Search", command=self.show_blast_frame)
        self.sidebar_btn_4.grid(row=5, column=0, padx=20, pady=10)
        
        self.sidebar_btn_5 = ctk.CTkButton(self.sidebar_frame, text="Phylogeny Tree", command=self.show_phylo_frame)
        self.sidebar_btn_5.grid(row=6, column=0, padx=20, pady=10, sticky="n")

        self.appearance_mode_label = ctk.CTkLabel(self.sidebar_frame, text="Appearance Mode:", anchor="w")
        self.appearance_mode_label.grid(row=7, column=0, padx=20, pady=(10, 0))
        self.appearance_mode_optionemenu = ctk.CTkOptionMenu(self.sidebar_frame, values=["Dark", "Light", "System"],
                                                                       command=self.change_appearance_mode_event)
        self.appearance_mode_optionemenu.grid(row=8, column=0, padx=20, pady=(10, 20))

    def create_main_frames(self):
        # We store frames in a dict or variable
        self.analysis_frame = AnalysisFrame(self)
        self.sim_frame = SimFrame(self)
        self.search_frame = SearchFrame(self)
        self.blast_frame = BlastFrame(self)
        self.phylo_frame = PhyloFrame(self)

    def select_frame(self, name):
        # hide all
        for f in [self.analysis_frame, self.sim_frame, self.search_frame, self.blast_frame, self.phylo_frame]:
            f.grid_forget()
        
        if name == "analysis":
            self.analysis_frame.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)
        elif name == "sim":
            self.sim_frame.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)
        elif name == "search":
            self.search_frame.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)
        elif name == "blast":
            self.blast_frame.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)
        elif name == "phylo":
            self.phylo_frame.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)

    def show_analysis_frame(self):
        self.select_frame("analysis")
        
    def show_sim_frame(self):
        self.select_frame("sim")
        
    def show_search_frame(self):
        self.select_frame("search")
        
    def show_blast_frame(self):
        self.select_frame("blast")
        
    def show_phylo_frame(self):
        self.select_frame("phylo")

    def change_appearance_mode_event(self, new_appearance_mode: str):
        ctk.set_appearance_mode(new_appearance_mode)


# ... [Existing Frame Classes AnalysisFrame, SimFrame, SearchFrame stay here] ...

class PhyloFrame(ctk.CTkFrame):
    def __init__(self, master):
        super().__init__(master)
        
        self.grid_columnconfigure(0, weight=1)
        self.grid_rowconfigure(2, weight=1) 
        
        self.lbl_head = ctk.CTkLabel(self, text="Phylogenetic Analysis", font=ctk.CTkFont(size=20, weight="bold"))
        self.lbl_head.grid(row=0, column=0, padx=20, pady=(20,10), sticky="w")
        
        self.input_frame = ctk.CTkFrame(self)
        self.input_frame.grid(row=1, column=0, padx=20, pady=10, sticky="ew")
        
        self.txt_input = ctk.CTkTextbox(self.input_frame, height=100)
        self.txt_input.pack(fill="x", padx=10, pady=10)
        ex_fasta = ">SeqA\nATGCATGC\n>SeqB\nATGCATGG\n>SeqC\nGGGGCCCC"
        self.txt_input.insert("0.0", ex_fasta)
        
        self.btn_run = ctk.CTkButton(self.input_frame, text="Generate Tree", command=self.run_phylo)
        self.btn_run.pack(pady=10)
        
        self.res_frame = ctk.CTkScrollableFrame(self, label_text="Results")
        self.res_frame.grid(row=2, column=0, padx=20, pady=10, sticky="nsew")
        
    def run_phylo(self):
        fasta = self.txt_input.get("0.0", "end").strip()
        if not fasta or ">" not in fasta: return
        
        # Clear
        for w in self.res_frame.winfo_children(): w.destroy()
        
        lbl = ctk.CTkLabel(self.res_frame, text="Calculating Distances & Clustering...", text_color="yellow")
        lbl.pack(pady=10)
        self.update()
        
        res = call_julia("phylogeny", {"fasta": fasta})
        lbl.destroy()
        
        if "error" in res:
             ctk.CTkLabel(self.res_frame, text=f"Error: {res['error']}", text_color="red").pack()
             return
             
        nwk = res.get("newick")
        if nwk:
            ctk.CTkLabel(self.res_frame, text="Newick Tree Format:", font=ctk.CTkFont(weight="bold")).pack(anchor="w")
            box = ctk.CTkTextbox(self.res_frame, height=60)
            box.pack(fill="x", pady=5)
            box.insert("0.0", nwk)
            
        plot_path = res.get("plot")
        if plot_path:
            ctk.CTkLabel(self.res_frame, text="Distance Heatmap / Tree:", font=ctk.CTkFont(weight="bold")).pack(anchor="w", pady=(10,0))
            add_open_buttons(self.res_frame, {"Tree_Plot": plot_path})


# ... [Existing Frame Classes AnalysisFrame, SimFrame, SearchFrame stay here] ...

class BlastFrame(ctk.CTkFrame):
    def __init__(self, master):
        super().__init__(master)
        
        self.grid_columnconfigure(0, weight=1)
        self.grid_rowconfigure(2, weight=1)
        
        self.lbl_head = ctk.CTkLabel(self, text="NCBI BLAST Search", font=ctk.CTkFont(size=20, weight="bold"))
        self.lbl_head.grid(row=0, column=0, padx=20, pady=(20,10), sticky="w")
        
        self.ctrl_frame = ctk.CTkFrame(self)
        self.ctrl_frame.grid(row=1, column=0, padx=20, pady=10, sticky="ew")
        
        # Program Selection
        self.lbl_prog = ctk.CTkLabel(self.ctrl_frame, text="Program:")
        self.lbl_prog.pack(side="left", padx=10)
        self.combo_prog = ctk.CTkComboBox(self.ctrl_frame, values=["blastn", "blastx", "blastp"])
        self.combo_prog.set("blastn")
        self.combo_prog.pack(side="left", padx=10)
        
        # DB Selection
        self.lbl_db = ctk.CTkLabel(self.ctrl_frame, text="Database:")
        self.lbl_db.pack(side="left", padx=10)
        self.combo_db = ctk.CTkComboBox(self.ctrl_frame, values=["nt", "nr", "pdb"])
        self.combo_db.set("nt")
        self.combo_db.pack(side="left", padx=10)
        
        self.btn_run = ctk.CTkButton(self.ctrl_frame, text="Run BLAST", command=self.run_blast)
        self.btn_run.pack(side="left", padx=20)
        
        # Input/Output
        self.split_frame = ctk.CTkFrame(self)
        self.split_frame.grid(row=2, column=0, padx=20, pady=10, sticky="nsew")
        self.split_frame.grid_columnconfigure(0, weight=1)
        self.split_frame.grid_rowconfigure(1, weight=1)
        
        self.txt_seq = ctk.CTkTextbox(self.split_frame, height=60)
        self.txt_seq.grid(row=0, column=0, sticky="ew", padx=10, pady=10)
        self.txt_seq.insert("0.0", "Paste Sequence for BLAST...")
        
        self.res_box = ctk.CTkScrollableFrame(self.split_frame, label_text="BLAST Hits")
        self.res_box.grid(row=1, column=0, sticky="nsew", padx=10, pady=10)

    def run_blast(self):
        seq = self.txt_seq.get("1.0", "end-1c").strip()
        if not seq or "Paste Sequence" in seq: return
        
        prog = self.combo_prog.get()
        db = self.combo_db.get()
        
        # Clear results
        for w in self.res_box.winfo_children(): w.destroy()
        
        lbl = ctk.CTkLabel(self.res_box, text=f"Submitting {prog} job to NCBI (this may take 30-60s)...", text_color="yellow")
        lbl.pack(pady=10)
        self.update()
        
        res = call_julia("blast", {"sequence": seq, "program": prog, "db": db})
        lbl.destroy()
        
        if "error" in res:
             ctk.CTkLabel(self.res_box, text=f"Error: {res['error']}", text_color="red").pack()
             return
             
        hits = res.get("hits")
        if not hits:
            ctk.CTkLabel(self.res_box, text="No hits found.").pack()
            return

        ctk.CTkLabel(self.res_box, text=f"Top Hits ({len(hits)}):", font=ctk.CTkFont(weight="bold")).pack(anchor="w")
        
        for hit in hits:
             # Structure depends on what src/ncbi_pdb.jl returns. 
             # Usually: description, accession, hit_len, evalue, bit_score
             desc = hit.get("description", [{}])[0].get("title", "No Title")
             acc = hit.get("accession", "Unknown")
             evalue = hit.get("hsps", [{}])[0].get("evalue", "N/A")
             
             f = ctk.CTkFrame(self.res_box)
             f.pack(fill="x", pady=5)
             
             ctk.CTkLabel(f, text=f"{acc}: {desc[:60]}...", anchor="w").pack(side="left", padx=5)
             ctk.CTkLabel(f, text=f"E-Val: {evalue}", width=100).pack(side="right", padx=5)
             
             # Link
             link = f"https://www.ncbi.nlm.nih.gov/nucleotide/{acc}" if "blastn" in prog else f"https://www.ncbi.nlm.nih.gov/protein/{acc}"
             ctk.CTkButton(f, text="View", width=50, command=lambda l=link: open_file(l)).pack(side="right", padx=5)




class AnalysisFrame(ctk.CTkFrame):
    def __init__(self, master):
        super().__init__(master)
        
        self.grid_columnconfigure(0, weight=1)
        self.grid_rowconfigure(2, weight=1) # Results expand
        
        # Header
        self.lbl_head = ctk.CTkLabel(self, text="DNA Sequence Analysis", font=ctk.CTkFont(size=20, weight="bold"))
        self.lbl_head.grid(row=0, column=0, padx=20, pady=(20,10), sticky="w")
        
        # Input Area
        self.input_frame = ctk.CTkFrame(self)
        self.input_frame.grid(row=1, column=0, padx=20, pady=10, sticky="ew")
        
        self.txt_input = ctk.CTkTextbox(self.input_frame, height=80)
        self.txt_input.pack(fill="x", padx=10, pady=10)
        self.txt_input.insert("0.0", "Paste sequence here or load file...")
        
        self.btn_analyze = ctk.CTkButton(self.input_frame, text="Analyze Sequence", command=self.run_analysis)
        self.btn_analyze.pack(pady=10)
        
        # Results Area
        self.res_frame = ctk.CTkScrollableFrame(self, label_text="Analysis Report")
        self.res_frame.grid(row=2, column=0, padx=20, pady=10, sticky="nsew")
        
        self.lbl_res_text = ctk.CTkLabel(self.res_frame, text="Results waiting...", justify="left", font=ctk.CTkFont(family="Consolas", size=12))
        self.lbl_res_text.pack(fill="x", padx=10, pady=10)
        
        self.plot_frame = ctk.CTkFrame(self.res_frame) # For images
        self.plot_frame.pack(fill="both", padx=10, pady=10)

    def run_analysis(self):
        seq = self.txt_input.get("1.0", "end-1c").strip()
        if not seq or "Paste sequence" in seq:
            return
            
        self.lbl_res_text.configure(text="Processing... please wait.")
        self.update()
        
        res = call_julia("analyze", {"sequence": seq})
        
        if "error" in res:
            self.lbl_res_text.configure(text=res["error"])
            return
            
        stats = res.get("stats", {})
        txt = f"Length: {stats.get('Len')} bp\n"
        txt += f"GC: {stats.get('GC')}%\n"
        txt += f"Base Counts: A:{stats.get('A')} T:{stats.get('T')} G:{stats.get('G')} C:{stats.get('C')}\n\n"
        txt += f"Translation:\n{res.get('translation')}"
        
        self.lbl_res_text.configure(text=txt)
        
        # Clear plots
        for w in self.plot_frame.winfo_children(): w.destroy()
        
        plots = res.get("plots")
        if plots:
            add_open_buttons(self.plot_frame, plots)
        else:
            ctk.CTkLabel(self.plot_frame, text="(Plots unavailable - Check logs/GLib)", text_color="gray").pack()


class SimFrame(ctk.CTkFrame):
    def __init__(self, master):
        super().__init__(master)
        
        self.grid_columnconfigure(0, weight=1)
        
        self.lbl_head = ctk.CTkLabel(self, text="Next-Gen Sequencing Simulation", font=ctk.CTkFont(size=20, weight="bold"))
        self.lbl_head.grid(row=0, column=0, padx=20, pady=(20,10), sticky="w")
        
        self.ctrl_frame = ctk.CTkFrame(self)
        self.ctrl_frame.grid(row=1, column=0, padx=20, pady=10, sticky="ew")
        
        self.lbl_nr = ctk.CTkLabel(self.ctrl_frame, text="Reads:")
        self.lbl_nr.pack(side="left", padx=10)
        self.ent_nr = ctk.CTkEntry(self.ctrl_frame, width=80)
        self.ent_nr.insert(0, "1000")
        self.ent_nr.pack(side="left")
        
        self.lbl_len = ctk.CTkLabel(self.ctrl_frame, text="Length:")
        self.lbl_len.pack(side="left", padx=10)
        self.ent_len = ctk.CTkEntry(self.ctrl_frame, width=80)
        self.ent_len.insert(0, "100")
        self.ent_len.pack(side="left")
        
        self.btn_run = ctk.CTkButton(self.ctrl_frame, text="Run Simulation", command=self.run_sim)
        self.btn_run.pack(side="left", padx=20)
        
        self.res_lbl = ctk.CTkLabel(self, text="")
        self.res_lbl.grid(row=2, column=0, pady=10)
        
        self.plot_frame = ctk.CTkFrame(self)
        self.plot_frame.grid(row=3, column=0, padx=20, pady=10, sticky="ew")

    def run_sim(self):
        try:
            nr = int(self.ent_nr.get())
            rl = int(self.ent_len.get())
        except: return
        
        # Use dummy seq if needed, ideally share from analysis or add input
        seq = "ATGC" * 100
        
        self.res_lbl.configure(text="Simulating...")
        self.update()
        
        res = call_julia("simulate", {"sequence": seq, "n_reads": nr, "read_len": rl})
        
        if "message" in res:
             self.res_lbl.configure(text=res["message"])
        
        for w in self.plot_frame.winfo_children(): w.destroy()
        plots = res.get("plots")
        if plots:
            add_open_buttons(self.plot_frame, plots)


class SearchFrame(ctk.CTkFrame):
    def __init__(self, master):
        super().__init__(master)
        
        self.grid_columnconfigure(0, weight=1)
        self.grid_rowconfigure(2, weight=1)
        
        self.lbl_head = ctk.CTkLabel(self, text="Disease & Drug Database", font=ctk.CTkFont(size=20, weight="bold"))
        self.lbl_head.grid(row=0, column=0, padx=20, pady=(20,10), sticky="w")
        
        self.ctrl_frame = ctk.CTkFrame(self)
        self.ctrl_frame.grid(row=1, column=0, padx=20, pady=10, sticky="ew")
        
        self.ent_query = ctk.CTkEntry(self.ctrl_frame, placeholder_text="Enter Disease or Drug Name", width=300)
        self.ent_query.pack(side="left", padx=10, pady=10)
        
        self.btn_search = ctk.CTkButton(self.ctrl_frame, text="Search", command=self.run_search)
        self.btn_search.pack(side="left", padx=10)
        
        self.res_box = ctk.CTkScrollableFrame(self, label_text="Search Results")
        self.res_box.grid(row=2, column=0, padx=20, pady=10, sticky="nsew")
        
    def run_search(self):
        q = self.ent_query.get().strip()
        if not q: return
        
        # Clear previous results
        for w in self.res_box.winfo_children(): w.destroy()
        
        lbl = ctk.CTkLabel(self.res_box, text="Searching...", font=ctk.CTkFont(family="Consolas", size=14))
        lbl.pack(pady=10)
        self.update()
        
        res = call_julia("search", {"query": q})
        lbl.destroy()
        
        if "error" in res:
            ctk.CTkLabel(self.res_box, text=f"Error: {res['error']}", text_color="red").pack()
            return

        typ = res.get("type")
        
        if typ == "disease":
            ctk.CTkLabel(self.res_box, text=f"Found Indications for '{q}':", font=ctk.CTkFont(weight="bold")).pack(anchor="w")
            for d in res.get("results", []):
                ctk.CTkLabel(self.res_box, text=f"- {d}").pack(anchor="w")
                
            det = res.get("first_details")
            if det:
                f = ctk.CTkFrame(self.res_box)
                f.pack(pady=10, fill="x")
                ctk.CTkLabel(f, text=f"Stats for {res['results'][0]}:", weight="bold").pack(anchor="w")
                ctk.CTkLabel(f, text=f"Formula: {det.get('Formula')} | MW: {det.get('MW')}").pack(anchor="w")
                if det.get('Link'):
                    ctk.CTkButton(f, text="Open on PubChem", command=lambda l=det['Link']: open_file(l)).pack(pady=5)

        elif typ == "drug":
            d = res.get("details")
            ctk.CTkLabel(self.res_box, text=f"Drug Found: {q}", font=ctk.CTkFont(size=16, weight="bold")).pack(anchor="w")
            ctk.CTkLabel(self.res_box, text=f"CID: {d.get('CID')}").pack(anchor="w")
            ctk.CTkLabel(self.res_box, text=f"Formula: {d.get('Formula')}").pack(anchor="w")
            ctk.CTkLabel(self.res_box, text=f"MW: {d.get('MW')}").pack(anchor="w")
            
            if d.get('Link'):
                ctk.CTkButton(self.res_box, text="Open Full Entry on PubChem", command=lambda l=d['Link']: open_file(l)).pack(pady=10)
                
        else:
            ctk.CTkLabel(self.res_box, text=f"No results found for '{q}'.").pack()


def call_julia(cmd, payload):
    try:
        json_payload = json.dumps(payload)
        # Run Julia script
        result = subprocess.run(
            JULIA_CMD + [cmd, json_payload],
            capture_output=True,
            text=True,
            encoding='utf-8',
            cwd=os.getcwd()
        )
        if result.returncode != 0: return {"error": result.stderr}
        lines = result.stdout.strip().split('\n')
        for line in reversed(lines):
             try: return json.loads(line)
             except: continue
        return {"error": "JSON Parse Error"}
    except Exception as e:
        return {"error": str(e)}

def add_open_buttons(frame, plots_dict):
    for name, path in plots_dict.items():
        btn = ctk.CTkButton(frame, text=f"Open {name} Plot", command=lambda p=path: open_file(p))
        btn.pack(side="left", padx=5)

def open_file(path):
    if sys.platform == 'win32': os.startfile(path)
    else: subprocess.call(['open', path])

if __name__ == "__main__":
    app = MiniFastQCModern()
    app.mainloop()
