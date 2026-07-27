# BioDesk: A Unified Dashboard for Genomic Analysis and Drug Discovery using Julia

BioDesk is a high-performance, unified bioinformatics ecosystem engineered in the Julia programming language. It bridges the gap between raw sequence data analysis, evolutionary reconstruction, and target-based drug discovery into a single, cohesive graphical user interface. By consolidating multiple fragmented tools into a centralized pipeline, BioDesk accelerates translation from raw genomic inputs to actionable therapeutic insights.

---

## Overview

Modern bioinformatics suffers from severe tool fragmentation. Researchers routinely jump between distinct command-line utilities, web servers, and programming environments to complete a single workflow starting from gene characterization to lead compound identification. 

**BioDesk** solves this "two-language" and multi-platform fragmentation problem by utilizing the Julia language. It provides the execution speed of C/Fortran for heavy genomic computations and sequence processing while offering an intuitive, real-time interactive web dashboard.

---

## Aim

* **Integrated Engineering:** To engineer a high-performance dashboard that synchronizes real-time genomic sequence processing with advanced pharmacological data mining.
* **Pipeline Optimization:** To bridge the gap between complex backend logic and interactive visualizations, accelerating research documentation.
* **Centralized Workflow:** To provide a singular GUI-driven platform that manages the entire pipeline from DNA sequence analysis to therapeutic candidate identification without platform switching.

---

## Objectives

* **Automated Functional Genomics:** Implement algorithms for the automated detection of Open Reading Frames (ORFs), protein translation, and restriction site mapping.
* **Phylogenetic Reconstruction:** Develop an alignment-free phylogeny engine utilizing Jaccard distance matrices and hierarchical UPGMA clustering to produce dendrograms and Newick formatted tree data.
* **Pharmacological Mapping:** Build a dedicated Drug Discovery (DFD) module that facilitates real-time queries mapping diseases to chemical candidates via PubChem and OpenFDA APIs.
* **Data Portability:** Establish a "Save As" export system enabling researchers to download publication-ready SVG/PDF plots, standardized drug tables, and SDF chemical files.

---

## Biological Background

Genomics and drug discovery are inherently linked. Identifying a pathogen or disease-associated gene sequence allows bioinformaticians to:
1. **Locate Open Reading Frames (ORFs):** Find regions containing start and stop codons indicating potential protein-coding sequences.
2. **Characterize Restriction Sites:** Map out enzyme cut sites (e.g., EcoRI, HindIII, NcoI) essential for molecular cloning and vector design.
3. **Analyze Evolutionary Relationships:** Construct phylogenetic trees from sequence distances (using k-mer indexing and UPGMA) to track mutations, strain divergence, or pathogen origins.
4. **Discover Target-Specific Therapeutics:** Map the gene or associated disease to FDA-approved therapeutics and candidate compounds, evaluating them using pharmacokinetic parameters (IC50, LD50, and Therapeutic Index).

---

## Features

### 1. Functional Genomics & DNA Analysis
* **Composition Statistics:** Computes sequence length, base counts (A, T, G, C, N), and precise GC/AT content.
* **ORF Detection:** Scans all three reading frames on both forward and reverse-complement strands to identify the longest open reading frames (using standard start `ATG` and stop `TAA`, `TAG`, `TGA` codons).
* **Restriction Site Mapping:** Identifies restriction sites for common molecular cloning enzymes (EcoRI, HindIII, NcoI) and provides suggested 20-nucleotide primer sequences.
* **Protein Translation:** Automatically translates detected ORFs into amino acid sequences with chemical property classification (hydrophobic, polar, basic, acidic).

### 2. Phylogeny Engine
* **Alignment-Free Distance Estimation:** Compares multiple sequences using k-mer counting (default $k=7$) and computes Jaccard distance matrices to measure evolutionary divergence.
* **UPGMA Clustering:** Implements the Unweighted Pair Group Method with Arithmetic Mean clustering algorithm from scratch to construct hierarchical trees.
* **Dendrogram Visualizer:** Renders publication-quality, minimalist trees (using CairoMakie) and exports the tree in standard Newick format.

### 3. Drug Discovery Dashboard (DFD)
* **Disease-to-Drug Mapping:** Queries the OpenFDA API (`indications_and_usage`) to find drugs indicated for the entered disease term.
* **PubChem PUG-REST Integration:** Resolves retrieved drug names into PubChem Compound IDs (CIDs) and fetches properties (Molecular Weight, Formula, IUPAC, InChIKey, and Canonical SMILES).
* **ADMET Simulation & Ranking:** Simulates toxicological metrics (LD50, IC50) to compute the **Therapeutic Index (TI = LD50 / IC50)**. Candidates are ranked by safety profiles.
* **Chemical Structure Retrieval:** Displays 2D structure images and provides 3D molecular data downloads (SDF format).

---

## Technologies Used

| Technology | Purpose |
|------------|---------|
| **Julia** | High-performance programming language for core computations |
| **Dash.jl** | Interactive web dashboard framework and app rendering |
| **BioSequences.jl** | Optimized bit-parallel biological sequence representations |
| **CairoMakie.jl** | Publication-quality plot generation and graphics exporting |
| **HTTP.jl** | Asynchronous communication with NCBI Entrez, PubChem, and OpenFDA APIs |
| **JSON.jl** | Parse structural data returned by cloud API payloads |
| **DataFrames.jl** | Tabular data structures for drug candidate statistics |
| **Distributions.jl** | Probability distributions for toxicological index simulations |

---

## Project Architecture

```
User Input (DNA/Disease Query)
       ↓
┌───────────────────────────────┐
│     Genomics Computation      │
│  - GC Skew & Composition      │
│  - ORF & Translation          │
│  - Restriction Sites          │
└──────────────┬────────────────┘
               │ (Protein target / Disease term)
               ▼
┌───────────────────────────────┐
│       Phylogeny Module        │
│  - Jaccard k-mer Distance     │
│  - Hierarchical UPGMA         │
│  - Dendrogram Plot            │
└──────────────┬────────────────┘
               │
               ▼
┌───────────────────────────────┐
│    Drug Discovery (DFD)       │
│  - OpenFDA Indications Query  │
│  - PubChem REST API Fetch     │
│  - ADMET Safety Indexing      │
└──────────────┬────────────────┘
               │
               ▼
┌───────────────────────────────┐
│         Export System         │
│  - Newick Trees & SVG Plots   │
│  - CSV Tables & 3D SDF Files  │
└───────────────────────────────┘
```

---

## Workflow

The integrated bioinformatics pipeline flows as follows:

```mermaid
graph TD
    A[User Inputs Fasta Sequences] --> B[DNA Analysis Module]
    B --> C[GC Skew & Nucleotide Plots Generated]
    B --> D[ORF Found & Translated to Amino Acids]
    A --> E[Phylogeny Engine]
    E --> F[Generate Jaccard Distance Matrix]
    F --> G[UPGMA Clustering]
    G --> H[Render Dendrogram & Export Newick Tree]
    I[User Inputs Disease Query] --> J[OpenFDA Indications Search]
    J --> K[Retrieve Generic Names]
    K --> L[PubChem REST ID Resolution]
    L --> M[Fetch properties, 2D Structure, SDF 3D files]
    M --> N[Compute ADMET & Rank Candidates by TI]
```

---

## Folder Structure

```
BioDesk/
│
├── app_dash.jl          # Main Dash Web Application
├── app_stipple.jl       # Alternative Genie/Stipple GUI Interface
├── Project.toml         # Project Dependencies
├── Manifest.toml        # Exact reproducible package configurations
├── config_example.jl    # Configuration template for NCBI credentials
├── .gitignore           # File exclusion list for Git
│
├── src/                 # Core Source Modules
│   ├── core.jl          # DNA, GC Content, and ORF algorithms
│   ├── plots.jl         # Makie plotting wrappers
│   ├── drug_api.jl      # OpenFDA and PubChem integration
│   ├── ncbi_pdb.jl      # BLAST and PDB fetch services
│   └── blast_local.jl   # Local alignment-free BLAST wrapper
│
├── screenshots/         # Extracted figures and GUI output images
│
└── report/              # Project documentation
    └── 139_MiniProject.pdf
```

---

## Installation

### Prerequisites
1. Download and install **Julia v1.9+** from the [Official Julia Website](https://julialang.org/downloads/).

### Setup
Clone this repository and instantiate the exact package ecosystem:

```bash
# Clone the repository
git clone https://github.com/Hariom0705/BioDesk.git
cd BioDesk

# Set up local configuration
cp config_example.jl config.jl
```
Open your email and NCBI account to retrieve your API key, then edit `config.jl` (see [Configuration](#configuration)).

### Install Dependencies
Start the Julia REPL and instantiate the packages:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

---

## Running the Project

To launch the interactive dashboard, run the main app file:

```bash
julia --project app_dash.jl
```

Once the terminal outputs `[ Info: Listening on: 127.0.0.1:8050`, open your web browser and navigate to:
👉 **http://127.0.0.1:8050/**

---

## Configuration

NCBI limits requests without credentials. To ensure high-throughput queries, create a local private `config.jl` file:

1. Copy `config_example.jl` to `config.jl`:
   ```bash
   cp config_example.jl config.jl
   ```
2. Open `config.jl` in a text editor and fill in your NCBI details:
   ```julia
   const NCBI_API_KEY = "your_actual_ncbi_api_key"
   const NCBI_EMAIL = "your_email@example.com"
   ```
*Note: `config.jl` is ignored by Git in `.gitignore` to prevent leaking your private API keys.*

---

## Expected Outputs & Results

Based on the testing of the initial BioDesk suite:
* **DNA Statistics:** Analysed a 432bp sample DNA sequence, yielding a **GC Content of 58.56%** (A=86, T=93, G=119, C=134) in real-time.
* **Restriction Mapping:** Identified 15 cut sites for enzymes including NcoI, HaeIII, and PstI, auto-generating suggested 20nt primers for each.
* **UPGMA Phylogeny:** Clustered three sequence strains. Sequence_1 and Sequence_2 clustered closely (Jaccard Distance = 0.049), while Sequence_3 clustered distantly (Distance = 0.154), exporting the Newick tree: `((Sequence_1:0.049, Sequence_2:0.049):0.1542, Sequence_3:0.1542);`.
* **Drug Discovery:** A query for "Diabetes" retrieved five top candidates (Amlintide, Amylin, Dextromethorphan). Pam-4220-V showed high potency (IC50 ~100nM), while Amlintide showed a superior safety index (TI > 20).

---

## Screenshots

Below are screenshots and diagrams from the project report (refer to [screenshots/](screenshots/) folder for files):

### System Workflow
![System Workflow](screenshots/workflow.png)
*(PDF Page 9, Fig 1: Workflow of BioDesk)*

### DNA Analysis Page
![DNA Analysis](screenshots/dna_analysis.png)
*(PDF Page 63, Fig 2: BioDesk DNA analysis page)*

### Sequence Statistics
![Sequence Stats](screenshots/sequence_statistics.png)
*(PDF Page 63, Fig 3: Sequence statistics)*

### Restriction Site Table
![Restriction Sites](screenshots/restriction_sites.png)
*(PDF Page 64, Fig 4: Restriction Sites)*

### GC Content and skew plots
![GC Skew](screenshots/gc_skew.png)
*(PDF Page 64, Fig 5: GC Content Distribution and GC vs AT)*

### ORF Detection
![ORF Results](screenshots/orf_detection.png)
*(PDF Page 64, Fig 6: ORF)*

### Nucleotide Composition
![Nucleotide Composition](screenshots/nucleotide_composition.png)
*(PDF Page 65, Fig 7: Nucleotide composition and GC skew Plot)*

### Drug Search (DFD)
![Drug Search](screenshots/drug_search.png)
*(PDF Page 65, Fig 8: Drug for Disease)*

### IC50 & Therapeutic Index Plots
![ADMET Plots](screenshots/admet_plots.png)
*(PDF Page 65, Fig 9: Comparative IC50 and Therapeutic Index)*

### Drug Candidate Tables
![Drug Table](screenshots/drug_table.png)
*(PDF Page 66, Fig 10: List of Drug for Disease)*

### Phylogeny Dendrogram
![Dendrogram](screenshots/dendrogram.png)
*(PDF Page 67, Fig 12: Dendrogram)*

### Newick Format Output
![Newick Tree](screenshots/newick_tree.png)
*(PDF Page 67, Fig 13: Newick Format)*

---

## Future Scope

* **Structural Proteomics:** Integrating 3D structural rendering directly linked to PDB file downloads and protein-protein interaction (PPI) mapping.
* **Machine Learning Integration:** Adding ML packages (`Flux.jl` or `MLJ.jl`) to predict binding affinity (virtual screening) and advanced quantitative ADMET profiles.
* **Advanced Transcriptomics:** Incorporating alternative splicing and RNA splicing site identification engines.
* **Cloud Scaling:** Integrating multi-user collaboration and cloud-based parallel computation for large sequence datasets.

---

## References

1. Plotly Technologies Inc. (2026). *Dash: A low-code framework for building collaborative data science apps.* https://dash.plotly.com
2. The Julia Biosequences Community. *BioSequences.jl: A Julia package for biological sequences.* https://github.com/BioJulia/BioSequences.jl
3. National Center for Biotechnology Information (NCBI). *Entrez Programming Utilities (E-utilities) Help.* https://www.ncbi.nlm.nih.gov/books/NBK25501/
4. National Center for Biotechnology Information (NCBI). *PubChem Power User Gateway (PUG-REST) Specification.* https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest
5. U.S. Food and Drug Administration (FDA). *OpenFDA API Documentation.* https://open.fda.gov
6. *Julia Language Documentation.* https://docs.julialang.org

---

## Author

* **Mr. Hariom Narayan Umesh Thakur**
* M.Sc. Bioinformatics (Part II)
* Roll No: 139
* Paper Code: GNKPSBIMJ2504
* Shiromani Gurdwara Parbandhak Committee's **Guru Nanak Khalsa College** of Arts, Science & Commerce (Autonomous), Matunga East, Mumbai.
