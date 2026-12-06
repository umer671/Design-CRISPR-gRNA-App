# CRISPR-Cas9 gRNA Designer:
A lightweight, interactive Streamlit web application for identifying, scoring, and visualizing optimal guide RNAs (gRNAs) from target DNA sequences.

**Key Features**

- Flexible Input: Paste raw DNA sequences or upload .fasta / .fa files (automatically sanitized and formatted).
- Custom Filtering: Configure gRNA length (15–30 nt), GC content bounds (40%–60%), and custom PAM sequences (supports N wildcards, default NGG).
- Automated Scoring: Computes GC% and heuristic off-target penalties (flagging TTTT termination motifs and high 5' seed GC content).
- Interactive Visualizations:
  - Sortable candidate table with positions, PAM sites, GC%, and off-target scores.
  - Plotly GC content distribution histogram.
  - Color-coded DNA sequence viewer highlighting matched gRNAs (red) and PAM sites (blue).
- One-Click Export: Download filtered candidates as gRNA_results.csv or gRNAs.fasta.

**Quick Start**

1. Prerequisites:
Ensure Python 3.8+ is installed, then clone the repository and install dependencies:

git clone https://github.com/yourusername/crispr-grna-designer.git
cd crispr-grna-designer
pip install streamlit pandas plotly biopython

2. Run the App:
streamlit run app.py
Open http://localhost:8501 in your browser, configure your parameters in the sidebar, input your target sequence, and click Analyze Sequence.
