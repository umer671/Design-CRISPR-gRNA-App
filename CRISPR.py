# ---- Imports ----
import streamlit as st
import pandas as pd
import re
import plotly.express as px
from Bio.Seq import Seq

# ---- Page Configuration ----
st.set_page_config(
    page_title="CRISPR gRNA Designer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# ---- Custom Background Style ----
st.markdown(
    """
    <style>
    .stApp {
        background-image: url("https://images.unsplash.com/photo-1532094349884-543bc11b234d?ixlib=rb-4.0.3");
        background-size: cover;
        background-attachment: fixed;
    }
    .css-18e3th9 {
        background-color: rgba(255, 255, 255, 0.8);
        border-radius: 10px;
        padding: 2rem;
    }
    </style>
    """,
    unsafe_allow_html=True
)

# ---- Title ----
st.markdown("""
<h1 style='text-align: center; color: #4a8bc9; font-family: "Arial", sans-serif;'>
    🧬 CRISPR-Cas9 gRNA Designer
</h1>
<p style='text-align: center; font-size: 1.1em;'>
    Design optimal guide RNAs for your CRISPR experiments
</p>
""", unsafe_allow_html=True)

# ---- Sidebar Parameters ----
with st.sidebar:
    st.header("🧬 Design Parameters")
    
    # 1. gRNA Length Control
    gRNA_length = st.slider(
        "Length of gRNA (nt)", 
        min_value=15, 
        max_value=30, 
        value=20,
        help="Standard length is 20 nucleotides"
    )
    
    # 2. GC Content Range (existing)
    min_gc = st.slider(
        "Minimum GC Content (%)", 
        0, 100, 40,
        help="Lower bound for GC percentage"
    )
    max_gc = st.slider(
        "Maximum GC Content (%)", 
        0, 100, 60,
        help="Upper bound for GC percentage"
    )
    
    # 3. PAM Sequence (existing)
    pam_seq = st.text_input(
        "PAM Sequence", 
        "NGG",
        help="Protospacer Adjacent Motif (N = any base)"
    ).upper()
    
    # Optional: Visual separator
    st.markdown("---")
    
    # Reset button
    if st.button("Reset to Defaults"):
        st.session_state.clear()

# ---- Functions ----
def gc_content(seq):
    gc = seq.count("G") + seq.count("C")
    return (gc / len(seq)) * 100 if len(seq) > 0 else 0

def calculate_off_target_score(gRNA):
    score = 0
    if 'TTTT' in gRNA:
        score += 2
    if gc_content(gRNA[:5]) > 60:
        score -= 1
    return score

def find_gRNAs(dna_seq, pam="NGG"):
    pattern = pam.replace("N", "[ATCG]")
    gRNAs = []
    for match in re.finditer(f"(?=({pattern}))", dna_seq):
        pam_start = match.start(1)
        if pam_start >= 20:
            gRNA = dna_seq[pam_start - 20:pam_start]
            pam_found = dna_seq[pam_start:pam_start + len(pam)]
            gRNAs.append((gRNA, pam_found, pam_start))
    return gRNAs

# ---- Input Section ----
input_type = st.radio("Input Type", ["Paste DNA", "Upload FASTA"])
sequence = ""

if input_type == "Paste DNA":
    sequence = st.text_area("Paste DNA sequence:", height=150).upper().replace(" ", "").replace("\n", "")
else:
    uploaded_file = st.file_uploader("Upload FASTA file", type=["fasta", "fa"])
    if uploaded_file:
        from Bio import SeqIO
        record = SeqIO.read(uploaded_file, "fasta")
        sequence = str(record.seq).upper()
# ---- Custom Analyze Button Style ----
st.markdown("""
    <style>
    .analyze-button button {
        background: linear-gradient(to right, #4a8bc9, #50c9c3);
        color: white;
        font-size: 16px;
        font-weight: bold;
        border: none;
        border-radius: 8px;
        padding: 10px 24px;
        transition: 0.3s;
    }
    .analyze-button button:hover {
        background: linear-gradient(to right, #50c9c3, #4a8bc9);
        transform: scale(1.05);
    }
    </style>
""", unsafe_allow_html=True)

analyze = st.container()
with analyze:
    col = st.columns([1, 2, 1])[1]
    with col:
        run_analysis = st.button("🔬 Analyze Sequence", key="analyze", help="Click to process the DNA sequence")

# ---- Processing ----
if run_analysis and sequence:


# ---- Processing ----
 if sequence:
    
    gRNAs = find_gRNAs(sequence, pam_seq)
    filtered = [
        (g, p, pos, round(gc_content(g), 2), calculate_off_target_score(g))
        for (g, p, pos) in gRNAs
        if min_gc <= gc_content(g) <= max_gc
    ]
    rev_seq = str(Seq(sequence).reverse_complement())


    if filtered:
        df = pd.DataFrame(filtered, columns=["gRNA", "PAM", "Position", "GC Content (%)", "Off-Target Score"])
        st.success(f"✅ Found {len(df)} matching gRNAs")
        st.dataframe(df)

        # ---- Plotting ----
        st.subheader("GC Content Distribution")
        fig = px.histogram(df, x="GC Content (%)", nbins=20,
                           title="Distribution of gRNA GC Content",
                           color_discrete_sequence=['#4a8bc9'])
        st.plotly_chart(fig, use_container_width=True)

        # ---- Sequence Highlighting ----
        st.subheader("Sequence Visualization")
        display_seq = list(sequence)
        for g, p, pos, gc, score in filtered:
            start = pos - 20
            end = pos + len(p)
            for i in range(start, end):
                if i < len(display_seq):
                    if i < pos:
                        display_seq[i] = f'<span style="color: #ff6b6b; font-weight: bold;">{display_seq[i]}</span>'
                    else:
                        display_seq[i] = f'<span style="color: #4a8bc9; font-weight: bold;">{display_seq[i]}</span>'
        st.markdown(f'<div style="font-family: monospace; white-space: pre-wrap;">{"".join(display_seq)}</div>',
                    unsafe_allow_html=True)

        # ---- Download Buttons ----
        st.subheader("Export Options")
        col1, col2 = st.columns(2)
        with col1:
            st.download_button("Download CSV", df.to_csv(index=False), "gRNA_results.csv", mime="text/csv")
        with col2:
            st.download_button("Download FASTA",
                               "\n".join(f">gRNA_{i+1}_pos_{row['Position']}\n{row['gRNA']}{row['PAM']}"
                                         for i, row in df.iterrows()),
                               "gRNAs.fasta", mime="text/plain")
    else:
        st.warning("No gRNAs found with the given filters.")
