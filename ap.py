
import streamlit as st
import pandas as pd
import plotly.express as px
from Bio.Seq import Seq

# ==================== CONFIG ====================

st.set_page_config(
    page_title="GeneLens | DNA Analyzer",
    page_icon="🧬",
    layout="wide"
)

# ==================== THEME ====================

st.markdown("""
<style>
.stApp { background-color: #F5F0E8; }
.block-container { max-width: 1200px; padding-top: 2rem; padding-bottom: 2rem; }

h1, h2, h3, h4, p, label { color: #304636 !important; }

[data-testid="stMetric"] {
    background: #FFFFFF;
    border: 1px solid #DCE5D5;
    border-radius: 14px;
    padding: 18px;
}

[data-testid="stMetricLabel"],
[data-testid="stMetricValue"],
[data-testid="stMetricLabel"] p {
    color: #304636 !important;
    -webkit-text-fill-color: #304636 !important;
}

.stTextArea textarea,
[data-testid="stTextArea"] textarea {
    background-color: #FFFFFF !important;
    color: #304636 !important;
    -webkit-text-fill-color: #304636 !important;
    caret-color: #304636 !important;
    border: 1.5px solid #C7D3C2 !important;
    border-radius: 12px !important;
    font-size: 15px !important;
    font-family: monospace !important;
    color-scheme: light !important;
    opacity: 1 !important;
}

.stTextArea textarea::placeholder,
[data-testid="stTextArea"] textarea::placeholder {
    color: #8A9688 !important;
    -webkit-text-fill-color: #8A9688 !important;
    opacity: 1 !important;
}

.stTextArea textarea:focus,
[data-testid="stTextArea"] textarea:focus {
    border-color: #526B57 !important;
    box-shadow: 0 0 0 2px rgba(82, 107, 87, 0.15) !important;
    outline: none !important;
}

[data-testid="stFileUploader"] {
    background: #FFFFFF;
    border: 1px solid #DCE5D5;
    border-radius: 12px;
    padding: 12px;
}

.stButton > button, .stDownloadButton > button {
    background: #526B57 !important;
    color: white !important;
    border: none !important;
    border-radius: 10px !important;
    height: 46px !important;
    font-weight: 600 !important;
}

.stButton > button:hover { background: #3E5543 !important; }
.stTabs [aria-selected="true"] { color: #304636 !important; }
hr { border-color: #DCE5D5 !important; }
</style>
""", unsafe_allow_html=True)

# ==================== HELPERS ====================

def parse_fasta(file):
    lines = file.getvalue().decode("utf-8").splitlines()
    headers, sequence = [], []

    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            headers.append(line[1:].strip())
        else:
            sequence.append(line)

    return "".join(sequence).upper(), headers[0] if headers else ""


def display_sequence(title, sequence, description):
    st.markdown(f"#### {title}")
    st.code(sequence, wrap_lines=True)
    st.caption(description)


def show_metrics(items):
    cols = st.columns(len(items))
    for col, (label, value) in zip(cols, items):
        col.metric(label, value)


# ==================== HEADER ====================

st.title("🧬 GeneLens")
st.subheader("DNA Sequence Analysis Toolkit")
st.caption("Explore your sequence. Discover its composition.")
st.divider()

# ==================== INPUT ====================

st.header("📂 Sequence Input")
st.caption("Upload a FASTA file or enter your DNA sequence manually.")

uploaded_file = st.file_uploader(
    "Upload FASTA or sequence file",
    type=["fasta", "fa", "fna", "txt"]
)

if uploaded_file:
    try:
        uploaded_sequence, sequence_id = parse_fasta(uploaded_file)

        if uploaded_sequence:
            st.success("FASTA file loaded successfully!")
            show_metrics([
                ("File Name", uploaded_file.name),
                ("Sequence Length", f"{len(uploaded_sequence)} bp"),
                ("Sequence ID", sequence_id or "Unknown")
            ])
            st.session_state["dna_input"] = uploaded_sequence
        else:
            st.error("No DNA sequence found in uploaded file.")

    except Exception as e:
        st.error(f"Unable to read file: {e}")

st.subheader("🧪 Enter Sequence")

dna_sequence = st.text_area(
    "DNA Sequence",
    placeholder="Paste your DNA sequence here...\nExample: ATGCGTACGTAGCTAGCTAG",
    height=160,
    key="dna_input",
    label_visibility="collapsed"
)

st.caption("Accepted nucleotide characters: A, T, G and C")
analyze = st.button("🔬 Analyze Sequence", use_container_width=True)

# ==================== ANALYSIS ====================

if analyze:
    sequence = dna_sequence.upper().replace(" ", "").replace("\n", "").replace("\r", "").replace("\t", "")

    if not sequence:
        st.error("Please enter or upload a DNA sequence.")

    elif any(base not in "ATGC" for base in sequence):
        st.error("Invalid DNA sequence. Only A, T, G and C are allowed.")

    else:
        length = len(sequence)
        counts = {base: sequence.count(base) for base in "ATGC"}

        gc_content = (counts["G"] + counts["C"]) / length * 100
        at_content = (counts["A"] + counts["T"]) / length * 100

        dna = Seq(sequence)
        rna = str(dna.transcribe())
        reverse_complement = str(dna.reverse_complement())
        protein = str(dna.translate())

        st.success("Sequence analyzed successfully!")

        # ==================== STATISTICS ====================

        st.header("📊 Sequence Overview")

        show_metrics([
            ("Sequence Length", f"{length} bp"),
            ("GC Content", f"{gc_content:.2f}%"),
            ("AT Content", f"{at_content:.2f}%"),
            ("Total Bases", length)
        ])

        # ==================== NUCLEOTIDE COUNTS ====================

        st.header("🧬 Nucleotide Composition")

        show_metrics([
            ("Adenine (A)", counts["A"]),
            ("Thymine (T)", counts["T"]),
            ("Guanine (G)", counts["G"]),
            ("Cytosine (C)", counts["C"])
        ])

        # ==================== CHART ====================

        st.header("📈 Composition Visualization")

        df = pd.DataFrame({
            "Nucleotide": list(counts.keys()),
            "Count": list(counts.values())
        })

        fig = px.pie(
            df,
            names="Nucleotide",
            values="Count",
            hole=0.55,
            color="Nucleotide",
            color_discrete_map={
                "A": "#8EA58C",
                "T": "#D6C7A5",
                "G": "#526B57",
                "C": "#B8C9AE"
            }
        )

        fig.update_layout(
            paper_bgcolor="white",
            plot_bgcolor="white",
            font=dict(color="#304636", size=14),
            legend=dict(font=dict(color="#304636")),
            margin=dict(t=30, b=20, l=20, r=20)
        )

        fig.update_traces(
            textfont=dict(color="#304636", size=14),
            marker=dict(line=dict(color="white", width=2))
        )

        st.plotly_chart(fig, use_container_width=True)

        # ==================== SEQUENCE RESULTS ====================

        st.header("🔬 Sequence Analysis Results")

        results = {
            "🧬 DNA": (sequence, f"Sequence length: {length} base pairs"),
            "🧫 RNA": (rna, f"Sequence length: {len(rna)} nucleotides"),
            "🔄 Reverse Complement": (reverse_complement, f"Sequence length: {len(reverse_complement)} base pairs"),
            "🧪 Protein": (protein, f"Protein length: {len(protein)} amino acids")
        }

        tabs = st.tabs(list(results.keys()))

        for tab, (title, (seq, description)) in zip(tabs, results.items()):
            with tab:
                display_sequence(title, seq, description)

        # ==================== REPORT ====================

        st.divider()
        st.header("📄 Analysis Report")
        st.caption("Download your complete DNA analysis report.")

        report = f"""GENELENS DNA ANALYSIS REPORT

DNA Sequence:
{sequence}

Sequence Length: {length} bp

NUCLEOTIDE COUNT

Adenine (A): {counts["A"]}
Thymine (T): {counts["T"]}
Guanine (G): {counts["G"]}
Cytosine (C): {counts["C"]}

GC Content: {gc_content:.2f}%
AT Content: {at_content:.2f}%

RNA Sequence:
{rna}

Reverse Complement:
{reverse_complement}

Protein Sequence:
{protein}

----------------------------------
Designed & Developed by Gaurav Panchal
Bioinformatics & Data Science
----------------------------------
"""

        st.download_button(
            "⬇️ Download Analysis Report",
            data=report,
            file_name="GeneLens_Analysis_Report.txt",
            mime="text/plain",
            use_container_width=True
        )

# ==================== FOOTER ====================

st.divider()
st.caption("🧬 GeneLens | DNA Sequence Analysis Toolkit")
st.caption("Designed & Developed by Gaurav Panchal")
st.caption("Bioinformatics & Data Science")
