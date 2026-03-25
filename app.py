import streamlit as st
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import io
import re

# ==========================================
# 1. PAGE CONFIGURATION & BRANDING
# ==========================================
st.set_page_config(page_title="Accession Table Generator", page_icon="🧬", layout="wide")

def display_branding():
    st.sidebar.markdown("### Developer Profile")
    st.sidebar.markdown("**Muhammad Mudasar**")
    st.sidebar.markdown("*MPhil Entomologist & Bioinformatician*")
    
    # HTML for clickable social icons
    social_html = """
    <div style="display: flex; gap: 15px; margin-top: 10px;">
        <a href="https://www.linkedin.com/in/mmudasar/" target="_blank">
            <img src="https://cdn-icons-png.flaticon.com/512/174/174857.png" width="30" title="LinkedIn">
        </a>
        <a href="https://www.instagram.com/m.mudassr/" target="_blank">
            <img src="https://cdn-icons-png.flaticon.com/512/1384/1384063.png" width="30" title="Instagram">
        </a>
    </div>
    """
    st.sidebar.markdown(social_html, unsafe_allow_html=True)
    st.sidebar.markdown("---")
    st.sidebar.info("Upload your FASTA, GFF3, and input your target Accession IDs to generate a comprehensively formatted Excel table.")

# ==========================================
# 2. DATA PROCESSING FUNCTIONS
# ==========================================
def parse_gff(gff_file, target_ids, logs):
    gff_data = {}
    decoded_gff = io.StringIO(gff_file.getvalue().decode("utf-8"))
    
    for line in decoded_gff:
        if line.startswith("#"): continue
        parts = line.strip().split("\t")
        if len(parts) < 9: continue
        
        chromosome_id = parts[0]
        feature_type = parts[2]
        start = parts[3]
        end = parts[4]
        attributes = parts[8]
        
        # Check if any target ID is in the attributes column
        for t_id in target_ids:
            if t_id in attributes:
                # Try to extract exact Gene ID from attributes (handles different GFF formats)
                gene_id_match = re.search(r'ID=([^;]+)', attributes)
                gene_id = gene_id_match.group(1) if gene_id_match else t_id
                
                gff_data[t_id] = {
                    "Chr ID": chromosome_id,
                    "Feature Type": feature_type,
                    "Start": start,
                    "End": end,
                    "Gene ID": gene_id
                }
    
    # Log missing GFF data
    for t_id in target_ids:
        if t_id not in gff_data:
            logs.append(f"⚠️ Warning: Accession '{t_id}' not found in GFF file.")
            
    return gff_data

def process_fasta_and_calculate(fasta_file, target_ids, logs):
    fasta_data = {}
    decoded_fasta = io.StringIO(fasta_file.getvalue().decode("utf-8"))
    
    for record in SeqIO.parse(decoded_fasta, "fasta"):
        # Match against target IDs (handles partial matches in long headers)
        matched_id = next((t_id for t_id in target_ids if t_id in record.id), None)
        
        if matched_id:
            seq_str = str(record.seq).upper()
            
            # Data validation: ProtParam fails on ambiguous amino acids (X, B, Z, J)
            if any(char in seq_str for char in ['X', 'B', 'Z', 'J', '*']):
                logs.append(f"⚠️ Warning: Sequence '{matched_id}' contains ambiguous amino acids. Cleaning sequence for calculation.")
                seq_str = re.sub(r'[XBZJ\*]', '', seq_str)

            try:
                analyzer = ProteinAnalysis(seq_str)
                fasta_data[matched_id] = {
                    "Sequence Length": len(seq_str),
                    "Molecular Weight (kDa)": round(analyzer.molecular_weight() / 1000, 2),
                    "Isoelectric Point (pI)": round(analyzer.isoelectric_point(), 2),
                    "Instability Index": round(analyzer.instability_index(), 2),
                    "GRAVY": round(analyzer.gravy(), 3),
                    "Aromaticity": round(analyzer.aromaticity(), 3)
                }
            except Exception as e:
                logs.append(f"❌ Error calculating properties for '{matched_id}': {str(e)}")
                
    # Log missing FASTA data
    for t_id in target_ids:
        if t_id not in fasta_data:
            logs.append(f"⚠️ Warning: Accession '{t_id}' not found in FASTA file.")
            
    return fasta_data

# ==========================================
# 3. MAIN APP UI
# ==========================================
def main():
    display_branding()
    st.title("🧬 Pro Accession Table Generator")
    st.markdown("Automate the extraction of genomic coordinates and physicochemical properties from your FASTA and GFF files.")

    # Layout columns
    col1, col2 = st.columns(2)
    
    with col1:
        st.subheader("1. Upload Files")
        fasta_file = st.file_uploader("Upload Protein FASTA file (.fasta, .fa)", type=["fasta", "fa", "txt"])
        gff_file = st.file_uploader("Upload GFF3 file (.gff, .gff3)", type=["gff", "gff3", "txt"])
        
    with col2:
        st.subheader("2. Target Accessions")
        accession_input = st.text_area("Paste Accession IDs (one per line or comma-separated):", height=150)

    if st.button("Generate Pro Table", type="primary"):
        logs = [] # Initialize system logs
        
        # Validations
        if not fasta_file or not gff_file:
            st.error("❌ Please upload both FASTA and GFF files.")
            return
        if not accession_input.strip():
            st.error("❌ Please provide at least one Accession ID.")
            return
            
        with st.spinner("Processing data with high precision..."):
            # Clean and parse target IDs
            raw_ids = re.split(r'[,\n\r]+', accession_input.strip())
            target_ids = [tid.strip() for tid in raw_ids if tid.strip()]
            
            logs.append(f"✅ Loaded {len(target_ids)} Target Accession IDs.")
            
            # Process files
            gff_data = parse_gff(gff_file, target_ids, logs)
            fasta_data = process_fasta_and_calculate(fasta_file, target_ids, logs)
            
            # Merge Data
            final_data = []
            for t_id in target_ids:
                row = {"Query Accession": t_id}
                
                # Add GFF Data if exists, else add None
                g_data = gff_data.get(t_id, {})
                row.update({
                    "Gene ID": g_data.get("Gene ID", "N/A"),
                    "Chr ID": g_data.get("Chr ID", "N/A"),
                    "Start Pos": g_data.get("Start", "N/A"),
                    "End Pos": g_data.get("End", "N/A")
                })
                
                # Add FASTA/ProtParam Data if exists, else add None
                f_data = fasta_data.get(t_id, {})
                row.update({
                    "Seq Length": f_data.get("Sequence Length", "N/A"),
                    "Mol Weight (kDa)": f_data.get("Molecular Weight (kDa)", "N/A"),
                    "pI": f_data.get("Isoelectric Point (pI)", "N/A"),
                    "Instability Index": f_data.get("Instability Index", "N/A"),
                    "GRAVY": f_data.get("GRAVY", "N/A")
                })
                final_data.append(row)
                
            df = pd.DataFrame(final_data)
            
            # Display Success and Data
            st.success("Analysis Complete!")
            st.dataframe(df, use_container_width=True)
            
            # Excel Generation
            output = io.BytesIO()
            with pd.ExcelWriter(output, engine='openpyxl') as writer:
                df.to_excel(writer, index=False, sheet_name='Accession_Data')
            excel_data = output.getvalue()
            
            st.download_button(
                label="📥 Download Formatted Excel File",
                data=excel_data,
                file_name="Accession_Physicochemical_Data.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
            )
            
            # Display System Logs
            with st.expander("🛠️ System Logs & Error Reports (Click to expand)"):
                for log in logs:
                    if "❌" in log: st.error(log)
                    elif "⚠️" in log: st.warning(log)
                    else: st.success(log)

if __name__ == "__main__":
    main()