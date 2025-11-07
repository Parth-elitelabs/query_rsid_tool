import streamlit as st
from query import query_rsid, format_output
from datetime import datetime

# ==========================
# CONFIGURATION
# ==========================
# ✅ Set your fixed database path here
DB_PATH = "/mnt/c/Users/PGX/database/scripts/genomic_consolidated_clean.db"
# (Change this to wherever your actual .db file lives on the deployment server)

# ==========================
# STREAMLIT APP
# ==========================
st.set_page_config(page_title="Genomic Variant Query Tool", page_icon="🧬", layout="centered")

st.title("🧬 Genomic Variant Query Tool")
st.markdown("""
Easily generate detailed **genetic variant reports** for any `rsID`.

This tool uses the internal consolidated genomic database.  
Just enter an rsID below and click **Generate Report**.
""")

# Input for rsID
rsid = st.text_input("🧫 Enter rsID (e.g. rs1234567)")

# Run query button
if st.button("Generate Report"):
    if not rsid:
        st.error("Please enter an rsID.")
    else:
        if not rsid.startswith("rs"):
            rsid = "rs" + rsid
        
        with st.spinner(f"Querying database for {rsid}..."):
            try:
                start = datetime.now()
                results = query_rsid(DB_PATH, rsid)
                output = format_output(rsid, results)
                elapsed = (datetime.now() - start).total_seconds()

                st.success(f"✅ Report generated in {elapsed:.2f} seconds")

                # Download button
                st.download_button(
                    label="💾 Download Report",
                    data=output,
                    file_name=f"{rsid}_report.txt",
                    mime="text/plain"
                )

                # Preview
                st.markdown("### 🧾 Report Preview")
                st.text_area("", output[:2000] + ("..." if len(output) > 2000 else ""), height=400)

            except Exception as e:
                st.error(f"❌ Error: {str(e)}")
