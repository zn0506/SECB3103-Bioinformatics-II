import streamlit as st

from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Set email address
Entrez.email = "wongzi.ning@graduate.utm.my"


# Function 1: Retrieve protein sequence data
def retrieve_data(id):
    """Retrieve a protein FASTA record using a UniProt ID."""

    handle = Entrez.efetch(
        db="protein",
        id=id,
        rettype="fasta",
        retmode="text"
    )

    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()

    return record


# Function 2: Perform basic protein sequence analysis
def get_basic_analysis(sequence):
    """Analyse basic properties of a protein sequence."""

    sequence = str(sequence)

    # Create a ProteinAnalysis object
    seq_analysis = ProteinAnalysis(sequence)

    # Calculate protein properties
    seq_length = len(sequence)
    amino_acid_composition = seq_analysis.count_amino_acids()
    molecular_weight = seq_analysis.molecular_weight()
    isoelectric_point = seq_analysis.isoelectric_point()

    # Return multiple analysis outcomes
    return (
        seq_length,
        amino_acid_composition,
        molecular_weight,
        isoelectric_point
    )


# Streamlit application interface
def main():
    left, right = st.columns([1, 2.4], gap="large")
    with left:
        with st.container(border=True, key="dashboard_query_input"):
            st.subheader("Query Parameters")
            st.caption("Lab 1 · Protein Retrieval")
            protein_id = st.text_input("Enter UniProt ID", key="lab1_input", placeholder="e.g. P28482")
            retrieve = st.button("Retrieve Protein", type="primary", use_container_width=True)
            st.caption("Fetch a protein FASTA record and calculate basic sequence properties.")
            if retrieve:
                if not protein_id.strip():
                    st.warning("Please enter UniProt ID")
                else:
                    try:
                        with st.spinner("Retrieving protein..."):
                            record = retrieve_data(protein_id.strip())
                            st.session_state["lab1_display_record"] = record
                    except Exception as e:
                        st.error(f"Unable to retrieve protein: {e}")
    with right:
        with st.container(border=True, key="dashboard_query_result"):
            st.subheader("Query Result")
            record = st.session_state.get("lab1_display_record")
            if record is None:
                st.info("Enter a protein accession and select Retrieve Protein to begin.")
                return
            st.markdown(f"### {record.id}")
            st.write("**Name:**", record.name)
            st.write("**Description:**", record.description)
            sequence = str(record.seq)
            try:
                length, composition, mw, pi = get_basic_analysis(record.seq)
                a, b, c = st.columns(3)
                a.metric("Sequence length", f"{length} aa")
                b.metric("Molecular weight (Da)", f"{mw:.2f}")
                c.metric("Isoelectric point", f"{pi:.2f}")
            except Exception as e:
                composition = None
                st.error(f"Unable to analyse protein: {e}")
            st.markdown("### Protein Sequence")
            st.code("\n".join(sequence[i:i+60] for i in range(0, len(sequence), 60)), language=None)
            if composition is not None:
                st.markdown("### Amino Acid Composition")
                st.write(", ".join(f"{aa}: {count}" for aa, count in composition.items()))


# Streamlit executes the script with __name__ == "__main__", so the interface
# above still appears when the file is run with `streamlit run`.  Importing the
# module (as the Lab 2 app does, to reuse retrieve_data/get_basic_analysis)
# now only loads the two functions and does not draw the Lab 1 page.
if __name__ == "__main__":
    main()
