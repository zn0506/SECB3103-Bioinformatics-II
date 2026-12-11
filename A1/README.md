# SECB3103 Assignment 1 — Conservation & Connectivity

**Seed:** MAPK1 (matric last digit 3). This is a working implementation template, integrated into the course app; live dataset not yet fetched.

## Run from the course repository root

```powershell
python -m pip install -r requirements.txt
python -m pytest A1/tests -q
python -m A1.conservation.prepare --seed MAPK1
python -m streamlit run app.py
```

The first preparation run requires internet. Raw dated responses are saved in `A1/data/MAPK1/raw/`; the dataset and computed alignments are saved in `A1/data/MAPK1/dataset.json` and `results.json`. Re-running uses the cache. The course launcher already integrates this assignment. No dataset or conclusions are fabricated.

## Code walkthrough

| File | What it does |
| --- | --- |
| `conservation/retrieve.py` | `APIClient.fetch` caches dated JSON; `retrieve_ppi_string` calls STRING; `reviewed_sequences` queries UniProt; `retrieve_dataset` filters and saves 21 proteins and their interactions. |
| `conservation/analysis.py` | `pairwise_align`: own Needleman–Wunsch DP. `build_msa`: reference-anchored centre-star alignment. `sp_score`: sum over all pairs/columns. `column_entropy`: non-gap entropy. `conservation_score`: average of valid columns. |
| `conservation/network.py` | Converts interaction rows to a NetworkX undirected graph and calculates all five centralities. |
| `conservation/prepare.py` | One-time online data step and cached per-family alignments/conservation for offline app use. |
| `conservation/page.py` | Four Streamlit tabs to show raw PPI rows, graph, centralities, alignments, per-column conservation, correlations and answer. |
| `tests/test_analysis.py` | Checks the lecture examples, MSA invariants, conservation and isolated nodes. |

### How the alignment works

For two sequences `A`, `B`, a dynamic-programming matrix stores the best score of aligning the first `i` letters of A and first `j` of B:

`D[i,j] = max(D[i-1,j-1] + substitution, D[i-1,j]-2, D[i,j-1]-2)`

The substitution is `+2` for a match and `-1` for a mismatch. Traceback reconstructs the aligned strings. For a family, choose the longest sequence as reference, align every member pairwise against it, and combine reference-relative insertion positions, padding other rows with gaps. This produces equal-length rows while preserving the original residues. It is a practical star MSA, not guaranteed globally optimal.

For each column, ignore `-` when calculating Shannon entropy `H = -Σ p_i log2(p_i)`. Include the column in the family score only if **no more than half** its rows are gaps, then score it `log2(20)-H`. A high mean means stronger residue conservation under this definition.

### Network and correlations

Edges use STRING combined confidence >= 0.7. Centralities are calculated on an **unweighted, undirected graph**, because the task asks for five structural centrality measures; the original confidence stays in the edge table. Degree measures direct hubs; betweenness captures bridging; closeness captures shorter network distances; eigenvector rewards high-centrality neighbours; PageRank distributes importance through neighbours. Spearman's rho tests monotonic association between 21 families' mean conservation and each centrality.

## Sources

Assignment PDF: SECB3103 Assignment 1 (20262027-01), especially pages 1–5.
STRING API: https://string-db.org/help/api/
UniProt API reference: https://www.uniprot.org/help/api_queries
