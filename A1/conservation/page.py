"""Import render_page() into your existing multipage course app."""
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
import streamlit as st
from scipy.stats import spearmanr

from A1.conservation.analysis import column_conservation
from A1.conservation.network import generate_network, get_centralities
from A1.conservation.prepare import prepare
from A1.conservation.retrieve import retrieve_dataset

MEASURES = ['degree', 'betweenness', 'closeness', 'eigenvector', 'pagerank']
EXPLANATIONS = {
    'degree': 'More direct interaction partners (hub protein).',
    'betweenness': 'Connects regions by appearing on shortest paths.',
    'closeness': 'On average, fewer steps from other proteins.',
    'eigenvector': 'Connects to other well-connected proteins.',
    'pagerank': 'Receives importance from important neighbours.',
}


def render_page(data_root=Path(__file__).resolve().parents[1] / 'data'):
    st.title('Are well-connected proteins well conserved?')
    st.caption('SECB3103 Assignment 1 | STRING confidence ≥ 0.70 | Reviewed UniProt sequences')
    left, right = st.columns([1, 3], gap="large")
    with left:
        with st.container(border=True, key='dashboard_conservation_input'):
            st.subheader('Analysis Settings')
            seed = st.text_input('Seed protein (last matric digit 3 → MAPK1)', value='MAPK1').strip().upper()
            if not seed or not seed.isalnum():
                st.error('Enter a valid gene symbol.')
                return
            root = Path(data_root) / seed
            cached = (root / 'dataset.json').exists() and (root / 'results.json').exists()
            if not cached:
                st.warning('No complete cached dataset for this seed. Run preparation once while online.')
                st.code(f'python -m A1.conservation.prepare --seed {seed}')
                return
            st.success('Offline dataset available')
            st.metric('STRING confidence threshold', '0.70')
            st.caption('Reviewed UniProt sequences · at least 3 species per family.')
    with right:
        with st.container(border=True, key="dashboard_conservation_result"):
            dataset = retrieve_dataset(seed, root, offline=True)
            results = prepare(seed, Path(data_root), offline=True)
            proteins = dataset['proteins']
            ppi = pd.DataFrame(dataset['network'])
            graph = generate_network(ppi, proteins=proteins)
            centralities = get_centralities(graph)
            conservation = pd.DataFrame([{'protein': gene, **results['summaries'][gene]}
                                         for gene in proteins])
            joined = centralities.merge(conservation, on='protein', validate='one_to_one')
            tab1, tab2, tab3, tab4 = st.tabs(['1 · PPI network', '2 · Centrality',
                                              '3 · Conservation', '4 · Interpretation'])
            with tab1:
                st.write(f"Data retrieved (UTC): **{dataset['retrieved_utc']}**")
                c1, c2, c3 = st.columns(3)
                c1.metric('Proteins / nodes', graph.number_of_nodes())
                c2.metric('Interactions / edges', graph.number_of_edges())
                c3.metric('STRING threshold', '0.70')
                st.subheader('Interactions among selected 21 proteins')
                st.dataframe(ppi, use_container_width=True)
                fig, ax = plt.subplots(figsize=(9, 6))
                positions = nx.spring_layout(graph, seed=42, weight=None)
                nx.draw_networkx(graph, positions, ax=ax, node_size=850, font_size=8,
                                 node_color=['#65c4bd' if n == seed else '#b6dce2' for n in graph],
                                 edge_color='#a0b5bf', width=1.0, font_color='#163448')
                ax.axis('off')
                st.pyplot(fig)

                plt.close(fig)

                with st.expander('Selected proteins and skipped candidates'):
                    st.write(', '.join(proteins))
                    st.write(f"Skipped during filtering: {', '.join(dataset['skipped']) or 'none'}")
            with tab2:
                st.subheader('Centralities of every protein')
                st.dataframe(centralities.style.format({m: '{:.4f}' for m in MEASURES}),
                             use_container_width=True)
                selection = st.selectbox('Show ranking for', MEASURES, key='centrality_rank')
                st.info(EXPLANATIONS[selection])
                ranked = centralities.sort_values(selection, ascending=False)
                fig, ax = plt.subplots(figsize=(7, 5))
                ax.barh(ranked['protein'], ranked[selection], color='#087E86')
                ax.invert_yaxis()
                ax.set_xlabel(selection.title())
                fig.tight_layout()
                st.pyplot(fig)
                plt.close(fig)
            with tab3:
                gene = st.selectbox('Choose protein family', proteins)
                family = results['alignments'][gene]
                columns = pd.DataFrame(column_conservation(family))
                detail = results['summaries'][gene]
                st.write(f"**{gene}** · {detail['species_count']} species · "
                         f"MSA length {detail['alignment_length']} · "
                         f"SP score {detail['sp_score']} · "
                         f"Mean conservation {detail['conservation']:.4f} bits")
                st.caption('Grey/missing positions have >50% gaps and do not contribute to the family mean.')
                st.line_chart(columns.set_index('position')['conservation'])
                st.dataframe(columns, use_container_width=True)
                st.subheader('Aligned sequences (fixed-width, wrapped)')
                width = 65
                lines = []
                aln_length = len(next(iter(family.values())))
                for start in range(0, aln_length, width):
                    lines.append(f'Columns {start+1}–{min(start+width, aln_length)}')
                    lines.extend(f'{name:22} {sequence[start:start+width]}' for name, sequence in family.items())
                    lines.append('')
                st.code('\n'.join(lines), language=None)
            with tab4:
                st.subheader('Conservation vs centrality')
                centrality = st.selectbox('Choose centrality measure for scatter plot', MEASURES, key='scatter')
                fig, ax = plt.subplots(figsize=(7, 5))
                ax.scatter(joined[centrality], joined['conservation'], color='#087e86', alpha=.85)
                ax.grid(alpha=.18)
                for row in joined.itertuples():
                    if row.protein in [seed, 'MAPK3', 'PEA15', 'MYC']:
                        ax.annotate(
                            row.protein,
                            (getattr(row, centrality), row.conservation),
                            xytext=(-8, -14) if row.protein == seed else (5, 6),
                            ha='right' if row.protein == seed else 'left',
                            textcoords='offset points',
                            fontsize=8
                        )

                ax.set(xlabel=centrality.title(), ylabel='Mean conservation (bits)')
                fig.tight_layout()
                st.pyplot(fig)
                plt.close(fig)
                comparisons = []
                for measure in MEASURES:
                    outcome = spearmanr(joined[measure], joined['conservation'])
                    comparisons.append({'Measure': measure.title(), 'Spearman rho': outcome.statistic,
                                        'p-value': outcome.pvalue})
                corr = pd.DataFrame(comparisons)
                st.dataframe(corr, use_container_width=True)
        
                degree_result = corr.set_index('Measure').loc['Degree']
                rho = degree_result['Spearman rho']
                p_value = degree_result['p-value']
                st.subheader('Analysis Summary')
                m1, m2, m3 = st.columns(3)
                m1.metric('Degree Spearman rho', f'{rho:.3f}')
                m2.metric('p-value', f'{p_value:.3f}')
                m3.metric('Significance (0.05)', 'Undefined' if pd.isna(p_value) else ('Significant' if p_value < .05 else 'Not significant'))
                st.markdown('#### Key Findings')
                if pd.isna(rho):
                    finding = 'The degree correlation is undefined.'
                elif pd.isna(p_value):
                    finding = f'Degree correlation is {rho:.3f}; significance could not be assessed.'
                elif rho > 0 and p_value < .05:
                    finding = 'Degree shows a statistically significant positive association with conservation in this sample.'
                else:
                    finding = 'The degree result provides insufficient evidence that more connected proteins are more conserved in this sample.'
                st.write(f"{finding} Across the five measures, correlations range from {corr['Spearman rho'].min():.3f} to {corr['Spearman rho'].max():.3f}. Correlation does not establish causation. Treat p-values as exploratory because network observations may not be independent.")
                with st.expander('Study Limitations'):
                    st.markdown(f"**Network sampling:** Only {len(proteins)} proteins from the {seed} neighbourhood are included. STRING associations can reflect research coverage rather than direct physical binding.\n\n**Species coverage:** Families contain different numbers and sets of species, with different evolutionary distances, which may affect conservation scores independently of connectivity.")

                st.caption(
                    'Degree, betweenness, closeness and eigenvector '
                    'centralities use unweighted network connections. '
                    'PageRank uses STRING confidence scores as edge weights. '
                    'All edges satisfy the 0.70 confidence threshold.'
                )