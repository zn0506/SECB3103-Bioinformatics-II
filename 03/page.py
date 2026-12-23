"""Streamlit page for Lab 3: Sequence Matching."""

from __future__ import annotations

import csv
import html
import io
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

LAB3_DIR = Path(__file__).resolve().parent
if str(LAB3_DIR) not in sys.path:
    sys.path.insert(0, str(LAB3_DIR))

from matching_core import (  # noqa: E402
    SAMPLE_GENOMES,
    ReadMatchResult,
    fetch_genome,
    gc_content,
    parse_fastq,
    revcomp,
    run_matching,
)

CUSTOM_ACCESSION = "Custom NCBI Accession"


def _format_offsets(offsets: list[int]) -> str:
    if not offsets:
        return "-"
    return ", ".join(str(x) for x in offsets)


def _results_dataframe(results: list[ReadMatchResult]) -> pd.DataFrame:
    rows = []
    for r in results:
        rows.append(
            {
                "name": r.name,
                "matched": r.matched,
                "count": r.match_count,
                "strand": r.strand,
                "offsets": _format_offsets(r.all_offsets),
            }
        )
    return pd.DataFrame(rows)


def _report_dataframe(results: list[ReadMatchResult]) -> pd.DataFrame:
    rows = []
    for r in results:
        rows.append(
            {
                "name": r.name,
                "strand": r.strand,
                "offsets": _format_offsets(r.all_offsets),
            }
        )
    return pd.DataFrame(rows)


def _report_csv(results: list[ReadMatchResult]) -> str:
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["name", "strand", "offsets"])
    for r in results:
        writer.writerow([r.name, r.strand, _format_offsets(r.all_offsets)])
    return buf.getvalue()


def _render_read_alignment(
    genome: str,
    read_result: ReadMatchResult,
    offset: int,
    is_reverse: bool,
    flank: int = 10,
) -> str:
    """Render HTML showing the read drawn under the matching genome region."""
    pattern = revcomp(read_result.sequence) if is_reverse else read_result.sequence
    m = len(pattern)
    start = max(0, offset - flank)
    end = min(len(genome), offset + m + flank)

    genome_slice = genome[start:end]
    left_pad = offset - start
    right_pad = end - (offset + m)

    mid_chars = []
    for i in range(m):
        if genome[offset + i] == pattern[i]:
            mid_chars.append("|")
        else:
            mid_chars.append(" ")

    read_line = (" " * left_pad) + pattern + (" " * right_pad)
    mid_line = (" " * left_pad) + "".join(mid_chars) + (" " * right_pad)

    label_read = "Read (revcomp)" if is_reverse else "Read (forward)"
    return (
        "<div class='aln'>"
        f"<div class='ln'><span class='lbl'>Genome {start:>6}</span>"
        f"{html.escape(genome_slice)}<span class='end'>  {end}</span></div>"
        f"<div class='ln'><span class='lbl'></span>{html.escape(mid_line)}</div>"
        f"<div class='ln'><span class='lbl'>{label_read:<13}</span>"
        f"{html.escape(read_line)}</div>"
        "</div>"
    )


def _render_genome_tab() -> None:
    left, right = st.columns([1, 2.2], gap="large")
    with left:
        with st.container(border=True, key="dashboard_lab3_genome_input"):
            st.subheader("Genome Source")
            st.caption("Select a sample phage genome or enter any NCBI nuccore accession.")

            options = list(SAMPLE_GENOMES.keys()) + [CUSTOM_ACCESSION]
            choice = st.selectbox("Organism / Source", options, key="lab3_genome_choice")

            if choice == CUSTOM_ACCESSION:
                accession = st.text_input(
                    "NCBI Accession",
                    key="lab3_custom_acc",
                    placeholder="e.g. NC_001416.1",
                ).strip()
            else:
                accession = SAMPLE_GENOMES[choice]
                st.text_input(
                    "NCBI Accession",
                    value=accession,
                    disabled=True,
                    key="lab3_preset_acc",
                )

            if st.button("Fetch Genome", type="primary", use_container_width=True):
                if not accession:
                    st.warning("Please enter an NCBI accession number.")
                else:
                    try:
                        with st.spinner(f"Fetching {accession} from NCBI..."):
                            description, sequence = fetch_genome(accession)
                        st.session_state["lab3_genome"] = {
                            "accession": accession,
                            "description": description,
                            "sequence": sequence,
                            "length": len(sequence),
                            "gc": gc_content(sequence),
                        }
                        # Clear stale matching results when genome changes.
                        st.session_state.pop("lab3_match_state", None)
                        st.success(f"Loaded {accession} ({len(sequence):,} bases).")
                    except Exception as exc:
                        st.error(f"Could not fetch genome: {exc}")

    with right:
        with st.container(border=True, key="dashboard_lab3_genome_output"):
            st.subheader("Genome Summary")
            genome = st.session_state.get("lab3_genome")
            if not genome:
                st.info("Choose a sample genome or enter an NCBI accession and click Fetch Genome.")
                return

            st.markdown(f"**Accession:** `{genome['accession']}`")
            st.markdown(f"**Description:** {genome['description']}")

            c1, c2 = st.columns(2)
            c1.metric("Length (bases)", f"{genome['length']:,}")
            c2.metric("GC Content", f"{genome['gc']:.2f}%")

            with st.expander("Sequence preview (first 500 bases)", expanded=False):
                seq = genome["sequence"]
                st.code(seq[:500] + ("..." if len(seq) > 500 else ""), language=None)


def _render_matching_tab() -> None:
    genome = st.session_state.get("lab3_genome")
    if not genome:
        st.info("Fetch a genome in **Tab 1 · Genome** first.")
        return

    with st.container(border=True, key="dashboard_lab3_match_input"):
        st.subheader("Matching Parameters")
        st.caption(
            f"Active genome: `{genome['accession']}` ({genome['length']:,} bases)"
        )

        uploaded = st.file_uploader(
            "Upload FASTQ reads file",
            type=["fastq", "fq", "txt"],
            key="lab3_fastq_upload",
        )

        reads_all = []
        if uploaded is not None:
            try:
                raw_text = uploaded.getvalue().decode("utf-8", errors="replace")
                reads_all = parse_fastq(raw_text)
                st.caption(f"Parsed **{len(reads_all):,}** reads from `{uploaded.name}`.")
            except Exception as exc:
                st.error(f"Could not parse FASTQ file: {exc}")
                return

        col_n, col_alg = st.columns([1, 2])
        with col_n:
            max_val = max(1, len(reads_all)) if reads_all else 100
            default_val = min(100, max_val)
            num_reads = st.number_input(
                "Number of reads to match",
                min_value=1,
                max_value=max_val,
                value=default_val,
                step=1,
                key="lab3_num_reads",
            )
        with col_alg:
            algorithm = st.radio(
                "Algorithm",
                ["Naive", "Boyer-Moore", "Both"],
                horizontal=True,
                key="lab3_algorithm",
            )

        run_clicked = st.button(
            "Run Matching",
            type="primary",
            disabled=(not reads_all),
            use_container_width=False,
        )

        if run_clicked and reads_all:
            subset = reads_all[: int(num_reads)]
            seq = genome["sequence"]
            runs: dict[str, tuple[list[ReadMatchResult], float]] = {}

            with st.spinner(f"Matching {len(subset)} reads..."):
                if algorithm in ("Naive", "Both"):
                    runs["Naive"] = run_matching(subset, seq, "Naive")
                if algorithm in ("Boyer-Moore", "Both"):
                    runs["Boyer-Moore"] = run_matching(subset, seq, "Boyer-Moore")

            st.session_state["lab3_match_state"] = {
                "genome_accession": genome["accession"],
                "genome_description": genome["description"],
                "genome_length": genome["length"],
                "num_reads": len(subset),
                "algorithm": algorithm,
                "runs": runs,
            }

    state = st.session_state.get("lab3_match_state")
    if not state:
        return

    if state["genome_accession"] != genome["accession"]:
        st.warning(
            "The active genome has changed since the last run. Click **Run Matching** to update."
        )

    runs = state["runs"]
    with st.container(border=True, key="dashboard_lab3_match_output"):
        st.subheader("Matching Results")

        if state["algorithm"] == "Both":
            naive_res, naive_time = runs["Naive"]
            bm_res, bm_time = runs["Boyer-Moore"]

            identical = all(
                a.forward_offsets == b.forward_offsets
                and a.reverse_offsets == b.reverse_offsets
                for a, b in zip(naive_res, bm_res)
            )
            if identical:
                st.success("Both algorithms returned identical offsets for all reads.")
            else:
                st.error("Mismatch detected between Naive and Boyer-Moore offsets!")

            c_left, c_right = st.columns(2, gap="medium")
            with c_left:
                st.markdown("#### Naive")
                st.metric("Execution Time", f"{naive_time:.4f} s")
                st.dataframe(_results_dataframe(naive_res), use_container_width=True, height=340)
            with c_right:
                st.markdown("#### Boyer-Moore")
                st.metric("Execution Time", f"{bm_time:.4f} s")
                st.dataframe(_results_dataframe(bm_res), use_container_width=True, height=340)

            primary_results = bm_res
        else:
            alg_name = state["algorithm"]
            res, elapsed = runs[alg_name]
            st.metric(f"{alg_name} Execution Time", f"{elapsed:.4f} s")
            st.dataframe(_results_dataframe(res), use_container_width=True, height=360)
            primary_results = res

        st.divider()
        st.subheader("Read Alignment Viewer")
        st.caption("Select a read to draw it under the matching region of the genome.")

        read_names = [r.name for r in primary_results]
        chosen_name = st.selectbox("Choose read", read_names, key="lab3_view_read")
        chosen = next(r for r in primary_results if r.name == chosen_name)

        if not chosen.matched:
            st.info(f"Read `{chosen.name}` did not match the genome on either strand.")
            return

        occurrences: list[tuple[str, int, bool]] = []
        for off in chosen.forward_offsets:
            occurrences.append((f"Forward at offset {off}", off, False))
        for off in chosen.reverse_offsets:
            occurrences.append((f"Reverse complement at offset {off}", off, True))

        if len(occurrences) == 1:
            label, off, is_rev = occurrences[0]
            st.caption(label)
        else:
            labels = [o[0] for o in occurrences]
            picked = st.selectbox("Match occurrence", labels, key="lab3_view_occ")
            label, off, is_rev = next(o for o in occurrences if o[0] == picked)

        st.markdown(
            _render_read_alignment(genome["sequence"], chosen, off, is_rev),
            unsafe_allow_html=True,
        )


def _render_report_tab() -> None:
    state = st.session_state.get("lab3_match_state")
    if not state:
        st.info("Run sequence matching in **Tab 2 · Matching** first.")
        return

    runs = state["runs"]
    primary_alg = "Boyer-Moore" if "Boyer-Moore" in runs else next(iter(runs))
    results, _ = runs[primary_alg]

    total = len(results)
    matched = sum(1 for r in results if r.matched)
    unmatched = total - matched
    forward_count = sum(1 for r in results if r.forward_offsets)
    rev_only_count = sum(
        1 for r in results if not r.forward_offsets and r.reverse_offsets
    )

    matched_pct = (matched / total * 100.0) if total else 0.0
    unmatched_pct = (unmatched / total * 100.0) if total else 0.0
    fwd_pct = (forward_count / total * 100.0) if total else 0.0
    rev_pct = (rev_only_count / total * 100.0) if total else 0.0

    with st.container(border=True, key="dashboard_lab3_report_summary"):
        st.subheader("Matching Report")
        st.markdown(
            f"**Genome:** `{state['genome_accession']}` — {state['genome_description']} "
            f"({state['genome_length']:,} bases)"
        )
        st.markdown(
            f"**Reads tested:** {total:,} &nbsp;|&nbsp; **Algorithm:** {state['algorithm']}"
        )

        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Matched", f"{matched:,}", f"{matched_pct:.1f}%")
        m2.metric("Not Matched", f"{unmatched:,}", f"{unmatched_pct:.1f}%")
        m3.metric("Forward Strand", f"{forward_count:,}", f"{fwd_pct:.1f}%")
        m4.metric("Reverse Complement Only", f"{rev_only_count:,}", f"{rev_pct:.1f}%")

        st.markdown("**Execution Time**")
        time_cols = st.columns(len(runs))
        for col, (alg_name, (_, elapsed)) in zip(time_cols, runs.items()):
            col.metric(alg_name, f"{elapsed:.4f} s")

    with st.container(border=True, key="dashboard_lab3_report_table"):
        st.subheader("Per-Read Summary")
        report_df = _report_dataframe(results)
        st.dataframe(report_df, use_container_width=True, height=380)

        st.download_button(
            "Download Report (CSV)",
            data=_report_csv(results),
            file_name=f"sequence_matching_{state['genome_accession']}.csv",
            mime="text/csv",
        )


def render_page() -> None:
    """Render the Sequence Matching page with Genome, Matching, and Report tabs."""
    st.title("Sequence Matching")
    st.caption(
        "SECB3103 Lab 3 · Retrieve an NCBI genome, match FASTQ reads with Naive and "
        "Boyer-Moore algorithms, and export a summary report."
    )

    tab1, tab2, tab3 = st.tabs(
        ["Tab 1 · Genome", "Tab 2 · Matching", "Tab 3 · Report"]
    )
    with tab1:
        _render_genome_tab()
    with tab2:
        _render_matching_tab()
    with tab3:
        _render_report_tab()
