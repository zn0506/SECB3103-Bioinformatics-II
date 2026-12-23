"""BIOINFORMATICS II LAB - Lab 2 (Streamlit application).

One app, two tabs:
    Tab 1  Protein Retrieval          - the Lab 1 page (UniProt/NCBI record,
                                        composition, MW, pI).
    Tab 2  Pairwise Sequence Alignment - global (Needleman-Wunsch) and local
                                        (Smith-Waterman) alignment with
                                        user-defined match / mismatch / gap
                                        scores.

The dynamic programming is implemented from scratch in alignment_core.py
(Python standard library only - no Bio.Align, no pairwise2, no numpy).

The sequence retrieved in Tab 1 is written to
st.session_state["lab1_seq"], so Tab 2 can pull it in with the
"Import from Protein Retrieval" source option or with the hand-off buttons.

Run from this folder:
    ../01/.venv/Scripts/streamlit run "lab2-WONG ZI NING.py"
"""

import csv
import importlib.util
import io
import re
import sys
import traceback
from pathlib import Path

APP_DIR = Path(__file__).resolve().parent
if str(APP_DIR) not in sys.path:          # make alignment_core importable
    sys.path.insert(0, str(APP_DIR))

if str(APP_DIR.parent) not in sys.path:
    sys.path.insert(0, str(APP_DIR.parent))

import streamlit as st                       # noqa: E402

from A1.conservation.page import render_page as render_assignment
from importlib.util import module_from_spec, spec_from_file_location

import alignment_core as ac                  # noqa: E402


def _load_lab3_render():
    spec = spec_from_file_location("lab3_page", APP_DIR.parent / "03" / "page.py")
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.render_page


render_sequence_matching = _load_lab3_render()

STUDENT = "WONG ZI NING"
LAB1_FILE = APP_DIR.parent / "01" / "lab1-WONG ZI NING.py"

MAX_CELLS = 250_000        # refuse anything bigger than the DP can handle fast
MAX_RENDER_CELLS = 40_000  # matrix display guard (full matrix still downloadable)
IMPORT_LEN = 25            # residues taken from a retrieved protein by default

EXAMPLE_A = "GAATTCAGTTA"
EXAMPLE_B = "GGATCGA"

MANUAL = "Manual Input"
IMPORT = "Import from Protein Retrieval"
SOURCE_OPTIONS = [MANUAL, IMPORT]

MODES = {
    "Global (Needleman-Wunsch)": "global",
    "Local (Smith-Waterman)": "local",
}

st.set_page_config(
    page_title=f"BIOINFORMATICS II LAB - {STUDENT}",
    layout="wide",
    initial_sidebar_state="collapsed",
)


# --------------------------------------------------------------------------
# styling
# --------------------------------------------------------------------------
st.markdown(
    """
<style>
.mx-wrap { overflow-x: auto; max-width: 100%; background: #ffffff;
           border: 1px solid #d7dde5; border-radius: 8px; padding: 8px; }
table.mx { border-collapse: collapse; font-family: Consolas, "DejaVu Sans Mono", monospace;
           font-size: 12.5px; color: #16202b; }
table.mx th, table.mx td { border: 1px solid #e3e8ef; padding: 4px 8px;
           text-align: right; white-space: nowrap; min-width: 58px; }
table.mx th { background: #eef2f7; font-weight: 600; }
table.mx th.rowhead { text-align: center; background: #f6f8fb; }
table.mx th.corner { background: #e3e8ef; color: #475569; font-size: 11px;
           font-weight: 600; }
table.mx .idx { color: #94a3b8; font-size: 9.5px; margin-right: 4px; font-weight: 400; }
table.mx .v { display: inline-block; min-width: 30px; text-align: right; }
table.mx .ar { display: inline-block; width: 34px; text-align: center;
           color: #64748b; }
table.mx .ord { display: inline-block; width: 26px; text-align: right;
           color: #b45309; }
.aln { white-space: pre; font-family: Consolas, "DejaVu Sans Mono", monospace;
       font-size: 13px; line-height: 1.4; background: #ffffff; color: #111827;
       border: 1px solid #d7dde5; border-radius: 8px; padding: 10px 12px;
       overflow-x: auto; }
.aln .ln { white-space: pre; }
.aln .lbl { display: inline-block; width: 12ch; color: #64748b; }
.aln .end { color: #94a3b8; }
.legend { font-size: 12px; color: #475569; margin-top: 6px; }
.legend .sw { display: inline-block; width: 12px; height: 12px; border-radius: 3px;
       border: 1px solid #cbd5e1; vertical-align: -2px; margin: 0 4px 0 12px; }


/* Shared scientific dashboard */
[class*="st-key-dashboard_"] {background:#fff;border-radius:12px;box-shadow:0 3px 12px #1634480b;}
@media (max-width: 700px) {.bio-header {left:45px;right:75px;font-size:11px;}}
.stApp {background:#eff5f6;color:#163448;}
[data-testid="stHeader"] {background:#fff!important;border-bottom:1px solid #d5e1e5; height:64px;}
.bio-header {position:fixed;top:0;left:60px;right:110px;height:64px;display:flex;align-items:center;justify-content:center;z-index:100000;pointer-events:none;color:#163448!important;font-weight:700;font-size:clamp(12px,1.55vw,23px);}
[data-testid="stMainBlockContainer"], .block-container {padding-top:5.2rem;padding-bottom:3rem;}
[data-testid="stSidebar"] {background:#fff!important;border-right:1px solid #d5e1e5;}
[data-testid="stSidebar"] [role="radiogroup"] label {padding:10px;border-radius:8px;}
[data-testid="stSidebar"] [role="radiogroup"] label:hover {background:#e2f2f1;}
[data-testid="stSidebar"] label:has(input:checked) {background:#e2f2f1;}
[data-testid="stSidebarCollapsedControl"], [data-testid="stSidebarCollapseButton"], [data-testid="collapsedControl"] {color:#087e86!important;opacity:1!important;}
[data-testid="stSidebarCollapsedControl"] button:hover, [data-testid="stSidebarCollapseButton"] button:hover, [data-testid="collapsedControl"] button:hover {background:#e2f2f1!important;color:#087e86!important;}
h1,h2,h3,h4 {color:#163448!important;font-weight:650!important;}
h1 {font-size:30px!important;} h2 {font-size:25px!important;} h3 {font-size:20px!important;}
[data-testid="stWidgetLabel"] p,[data-testid="stWidgetLabel"] span {color:#163448!important;font-size:14px!important;}
[data-testid="stCaptionContainer"] p {color:#536c7b!important;font-size:13px!important;}
[data-testid="stVerticalBlockBorderWrapper"], [data-testid="stLayoutWrapper"]:has(> [data-testid="stVerticalBlock"][style*="border"]) {background:#fff;border-radius:12px;box-shadow:0 3px 12px #1634480b;}
[data-testid="stMetric"] {background:#f4f9fa;border:1px solid #dae6e9;border-radius:9px;padding:12px;}
[data-testid="stMetricValue"] {color:#087e86;font-size:27px!important;}
[data-testid="stMetricLabel"] p {font-size:13px!important;white-space:normal!important;}
[data-testid="stDataFrame"],[data-testid="stCodeBlock"] {border:1px solid #d5e1e5;border-radius:8px;overflow:hidden;}
[data-testid="stTabs"] [role="tab"][aria-selected="true"] {color:#087e86!important;font-weight:600;}
[data-testid="stTabs"] [data-baseweb="tab-highlight"] {background:#087e86;}
[data-testid="stButton"] button,[data-testid="stDownloadButton"] button {border-radius:8px;min-height:40px;transition:all .15s ease;}
[data-testid="stButton"] button:hover,[data-testid="stDownloadButton"] button:hover {border-color:#087e86;}
[class*="st-key-module_card_"] button {height:78px;min-height:78px;width:100%;border-radius:12px!important;box-shadow:0 3px 10px #16344812;font-weight:600;}
[class*="st-key-module_card_"] button[kind="primary"] {background:linear-gradient(120deg,#064b65,#008e89)!important;color:white!important;border-color:#087e86!important;}
[class*="st-key-module_card_"] button[kind="secondary"] {background:white!important;color:#163448!important;border:1px solid #cfdde2!important;}
[class*="st-key-module_card_"] button:hover {transform:translateY(-2px);box-shadow:0 5px 14px #087e8626;}
.mx-wrap {max-width:100%;} table.mx,.aln {font-size:14px;}

/* Unified native toolbar: title and controls share one row. */
[data-testid="stHeader"] {position:fixed!important;top:0!important;height:64px!important;background:#fff!important;border-bottom:2px solid #087E86!important;visibility:visible!important;opacity:1!important;transform:none!important;z-index:999;}
[data-testid="stHeader"]::after {content:"BIOINFORMATICS II LAB - WONG ZI NING";position:absolute;top:50%;left:50%;transform:translate(-50%,-50%);color:#163448;font-size:clamp(11px,1.5vw,22px);font-weight:700;white-space:nowrap;pointer-events:none;}
.bio-header {display:none!important;}
[data-testid="stSidebarCollapsedControl"], [data-testid="stSidebarCollapsedControl"] button {visibility:visible!important;opacity:1!important;color:#087E86!important;}
[data-testid="stMainBlockContainer"], .block-container {padding-top:4.8rem!important;padding-bottom:3rem;}
</style>
""",
    unsafe_allow_html=True,
)


# --------------------------------------------------------------------------
# Lab 1 integration
# --------------------------------------------------------------------------
@st.cache_resource(show_spinner=False)
def load_lab1():
    """Import the Lab 1 app; returns (module, error message).

    A broken or missing Lab 1 file must never take the aligner down with it,
    so failures are returned instead of raised.
    """
    if not LAB1_FILE.exists():
        return None, f"Lab 1 app not found at {LAB1_FILE}"
    try:
        spec = importlib.util.spec_from_file_location("lab1_app", LAB1_FILE)
        if spec is None or spec.loader is None:
            return None, "Lab 1 app could not be loaded (no module loader)."
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module, ""
    except Exception as exc:
        return None, f"Lab 1 app could not be imported: {exc}"


def record_payload(record, lab1=None):
    """Turn a Biopython record into the dict the rest of the app works with."""
    sequence = str(record.seq)
    length, molecular_weight, isoelectric_point = len(sequence), None, None
    if lab1 is not None:
        try:
            length, _composition, molecular_weight, isoelectric_point = (
                lab1.get_basic_analysis(record.seq)
            )
        except Exception:
            pass  # e.g. non-standard residues: keep the sequence anyway
    return {
        "source": "Lab 1 (retrieve_data / get_basic_analysis)",
        "id": record.id,
        "name": record.name,
        "description": record.description,
        "sequence": sequence,
        "length": length,
        "mw": molecular_weight,
        "pi": isoelectric_point,
    }


def instrument_lab1(module):
    """Wrap Lab 1's retrieve_data so every fetched record is remembered.

    The Lab 1 page keeps its record in a local variable only; capturing it
    here is what lets a record retrieved in Tab 1 be aligned in Tab 2 without
    pasting anything by hand.
    """
    if module is None or getattr(module, "_lab2_captured", False):
        return module
    if not hasattr(module, "retrieve_data") or not hasattr(module, "main"):
        return module

    original_retrieve = module.retrieve_data

    def retrieve_data_and_remember(protein_id):
        record = original_retrieve(protein_id)
        payload = record_payload(record, module)
        st.session_state["lab1_record"] = payload
        st.session_state["lab1_seq"] = payload["sequence"]
        return record

    module.retrieve_data = retrieve_data_and_remember
    module._lab2_captured = True
    return module


def fallback_fetch(protein_id):
    """Stand-alone retrieval, used only if the Lab 1 module cannot be found."""
    from Bio import Entrez, SeqIO

    Entrez.email = "wongzi.ning@graduate.utm.my"
    handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()

    payload = record_payload(record)
    payload["source"] = "built-in Entrez fallback (Lab 1 module not found)"
    return payload


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def clean_sequence(text):
    """Upper-case, drop FASTA headers, whitespace and non-letters.

    Pasting a whole FASTA record is a normal mistake; the header line must not
    end up as residues, so lines starting with '>' are dropped first.
    """
    lines = [
        line for line in str(text).splitlines()
        if not line.lstrip().startswith(">")
    ]
    raw = "".join("".join(lines).split()).upper()
    cleaned = re.sub(r"[^A-Z]", "", raw)
    return cleaned, len(raw) - len(cleaned)


def seed_import(column, source, text_key, token_key, sequence, record):
    """Fill sequence box `text_key` from the Lab 1 record.

    Seeding happens when the box switches into import mode or a new record
    arrives, so edits made while in import mode survive reruns; switching back
    to Manual clears the marker, so choosing Import again re-slices.
    """
    last_source_key = f"{token_key}_last_source"
    if source != IMPORT:
        st.session_state[last_source_key] = None
        return
    if not sequence:
        column.warning(
            "No protein retrieved yet - open the **Protein Retrieval** tab first."
        )
        return
    token = (record or {}).get("id") or sequence[:16]
    entering = st.session_state.get(last_source_key) != IMPORT
    new_record = st.session_state.get(token_key) != token
    if entering or new_record:
        st.session_state[text_key] = sequence[:IMPORT_LEN]
        st.session_state[token_key] = token
    st.session_state[last_source_key] = IMPORT
    name = (record or {}).get("id", "retrieved protein")
    column.caption(
        f"First {min(IMPORT_LEN, len(sequence))} of {len(sequence)} residues "
        f"of **{name}**."
    )


def matrix_html(result, show_path=True, show_arrows=True, show_order=True):
    """Build the score matrix as an HTML table with the path highlighted."""
    seq_a, seq_b = result.seq_a, result.seq_b
    scores, pointers = result.matrix, result.pointers
    order = {cell: k for k, cell in enumerate(result.trace, 1)} if show_path else {}

    head = ["<th class='corner'>i ╲ j</th>"]
    for j in range(len(scores[0])):
        residue = "-" if j == 0 else seq_b[j - 1]
        head.append(f"<th><span class='idx'>{j}</span>{residue}</th>")

    rows = ["<tr>" + "".join(head) + "</tr>"]
    for i, row in enumerate(scores):
        cells = [
            f"<th class='rowhead'><span class='idx'>{i}</span>"
            f"{'-' if i == 0 else seq_a[i - 1]}</th>"
        ]
        for j, value in enumerate(row):
            cell = (i, j)
            style = ""
            extra = ""
            if cell in order:
                style = "background-color:#ffe9a8;"
                if show_order:
                    extra += f"<span class='ord'>{order[cell]}</span>"
            if cell == result.start:
                style = "background-color:#93e6b0;"
            elif cell == result.stop:
                style = "background-color:#f7b8b8;"

            arrows = ""
            if show_arrows:
                arrows = "".join(
                    ac.ARROWS[d] for d in (ac.DIAG, ac.UP, ac.LEFT)
                    if d in pointers[i][j]
                )

            tip = f"i={i}, j={j}, score={value}"
            if pointers[i][j] != ac.STOP:
                tip += f", traceback from {pointers[i][j]}"
            cells.append(
                f"<td style='{style}' title='{tip}'>"
                f"<span class='v'>{value}</span>"
                + (f"<span class='ar'>{arrows}</span>" if show_arrows else "")
                + extra
                + "</td>"
            )
        rows.append("<tr>" + "".join(cells) + "</tr>")

    return f"<div class='mx-wrap'><table class='mx'>{''.join(rows)}</table></div>"


def aligned_html(result, width=60):
    """Colour-coded, numbered view of the aligned sequences."""
    a, b, mid = result.aligned_a, result.aligned_b, result.match_line
    if not a:
        return ""

    def paint(left, right):
        out = []
        for x, y in zip(left, right):
            if x == "-" or y == "-":
                colour = "#94a3b8"
            elif x == y:
                colour = "#0f7b3f"
            else:
                colour = "#c0392b"
            out.append(f"<span style='color:{colour}'>{x}</span>")
        return "".join(out)

    def paint_mid(chunk):
        out = []
        for ch in chunk:
            colour = "#0f7b3f" if ch == "|" else ("#c0392b" if ch == "x" else "#94a3b8")
            out.append(f"<span style='color:{colour}'>{ch}</span>")
        return "".join(out)

    lines = []
    for start in range(0, len(a), width):
        end = min(start + width, len(a))
        lines.append(
            f"<div class='ln'><span class='lbl'>Seq1 {start + 1:>5}</span>"
            f"{paint(a[start:end], b[start:end])}"
            f"<span class='end'>  {end}</span></div>"
        )
        lines.append(
            f"<div class='ln'><span class='lbl'></span>{paint_mid(mid[start:end])}</div>"
        )
        lines.append(
            f"<div class='ln'><span class='lbl'>Seq2 {start + 1:>5}</span>"
            f"{paint(b[start:end], a[start:end])}"
            f"<span class='end'>  {end}</span></div>"
        )
        lines.append("<div class='ln'>&nbsp;</div>")
    return f"<div class='aln'>{''.join(lines)}</div>"


def traceback_text(result):
    """Plain-text table of the backtrace, from the start cell to the origin."""
    header = (f"{'step':>4}  {'cell (i, j)':>12}  {'move (cell -> next)':<40}"
              f"{'residues':<12}{'score':>6}")
    i, j = result.start
    lines = [
        header,
        "-" * len(header),
        f"{1:>4}  {f'({i}, {j})':>12}  {'traceback starts here':<40}"
        f"{'':<12}{result.matrix[i][j]:>6}",
    ]
    for k, step in enumerate(result.steps, 2):
        frm, to = step["from"], step["to"]
        move = f"{step['label']} -> ({to[0]}, {to[1]})"
        residues = f"{step['residues'][0]}/{step['residues'][1]}"
        lines.append(
            f"{k:>4}  {f'({frm[0]}, {frm[1]})':>12}  {move:<40}"
            f"{residues:<12}{step['score']:>6}"
        )
    return "\n".join(lines)


def score_matrix_csv(result):
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["seq1 \\ seq2", "-"] + list(result.seq_b))
    for i, row in enumerate(result.matrix):
        writer.writerow(["-" if i == 0 else result.seq_a[i - 1]] + row)
    return buffer.getvalue()


def pointer_matrix_csv(result):
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["seq1 \\ seq2", "-"] + list(result.seq_b))
    for i, row in enumerate(result.pointers):
        writer.writerow(["-" if i == 0 else result.seq_a[i - 1]] + row)
    return buffer.getvalue()


def alignment_report(result):
    p = result.params
    return "\n".join(
        [
            f"BIOINFORMATICS II LAB - Lab 2 - {STUDENT}",
            f"mode      : {ac.MODE_LABELS[result.mode]}",
            f"scoring   : match {p['match']:+d}, mismatch {p['mismatch']:+d}, "
            f"gap {p['gap']:+d} (linear, per position)",
            f"sequence 1: {len(result.seq_a)} residues (matrix rows)",
            f"sequence 2: {len(result.seq_b)} residues (matrix columns)",
            f"score     : {result.score}",
            f"columns   : {result.stats['columns']}, "
            f"identities: {result.stats['identities']} "
            f"({result.stats['identity_pct']:.1f}%)",
            "",
            ac.format_alignment(result),
            "",
        ]
    )


# --------------------------------------------------------------------------
# page shell
# --------------------------------------------------------------------------

st.markdown(
    f"""
    <div class="bio-header">
        BIOINFORMATICS II LAB - {STUDENT}
    </div>
    """,
    unsafe_allow_html=True,
)

for _key, _default in (
    ("seq1_text", EXAMPLE_A),
    ("seq2_text", EXAMPLE_B),
    ("src1", MANUAL),
    ("src2", MANUAL),
    ("lab1_seq", ""),
    ("lab1_record", None),
    ("align_clicked", False),
):
    if _key not in st.session_state:
        st.session_state[_key] = _default

lab1, lab1_error = load_lab1()
lab1 = instrument_lab1(lab1)

# Preserve alignment inputs when switching pages.
for key in ("seq1_text", "seq2_text", "src1", "src2", "alignment_method", "alignment_match", "alignment_mismatch", "alignment_gap", "lab1_input"):
    if key in st.session_state:
        st.session_state[key] = st.session_state[key]


# --------------------------------------------------------------------------
# Main application navigation
# --------------------------------------------------------------------------

MODULES = [
    "Protein Retrieval",
    "Pairwise Sequence Alignment",
    "Conservation & Connectivity",
    "Sequence Matching",
]

MODULE_DESCRIPTIONS = [
    "Protein Sequence and Basic Analysis",
    "Global and Local Sequence Alignment",
    "Protein Networks and Conservation",
    "Genome Retrieval, Naive & Boyer-Moore Matching",
]

if "main_navigation" not in st.session_state:
    st.session_state["main_navigation"] = MODULES[0]


def change_module(module):
    st.session_state["main_navigation"] = module


# Sidebar navigation
with st.sidebar:
    st.markdown("## Analysis Modules")

    st.radio(
        "Navigation",
        MODULES,
        key="main_navigation",
        label_visibility="collapsed",
    )

    st.divider()
    st.caption("SECB3103 - Bioinformatics II")
    st.caption(STUDENT)


# Main workspace heading
st.markdown("## Computational Analysis Suite")
st.caption(
    "Protein sequence analysis, alignment, "
    "conservation and interaction networks."
)


# Module navigation cards
module_columns = st.columns(len(MODULES))

for index, column in enumerate(module_columns):
    module = MODULES[index]

    with column:
        st.button(
            module,
            key=f"module_card_{index}",
            help=MODULE_DESCRIPTIONS[index],
            icon=[
                ":material/database:",
                ":material/format_align_left:",
                ":material/hub:",
                ":material/search:",
            ][index],
            use_container_width=True,
            on_click=change_module,
            args=(module,),
            type=(
                "primary"
                if st.session_state["main_navigation"] == module
                else "secondary"
            ),
        )

selected_page = st.session_state["main_navigation"]

st.divider()

record = st.session_state.get("lab1_record")


# ==========================================================================
# TAB 1 - PROTEIN RETRIEVAL (LAB 1)
# ==========================================================================
if selected_page == "Protein Retrieval":
    if lab1 is not None:
        try:
            lab1.main()          # render the Lab 1 dashboard
        except Exception:
            st.error("The Lab 1 page failed to run.")
            st.code(traceback.format_exc(), language=None)
    else:
        st.warning(
            f"{lab1_error or 'The Lab 1 app is unavailable.'}  \n"
            "The aligner still works: paste sequences in the other tab, or use "
            "the built-in retrieval below."
        )
        fallback_id = st.text_input("Protein ID (fallback retrieval)",
                                    key="fallback_id", placeholder="e.g. P69905")
        if st.button("Retrieve", key="fallback_retrieve"):
            if fallback_id.strip():
                try:
                    payload = fallback_fetch(fallback_id.strip())
                    st.session_state["lab1_record"] = payload
                    st.session_state["lab1_seq"] = payload["sequence"]
                except Exception as exc:
                    st.error(f"Unable to retrieve or analyse protein: {exc}")
            else:
                st.warning("Please enter a protein ID.")

    record = st.session_state.get("lab1_record")
    if record:
        st.session_state["lab1_seq"] = record["sequence"]
        with st.container(border=True, key="dashboard_handoff"):
            st.divider()
            st.markdown(f"#### Last retrieved protein - `{record['id']}`")
            st.caption(
                f"{record['length']} aa"
                + (f" · MW {record['mw']:.1f} Da" if record["mw"] else "")
                + (f" · pI {record['pi']:.2f}" if record["pi"] else "")
                + f" · {record['description'][:110]}"
            )
            st.markdown("**Send to the aligner:**")
            send_a, send_b, _spacer = st.columns([1, 1, 3])
            if send_a.button("Use as Sequence 1", key="send_full_a"):
                st.session_state["seq1_text"] = record["sequence"]
                st.session_state["src1"] = MANUAL
                st.session_state["align_clicked"] = False
            if send_b.button("Use as Sequence 2", key="send_full_b"):
                st.session_state["seq2_text"] = record["sequence"]
                st.session_state["src2"] = MANUAL
                st.session_state["align_clicked"] = False
            st.caption(
                "The full sequence is placed in the aligner's **Manual Input** box. "
                "For a readable matrix, pick **Import from Protein Retrieval** in "
                f"Tab 2 instead - that loads only the first {IMPORT_LEN} residues."
            )


# ==========================================================================
# TAB 2 - PAIRWISE SEQUENCE ALIGNMENT (LAB 2)
# ==========================================================================
def render_alignment():
    left, right = st.columns([1, 2.4], gap="large")
    with left:
        with st.container(border=True, key="dashboard_alignment_input"):
            st.subheader("Alignment Parameters")
            method_label = st.selectbox("Alignment Method", list(MODES), key="alignment_method")
            match_score = st.number_input("Match Score", value=1, step=1, min_value=-20, max_value=20, key="alignment_match")
            mismatch_score = st.number_input("Mismatch Score", value=-1, step=1, min_value=-20, max_value=20, key="alignment_mismatch")
            gap_score = st.number_input("Gap Penalty", value=-2, step=1, min_value=-20, max_value=20, key="alignment_gap")
            mode = MODES[method_label]
            st.divider()
            if st.button("Load example pair", use_container_width=True):
                st.session_state["seq1_text"] = EXAMPLE_A
                st.session_state["seq2_text"] = EXAMPLE_B
                st.session_state["src1"] = MANUAL
                st.session_state["src2"] = MANUAL
                st.session_state["align_clicked"] = False
            a, b = st.columns(2)
            if a.button("Swap sequences", use_container_width=True):
                st.session_state["seq1_text"], st.session_state["seq2_text"] = st.session_state["seq2_text"], st.session_state["seq1_text"]
            if b.button("Clear", use_container_width=True):
                st.session_state["seq1_text"] = ""
                st.session_state["seq2_text"] = ""
                st.session_state["src1"] = MANUAL
                st.session_state["src2"] = MANUAL
                st.session_state["align_clicked"] = False
            lab1_seq = st.session_state.get("lab1_seq", "")
            record = st.session_state.get("lab1_record")
            for i in (1, 2):
                st.markdown(f"### Sequence {i}")
                source = st.radio(f"Source {i}", SOURCE_OPTIONS, key=f"src{i}")
                seed_import(st, source, f"seq{i}_text", f"import_token_{i}", lab1_seq, record)
                st.text_area(f"Sequence {i}", key=f"seq{i}_text", height=110)
            seq1, dropped1 = clean_sequence(st.session_state["seq1_text"])
            seq2, dropped2 = clean_sequence(st.session_state["seq2_text"])
            st.caption(f"Sequence 1: {len(seq1)} residues; Sequence 2: {len(seq2)} residues.")
            if dropped1 or dropped2:
                st.caption(f"Ignored non-letter characters: {dropped1} / {dropped2}.")
            if st.button("Align Sequences", type="primary", use_container_width=True):
                st.session_state["align_clicked"] = True
    with right:
        with st.container(border=True, key="dashboard_alignment_result"):
            st.subheader("Alignment Results")
            if not seq1 and not seq2:
                st.info(
                    "Paste two sequences above, load the example pair, or retrieve "
                    "proteins in the Protein Retrieval tab."
                )
                return

            cells = (len(seq1) + 1) * (len(seq2) + 1)
            if cells > MAX_CELLS:
                st.error(
                    f"These sequences need a {len(seq1) + 1} × {len(seq2) + 1} matrix "
                    f"({cells:,} cells). Please shorten them to fewer than "
                    f"{MAX_CELLS:,} cells so the app stays responsive."
                )
                return

            if not st.session_state.get("align_clicked"):
                st.info("Press **Align Sequences** to build the score matrix.")
                return

            try:
                result = ac.align(
                    seq1,
                    seq2,
                    match_score=int(match_score),
                    mismatch_score=int(mismatch_score),
                    gap_score=int(gap_score),
                    mode=mode,
                )
            except ValueError as exc:
                st.error(str(exc))
                return

            # 5. results -----------------------------------------------------------

            if not seq1 or not seq2:
                st.info(
                    "Only one sequence was provided, so the alignment is made entirely "
                    "of gaps. Paste a second sequence for a real comparison."
                )

            m_score, m_cols, m_id, m_gaps, m_steps = st.columns(5)
            m_score.metric("Final Alignment Score", result.score)
            m_cols.metric("Aligned Columns", result.stats["columns"])
            m_id.metric(
                "Identities",
                f"{result.stats['identities']} / {result.stats['columns']}",
                help=f"{result.stats['identity_pct']:.1f}% identity over the aligned columns",
            )
            m_gaps.metric("Gaps", result.stats["gaps_a"] + result.stats["gaps_b"])
            m_steps.metric("Traceback Steps", len(result.steps))
            st.caption(
                f"Identity: {result.stats['identity_pct']:.1f}% "
                f"({result.stats['identities']} identical, "
                f"{result.stats['mismatches']} mismatched, "
                f"{result.stats['gaps_a'] + result.stats['gaps_b']} gap positions)."
            )

            if result.stats["columns"] == 0:
                st.warning(
                    "No positive-scoring local alignment was found with this scoring "
                    "scheme. Try a higher match score, or switch to global alignment."
                )
            else:
                st.markdown(aligned_html(result), unsafe_allow_html=True)
                st.caption(
                    "`|` identical residues · `x` mismatch · blank = gap. "
                    "The same alignment as copyable text:"
                )
                st.code(ac.format_alignment(result, width=60), language=None)

            if result.stats["columns"] and result.stats["identities"] == 0:
                st.info(
                    "These two sequences share no identical residues, so the alignment "
                    "is held together by gaps only. That is expected when aligning a "
                    "protein against DNA (or two unrelated sequences); use two "
                    "sequences from the same alphabet for a meaningful score."
                )

            st.download_button(
                "Download alignment (TXT)",
                data=alignment_report(result),
                file_name="alignment_result.txt",
                mime="text/plain",
            )

            # 6. matrix ------------------------------------------------------------
            st.divider()
            st.subheader("Score Matrix and Backtrace Path")

            with st.expander("Matrix display options", expanded=False):
                d1, d2, d3 = st.columns(3)
                show_path = d1.checkbox("Highlight backtrace path", value=True)
                show_arrows = d2.checkbox("Show traceback arrows", value=True)
                show_order = d3.checkbox("Number the path steps", value=True)

            st.caption(
                f"matrix[i][j] = best score aligning sequence 1[:i] with sequence 2[:j] "
                f"· shape {result.rows} × {result.cols} · rows = sequence 1, "
                f"columns = sequence 2. Arrows point to the predecessor(s) used by the "
                f"traceback: ↖ diagonal, ↑ gap in sequence 2, ← gap in sequence 1."
            )

            render_matrix = True
            if result.rows * result.cols > MAX_RENDER_CELLS:
                st.warning(
                    f"The matrix has {result.rows * result.cols:,} cells; rendering it "
                    "all would slow the page down. Download it instead, or render it "
                    "anyway:"
                )
                render_matrix = st.checkbox("Render the full matrix anyway", value=False)

            if render_matrix:
                st.markdown(
                    matrix_html(result, show_path, show_arrows, show_order),
                    unsafe_allow_html=True,
                )
                st.markdown(
                    "<div class='legend'>"
                    "<span class='sw' style='background:#93e6b0'></span>start cell "
                    "(traceback begins)"
                    "<span class='sw' style='background:#ffe9a8'></span>cell on the "
                    "backtrace path"
                    "<span class='sw' style='background:#f7b8b8'></span>cell where the "
                    "traceback stops"
                    "</div>",
                    unsafe_allow_html=True,
                )
                if show_order:
                    st.caption(
                        "Superscript numbers show the order in which the traceback "
                        "visits the cells (1 = start cell)."
                    )

            csv_a, csv_b = st.columns(2)
            csv_a.download_button(
                "Download score matrix (CSV)",
                data=score_matrix_csv(result),
                file_name="score_matrix.csv",
                mime="text/csv",
            )
            csv_b.download_button(
                "Download traceback pointers (CSV)",
                data=pointer_matrix_csv(result),
                file_name="traceback_pointers.csv",
                mime="text/csv",
            )

            # 7. traceback + explanation -------------------------------------------
            st.divider()
            st.subheader("Backtrace Path")

            with st.expander("Show the step-by-step traceback", expanded=False):
                st.caption(
                    f"Starts at cell {result.start} (score {result.score}) and walks "
                    f"back to {result.stop}. Cell coordinates are (row, column) = "
                    "(position in sequence 1, position in sequence 2)."
                )
                st.code(traceback_text(result), language=None)

            with st.expander("How the algorithm works", expanded=False):
                st.markdown(
                    "**Global - Needleman-Wunsch**  \n"
                    "`F(i,j) = max( F(i-1,j-1) + s(ai,bj),  F(i-1,j) + gap,  "
                    "F(i,j-1) + gap )`  \n"
                    "Boundaries `F(i,0) = i·gap`, `F(0,j) = j·gap`; the traceback runs "
                    "from `F(m,n)` back to `F(0,0)`. Every residue of both sequences is "
                    "used."
                )
                st.markdown(
                    "**Local - Smith-Waterman**  \n"
                    "`F(i,j) = max( 0, F(i-1,j-1) + s(ai,bj), F(i-1,j) + gap, "
                    "F(i,j-1) + gap )`  \n"
                    "The matrix never goes negative; the traceback starts at the "
                    "highest cell anywhere in the matrix and stops when it reaches a "
                    "zero."
                )



# Lab 2 - Pairwise Sequence Alignment
if selected_page == "Pairwise Sequence Alignment":
    render_alignment()

# Lab 3 - Sequence Matching
elif selected_page == "Sequence Matching":
    render_sequence_matching()

# Assignment 1 - Conservation & Connectivity
elif selected_page == "Conservation & Connectivity":
    render_assignment(
        data_root=APP_DIR.parent / "A1" / "data"
    )