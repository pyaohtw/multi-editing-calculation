import io
import string
from difflib import SequenceMatcher
from typing import Dict, List

import pandas as pd
import streamlit as st

APP_TITLE = "PrimeEdit Outcome Explorer"
REQUIRED_COLUMNS = {
    "Aligned_Sequence",
    "Reference_Sequence",
    "Reference_Name",
    "n_deleted",
    "n_inserted",
    "#Reads",
}
OPTIONAL_COLUMNS = {"%Reads", "n_mutated", "Read_Status"}


def normalize_wt_seq(seq: str) -> str:
    if seq is None:
        return ""
    return "".join(str(seq).upper().split())


def normalize_edited_seq(seq: str) -> str:
    if seq is None:
        return ""
    return "".join(str(seq).split())


def ungap(seq: str) -> str:
    return str(seq).replace("-", "")


def site_label(index: int) -> str:
    if index < 26:
        return string.ascii_uppercase[index]
    return f"Site{index + 1}"


def find_lowercase_blocks(seq: str, max_merge_gap: int = 0) -> List[Dict]:
    blocks = []
    start = None
    for idx, char in enumerate(seq):
        if char.islower() and start is None:
            start = idx
        elif not char.islower() and start is not None:
            blocks.append({"edit_start": start, "edit_end": idx})
            start = None
    if start is not None:
        blocks.append({"edit_start": start, "edit_end": len(seq)})

    if not blocks:
        return []

    merged_blocks = [blocks[0]]
    for block in blocks[1:]:
        prev = merged_blocks[-1]
        gap = block["edit_start"] - prev["edit_end"]
        if gap <= max_merge_gap:
            prev["edit_end"] = block["edit_end"]
        else:
            merged_blocks.append(block)
    return merged_blocks


def detect_edit_sites_by_diff(wt_seq: str, edited_seq_upper: str) -> List[Dict]:
    matcher = SequenceMatcher(None, wt_seq, edited_seq_upper, autojunk=False)
    final_sites = []

    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        final_sites.append(
            {
                "wt_start": i1,
                "wt_end": i2,
                "edit_start": j1,
                "edit_end": j2,
                "wt_segment": wt_seq[i1:i2],
                "edited_segment": edited_seq_upper[j1:j2],
                "edited_segment_display": edited_seq_upper[j1:j2],
            }
        )

    for idx, site in enumerate(final_sites):
        site["site"] = site_label(idx)

    return final_sites


def detect_edit_sites(wt_seq: str, edited_seq_annotated: str, max_merge_gap: int = 0) -> List[Dict]:
    edited_seq_upper = edited_seq_annotated.upper()
    lowercase_blocks = find_lowercase_blocks(edited_seq_annotated, max_merge_gap=max_merge_gap)
    if not lowercase_blocks:
        return detect_edit_sites_by_diff(wt_seq, edited_seq_upper)

    matcher = SequenceMatcher(None, wt_seq, edited_seq_upper, autojunk=False)
    opcodes = matcher.get_opcodes()
    final_sites = []

    for idx, block in enumerate(lowercase_blocks):
        block_start = block["edit_start"]
        block_end = block["edit_end"]
        wt_starts = []
        wt_ends = []

        for tag, i1, i2, j1, j2 in opcodes:
            if j2 <= block_start or j1 >= block_end:
                continue
            if tag == "insert":
                wt_starts.append(i1)
                wt_ends.append(i1)
            else:
                wt_starts.append(i1)
                wt_ends.append(i2)

        wt_start = min(wt_starts) if wt_starts else 0
        wt_end = max(wt_ends) if wt_ends else wt_start

        final_sites.append(
            {
                "site": site_label(idx),
                "wt_start": wt_start,
                "wt_end": wt_end,
                "edit_start": block_start,
                "edit_end": block_end,
                "wt_segment": wt_seq[wt_start:wt_end],
                "edited_segment": edited_seq_upper[block_start:block_end],
                "edited_segment_display": edited_seq_annotated[block_start:block_end],
            }
        )

    return final_sites


def add_site_context(sites: List[Dict], wt_seq: str, edited_seq_annotated: str, flank_len: int) -> List[Dict]:
    enriched = []
    edited_seq_upper = edited_seq_annotated.upper()
    for site in sites:
        wt_start = site["wt_start"]
        wt_end = site["wt_end"]
        edit_start = site["edit_start"]
        edit_end = site["edit_end"]

        wt_left_flank = wt_seq[max(0, wt_start - flank_len):wt_start]
        wt_right_flank = wt_seq[wt_end:wt_end + flank_len]
        edited_left_flank = edited_seq_upper[max(0, edit_start - flank_len):edit_start]
        edited_right_flank = edited_seq_upper[edit_end:edit_end + flank_len]
        edited_left_flank_display = edited_seq_annotated[max(0, edit_start - flank_len):edit_start]
        edited_right_flank_display = edited_seq_annotated[edit_end:edit_end + flank_len]

        enriched.append(
            {
                **site,
                "wt_left_flank": wt_left_flank,
                "wt_right_flank": wt_right_flank,
                "edited_left_flank": edited_left_flank,
                "edited_right_flank": edited_right_flank,
                "wt_context": f"{wt_left_flank}{site['wt_segment']}{wt_right_flank}",
                "edited_context": f"{edited_left_flank}{site['edited_segment']}{edited_right_flank}",
                "edited_context_display": f"{edited_left_flank_display}{site.get('edited_segment_display', site['edited_segment'])}{edited_right_flank_display}",
            }
        )
    return enriched


def call_site_state(allele_seq: str, site: Dict) -> str:
    seq = ungap(allele_seq)
    wt_context = site["wt_context"]
    edited_context = site["edited_context"]

    wt_hit = wt_context in seq if wt_context else False
    edited_hit = edited_context in seq if edited_context else False

    if edited_hit and not wt_hit:
        return "edited"
    if wt_hit and not edited_hit:
        return "wt"
    if edited_hit and wt_hit:
        return "ambiguous"

    wt_left_hit = site["wt_left_flank"] in seq if site["wt_left_flank"] else True
    wt_right_hit = site["wt_right_flank"] in seq if site["wt_right_flank"] else True
    edited_left_hit = site["edited_left_flank"] in seq if site["edited_left_flank"] else True
    edited_right_hit = site["edited_right_flank"] in seq if site["edited_right_flank"] else True

    if (wt_left_hit and wt_right_hit) or (edited_left_hit and edited_right_hit):
        return "ambiguous"
    return "ambiguous"


def classify_outcome(site_states: Dict[str, str]) -> str:
    ambiguous_sites = [site for site, state in site_states.items() if state == "ambiguous"]
    if ambiguous_sites:
        return "Ambiguous/Other"

    edited_sites = [site for site, state in site_states.items() if state == "edited"]
    if not edited_sites:
        return "WT"
    return "&".join(edited_sites)


def load_table(uploaded_file) -> pd.DataFrame:
    return pd.read_csv(uploaded_file, sep="\t", encoding="latin1", low_memory=False)


def summarize_by_outcome(df: pd.DataFrame) -> pd.DataFrame:
    total_reads = df["#Reads"].sum()
    summary = (
        df.groupby("Outcome", dropna=False)
        .agg(
            Reads=("#Reads", "sum"),
            With_Indels_Reads=("reads_with_indels", "sum"),
            No_Indels_Reads=("reads_no_indels", "sum"),
        )
        .reset_index()
    )
    summary["Percent"] = summary["Reads"] / total_reads * 100
    summary["With_Indels_Percent"] = summary["With_Indels_Reads"] / total_reads * 100
    summary["No_Indels_Percent"] = summary["No_Indels_Reads"] / total_reads * 100
    return summary.sort_values("Reads", ascending=False)


def summarize_by_site(df: pd.DataFrame, sites: List[Dict]) -> pd.DataFrame:
    total_reads = df["#Reads"].sum()
    rows = []
    for site in sites:
        col = f"site_{site['site']}"
        edited_mask = df[col] == "edited"
        reads = df.loc[edited_mask, "#Reads"].sum()
        with_indels = df.loc[edited_mask, "reads_with_indels"].sum()
        no_indels = df.loc[edited_mask, "reads_no_indels"].sum()
        rows.append(
            {
                "Site": site["site"],
                "Reads": reads,
                "Percent": (reads / total_reads * 100) if total_reads else 0,
                "With_Indels_Reads": with_indels,
                "With_Indels_Percent": (with_indels / total_reads * 100) if total_reads else 0,
                "No_Indels_Reads": no_indels,
                "No_Indels_Percent": (no_indels / total_reads * 100) if total_reads else 0,
                "WT_segment": site["wt_segment"] or "-",
                "Edited_segment": site.get("edited_segment_display", site["edited_segment"]) or "-",
            }
        )
    return pd.DataFrame(rows).sort_values("Reads", ascending=False)


def build_copy_block(summary_df: pd.DataFrame) -> str:
    copy_df = summary_df[
        [
            "Outcome",
            "Percent",
            "With_Indels_Percent",
            "No_Indels_Percent",
            "Reads",
            "With_Indels_Reads",
            "No_Indels_Reads",
        ]
    ].copy()
    for col in ["Percent", "With_Indels_Percent", "No_Indels_Percent"]:
        copy_df[col] = copy_df[col].map(lambda x: f"{x:.4f}")
    return copy_df.to_csv(sep="\t", index=False)


def validate_columns(df: pd.DataFrame) -> List[str]:
    return sorted(REQUIRED_COLUMNS - set(df.columns))


def main():
    st.set_page_config(page_title=APP_TITLE, layout="wide")
    st.title(APP_TITLE)
    st.caption(
        "Summarize CRISPResso2 allele tables into WT / A / B / A&B-style outcomes with separate indel vs no-indel percentages."
    )

    with st.sidebar:
        st.header("Inputs")
        flank_len = st.number_input(
            "Context flank length for calling each site",
            min_value=4,
            max_value=40,
            value=12,
            step=1,
            help="Number of WT bases to use on each side of an intended edit when checking whether that edit is present in an allele.",
        )
        show_top_n = st.number_input(
            "Top allele rows to preview",
            min_value=10,
            max_value=500,
            value=50,
            step=10,
        )
        max_merge_gap = st.number_input(
            "Merge lowercase blocks when separated by this many uppercase bases or fewer",
            min_value=0,
            max_value=50,
            value=10,
            step=1,
        )

    wt_seq = normalize_wt_seq(
        st.text_area(
            "WT amplicon sequence",
            height=140,
            placeholder="Paste the reference amplicon sequence here",
        )
    )
    edited_seq = normalize_edited_seq(
        st.text_area(
            "Intended edited amplicon sequence",
            height=140,
            placeholder="Paste the edited amplicon here. Use lowercase to mark intended edited bases, e.g. CTCTCGccccGcCCCGG",
        )
    )
    uploaded_file = st.file_uploader(
        "Upload CRISPResso2 allele frequency table (.txt / .tsv)",
        type=["txt", "tsv"],
    )

    st.info(
        "Calling logic in this app: lowercase blocks in the edited amplicon define sites A, B, C, etc. By default, lowercase blocks separated by 10 or fewer uppercase bases are merged into one site. The app maps those annotated blocks onto WT coordinates, calls each site from sequence context in Aligned_Sequence, and then classifies each allele as WT, A, B, A&B, etc. If no lowercase is provided, it falls back to automatic WT-vs-edited diff detection."
    )

    if not wt_seq or not edited_seq or uploaded_file is None:
        st.stop()

    if wt_seq == edited_seq.upper() and not find_lowercase_blocks(edited_seq, max_merge_gap=int(max_merge_gap)):
        st.error("WT and edited amplicon sequences are identical and no lowercase annotations were provided, so no intended edit sites can be detected.")
        st.stop()

    sites = detect_edit_sites(wt_seq, edited_seq, max_merge_gap=int(max_merge_gap))
    if not sites:
        st.error("No edit sites were detected. Try marking intended edited bases in the edited amplicon with lowercase letters.")
        st.stop()

    sites = add_site_context(sites, wt_seq, edited_seq, flank_len)
    sites_df = pd.DataFrame(
        [
            {
                "Site": site["site"],
                "WT_start": site["wt_start"],
                "WT_end": site["wt_end"],
                "WT_segment": site["wt_segment"] or "-",
                "Edited_segment": site.get("edited_segment_display", site["edited_segment"]) or "-",
                "WT_left_flank": site["wt_left_flank"],
                "WT_right_flank": site["wt_right_flank"],
                "Edited_left_flank": site["edited_left_flank"],
                "Edited_right_flank": site["edited_right_flank"],
            }
            for site in sites
        ]
    )

    df = load_table(uploaded_file)
    missing_columns = validate_columns(df)
    if missing_columns:
        st.error(f"Missing required columns: {', '.join(missing_columns)}")
        st.stop()

    df = df.copy()
    df["Aligned_Sequence"] = df["Aligned_Sequence"].astype(str)
    df["Reference_Name"] = df["Reference_Name"].astype(str)
    for numeric_col in ["n_deleted", "n_inserted", "#Reads"]:
        df[numeric_col] = pd.to_numeric(df[numeric_col], errors="coerce").fillna(0)

    df["has_indels"] = (df["n_deleted"] > 0) | (df["n_inserted"] > 0)
    df["reads_with_indels"] = df["#Reads"].where(df["has_indels"], 0)
    df["reads_no_indels"] = df["#Reads"].where(~df["has_indels"], 0)

    for site in sites:
        col = f"site_{site['site']}"
        df[col] = df["Aligned_Sequence"].map(lambda seq: call_site_state(seq, site))

    site_cols = [f"site_{site['site']}" for site in sites]

    def row_to_site_states(row: pd.Series) -> Dict[str, str]:
        return {site["site"]: row[f"site_{site['site']}"] for site in sites}

    df["Outcome"] = df[site_cols].apply(
        lambda row: classify_outcome(row_to_site_states(row)),
        axis=1,
    )

    outcome_summary = summarize_by_outcome(df)
    per_site_summary = summarize_by_site(df, sites)
    copy_block = build_copy_block(outcome_summary)

    metric_col1, metric_col2, metric_col3 = st.columns(3)
    metric_col1.metric("Total reads in table", f"{int(df['#Reads'].sum()):,}")
    metric_col2.metric("Detected intended sites", len(sites))
    metric_col3.metric("Ambiguous/Other %", f"{outcome_summary.loc[outcome_summary['Outcome'] == 'Ambiguous/Other', 'Percent'].sum():.2f}")

    st.subheader("Detected intended edit sites")
    st.dataframe(sites_df, use_container_width=True)

    st.subheader("Outcome summary")
    st.dataframe(
        outcome_summary.style.format(
            {
                "Percent": "{:.4f}",
                "With_Indels_Percent": "{:.4f}",
                "No_Indels_Percent": "{:.4f}",
            }
        ),
        use_container_width=True,
    )

    csv_buffer = io.StringIO()
    outcome_summary.to_csv(csv_buffer, index=False)
    st.download_button(
        "Download outcome summary CSV",
        data=csv_buffer.getvalue(),
        file_name="prime_edit_outcome_summary.csv",
        mime="text/csv",
    )

    st.subheader("Copy-paste summary block")
    st.code(copy_block, language="text")

    st.subheader("Per-site marginal edit rates")
    st.dataframe(
        per_site_summary.style.format(
            {
                "Percent": "{:.4f}",
                "With_Indels_Percent": "{:.4f}",
                "No_Indels_Percent": "{:.4f}",
            }
        ),
        use_container_width=True,
    )

    st.subheader("Reference_Name QC breakdown within each outcome")
    qc = (
        df.groupby(["Outcome", "Reference_Name"], dropna=False)["#Reads"]
        .sum()
        .reset_index()
        .pivot(index="Outcome", columns="Reference_Name", values="#Reads")
        .fillna(0)
    )
    qc = qc.div(qc.sum(axis=1), axis=0).mul(100).reset_index()
    qc_numeric_cols = [col for col in qc.columns if col != "Outcome"]
    st.dataframe(
        qc.style.format({col: "{:.2f}" for col in qc_numeric_cols}),
        use_container_width=True,
    )

    preview_cols = [
        "Aligned_Sequence",
        "Reference_Name",
        "n_deleted",
        "n_inserted",
        "#Reads",
        "Outcome",
    ] + site_cols
    if "%Reads" in df.columns:
        preview_cols.insert(5, "%Reads")

    st.subheader("Top allele rows")
    st.dataframe(
        df.sort_values("#Reads", ascending=False)[preview_cols].head(int(show_top_n)),
        use_container_width=True,
    )

    with st.expander("Notes on interpretation"):
        st.markdown(
            """
- This app classifies edit identity from sequence context in `Aligned_Sequence`, not from `Reference_Name` alone.
- If the edited amplicon contains lowercase letters, lowercase blocks are treated as intended sites and can be merged across short uppercase gaps using the sidebar setting.
- If no lowercase is provided, the app falls back to automatic WT-vs-edited diff detection.
- `Reference_Name` is retained as a QC field because `Reference`, `HDR`, and `AMBIGUOUS_Reference` can still be informative for interpretation.
- Indel status is split using `n_deleted > 0` or `n_inserted > 0`.
- Reads are summed from `#Reads`, then percentages are computed from the total read count.
- Rows whose local sequence does not cleanly support either WT or intended edited context at one or more sites are placed into `Ambiguous/Other`.
            """
        )


if __name__ == "__main__":
    main()
