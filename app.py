"""ToLCNDV DNA-A Cluster Predictor - Streamlit app.
Run locally: streamlit run app.py
Deploy: Streamlit Community Cloud (main file: app.py)
"""
import csv, io, json
import streamlit as st
from predictor import MODEL, predict_records

st.set_page_config(page_title="ToLCNDV DNA-A Cluster Predictor", layout="wide")
st.title("ToLCNDV DNA-A Cluster Predictor")
st.markdown(
    "Identity-cluster assignment (C1-C9) for *tomato leaf curl New Delhi virus* "
    "(ToLCNDV; ICTV *Begomovirus solanumdelhiense*) DNA-A from a nucleotide sequence. "
    "Training cohort: 785 verified DNA-A genomes forming 89 clusters at 97% identity; "
    "classification uses the nine major clusters (n = 571). Cluster labels are "
    "**sequence-derived, not phenotypes**. DNA-B sequences are detected and reported "
    "separately, without a DNA-A cluster label, with their five nearest DNA-B "
    "reference genomes. Host scores are auxiliary "
    "archive-similarity values only.")
with st.sidebar:
    st.header("About")
    st.markdown(
        "**How it works.** Canonical 6-mer profile compared with one centroid per "
        "major cluster, plus DNA-A/DNA-B component centroids (785 DNA-A, 728 DNA-B). "
        "No alignment or deep-learning weights are needed at run time.\n\n"
        "**Validation (manuscript v12, C1-C9, deterministic group splits).** "
        "Centroid balanced accuracy: subcluster 0.8421, country holdout 0.5966, "
        "batch proxy 0.9448. Country is the hardest split; treat labels for "
        "genomes from unsampled countries with caution.\n\n"
        "**Primer check** is *in silico* only. Pair P1 covered 781/785 cohort genomes "
        "within one mismatch; this is not diagnostic sensitivity or specificity.")
    st.markdown("**Major cluster counts**\n\n" + "\n".join(
        f"- {k}: {v}" for k, v in MODEL["cluster_counts_major"].items()))

example = st.selectbox("Load an example (cohort sequence)",
                       ["(none)", "C1", "C2", "C5", "DNA-B"])
default = ""
if example != "(none)":
    ex = MODEL["examples"][example]
    default = f">{ex['accession']} {example}\n{ex['sequence']}"
uploaded = st.file_uploader("Upload a FASTA file (one or more records)",
                            type=["fa", "fasta", "txt"])
text = st.text_area("Or paste ToLCNDV sequence(s) (FASTA or raw)",
                    value=default, height=220)
if uploaded is not None:
    text = uploaded.read().decode("utf-8", "ignore")

if st.button("Predict cluster", type="primary") and text.strip():
    rows = []
    for r in predict_records(text):
        if "error" in r:
            st.error(f"{r['name']}: {r['error']}"); continue
        rows.append(r)
        if r["component"] == "DNA-B-like":
            st.subheader(f"{r['name']} -> DNA-B-like sequence")
            st.warning(r["guidance"])
            c1, c2, c3 = st.columns(3)
            c1.metric("Length", f"{r['length']:,} nt")
            c2.metric("DNA-A cosine", f"{r['component_cosine']['DNA-A']:.3f}")
            c3.metric("DNA-B cosine", f"{r['component_cosine']['DNA-B']:.3f}")
            st.markdown("**Nearest DNA-B references (rotation-aware ungapped "
                        "identity)**")
            st.dataframe(r["nearest_dna_b_references"], hide_index=True,
                         width="stretch")
            comp = r["completeness"]
            st.markdown(f"**Completeness check:** {comp['verdict']} "
                        f"({comp['length']:,} nt; full-length DNA-B about "
                        f"{comp['expected_full_length_nt']:,} nt; "
                        f"{comp['ambiguous_bases']} ambiguous bases).")
            st.divider(); continue
        st.subheader(f"{r['name']} -> cluster {r['prediction']} ({r['component']})")
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Length", f"{r['length']:,} nt")
        c2.metric("Centroid cosine", f"{max(r['cluster_cosine'].values()):.3f}")
        c3.metric("Margin", f"{r['margin']:.3f}")
        c4.metric("Runner-up", r["runner_up"])
        st.caption(f"Reliability: {r['reliability']}. {r['label_note']}")
        if r["component"] == "ambiguous component":
            st.warning("Component assignment is ambiguous (DNA-A and DNA-B cosines are "
                       "close). Check that the sequence is a complete ToLCNDV component.")
        if r["low_similarity_warning"]:
            st.warning("Low similarity to all major-cluster centroids. The sequence may "
                       "not be ToLCNDV DNA-A, or may be divergent.")
        if r.get("species_gate_warning"):
            st.warning(r["species_gate_warning"])
        if r.get("minor_cluster_note"):
            st.info(r["minor_cluster_note"])
        st.dataframe([{"Cluster": k, "Centroid cosine": round(v, 3),
                       "Cohort n": MODEL["cluster_counts_major"][k]}
                      for k, v in sorted(r["cluster_cosine"].items(),
                                         key=lambda kv: -kv[1])],
                     hide_index=True, width="stretch")
        st.markdown("**Nearest DNA-A references (rotation-aware ungapped identity)**")
        st.dataframe(r["nearest_references"], hide_index=True, width="stretch")
        comp = r["completeness"]
        st.markdown(f"**Completeness check:** {comp['verdict']} "
                    f"({comp['length']:,} nt; full-length DNA-A about "
                    f"{comp['expected_full_length_nt']:,} nt; "
                    f"{comp['ambiguous_bases']} ambiguous bases).")
        st.markdown("**Country similarity (archive similarity only, not origin)**")
        st.dataframe(r["country_similarity"], hide_index=True, width="stretch")
        p = r["primer_p1"]
        st.markdown(
            f"**Primer pair P1 check (in silico):** forward "
            f"`{MODEL['primers']['forward']}` {p['forward_mismatches']} mismatch(es) at "
            f"{p['forward_position']}; reverse `{MODEL['primers']['reverse']}` "
            f"{p['reverse_mismatches']} mismatch(es) at {p['reverse_position']}; "
            f"predicted amplicon {p['amplicon_bp']} bp ({p['orientation']}). "
            f"Cohort coverage within one mismatch: "
            f"{MODEL['primers']['coverage_le1mm_weaker_primer']}. Candidates only; "
            "laboratory validation is still required.")
        with st.expander("Auxiliary host similarity (not host determination)"):
            st.warning(r["host_auxiliary"]["warning"])
            st.dataframe([{"Host group": k, "Cosine": round(v, 3),
                           "Uncalibrated score (%)": round(
                               r["host_auxiliary"]["softmax_uncalibrated"][k] * 100, 1),
                           "Cohort n": MODEL["host_counts"][k]}
                          for k, v in sorted(r["host_auxiliary"]["scores"].items(),
                                             key=lambda kv: -kv[1])],
                         hide_index=True, width="stretch")
        st.divider()
    if rows:
        buf = io.StringIO(); w = csv.writer(buf, delimiter="\t")
        w.writerow(["name", "length", "component", "prediction", "margin",
                    "runner_up", "nearest_accession", "nearest_identity_pct"])
        for r in rows:
            near = (r.get("nearest_references")
                    or r.get("nearest_dna_b_references") or [{}])[0]
            w.writerow([r["name"], r["length"], r["component"], r.get("prediction") or "",
                        r.get("margin", ""), r.get("runner_up", ""),
                        near.get("accession", ""), near.get("identity_pct", "")])
        d1, d2 = st.columns(2)
        d1.download_button("Download results (TSV)", buf.getvalue(),
                           file_name="tolcndv_predictions.tsv")
        d2.download_button("Download results (JSON)", json.dumps(rows, indent=2),
                           file_name="tolcndv_predictions.json")
