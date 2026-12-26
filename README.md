# ToLCNDV DNA-A Cluster Predictor

Streamlit app for identity-cluster assignment (C1-C9) of *tomato leaf curl
New Delhi virus* (ToLCNDV; ICTV *Begomovirus solanumdelhiense*) DNA-A from a
nucleotide sequence. Canonical 6-mer centroid model trained on the verified
cohort of 785 DNA-A genomes (89 identity clusters at 97% identity; major
clusters C1-C9, n = 571: C1 322, C2 114, C3 31, C4 26, C5 21, C6 19, C7 15,
C8 13, C9 10).

Cluster labels are **sequence-derived identity clusters, not phenotypes**.
They do not state host range, symptoms or virulence.

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

Command line (standard library only):

```bash
python3 predictor.py examples/example_sequences.fasta
```

Input may be FASTA (one or more records) or a raw sequence, at least 200 nt.
Full-length DNA-A (about 2,739 nt) is expected; fragments are provisional.
Circular rotation and reverse complement are handled.

## Deploy on Streamlit Community Cloud

No public URL has been created for this package yet. To deploy:

1. Push this `predictor/` folder to a GitHub repository (public, or private
   with Streamlit access granted).
2. At <https://share.streamlit.io>, choose **New app**, select the
   repository and branch, and set the main file path to `app.py`
   (if the repository root is the parent folder, use `predictor/app.py`).
3. Deploy, then cite the resulting URL in the manuscript together with the
   repository or archive DOI.

`requirements.txt` lists `streamlit` only; the prediction core
(`predictor.py`) uses the Python standard library.

## What it does

- DNA-A/DNA-B component check against separate centroids (785 DNA-A,
  728 DNA-B). DNA-B-like sequences are reported as DNA-B and receive **no**
  DNA-A cluster label, because the two components are separate molecules
  that recombine and reassort.
- Major-cluster assignment with centroid cosine, margin and runner-up.
  If the nearest reference belongs to a minor cluster (C10-C89) at 97% or
  higher identity, the app says so and marks the major-cluster label as a
  forced choice.
- Nearest DNA-A references (accession, cluster, country, host) with
  rotation-aware ungapped identity.
- Primer pair P1 check *in silico* (forward `AACAGGCCGATGAACAGAAA`,
  reverse `TTGATGTTTTCATCCATCCA`, 245 bp; 781/785 cohort genomes within
  one mismatch, weaker primer). Candidates only.
- Auxiliary host archive-similarity scores (Tomato, Cucurbit including
  cucumber/melon, Potato). **Not host determination**; see limits below.
- TSV and JSON download of all results.

## Validation and limits

Manuscript v7 (C1-C9, n = 571) centroid balanced accuracy: random 0.9605,
subcluster 0.8430, **country holdout 0.3497**, batch proxy 0.8575, period
holdout 1.0000. No embedding beat the centroid or 1-nearest-neighbour
baseline in any split. Country-general classification is therefore weak:
labels for genomes from countries absent from the cohort are unreliable,
and the archive is concentrated in Pakistan (374), India (151) and
China (85).

Further limits:

- Only major clusters C1-C9 are predicted. The remaining 214 genomes form
  80 minor clusters; a query from a minor cluster is forced into C1-C9
  unless the nearest-reference note flags it.
- A single label can hide mosaic ancestry: 201/785 genomes (25.6%) were
  putative recombinant candidates by window ancestry screening.
- Host similarity is lineage-confounded. In the bundled examples the top
  host score is wrong for the C5 tomato example, which is why the panel is
  auxiliary only.
- Primer coverage was counted on the same cohort used to find the
  conserved windows, so it is an upper bound, not diagnostic sensitivity
  or specificity. Off-target checking and wet-lab validation on infected
  material are still required; no sample was available for this analysis.
- Satellite molecules are not modelled; a satellite or non-ToLCNDV
  sequence should trigger the low-similarity or species-gate warning, but
  this has not been tested against a satellite panel.
- Earlier C1-C8 values (centroid 0.9308 identity-cluster scheme, 0.7368
  country scheme, n = 561) come from the retained confusion-panel
  evaluation and must not be mixed with the C1-C9 values above.

Internal sanity checks (2026-12-26, see `validation_results.tsv`):
leave-one-out centroid balanced accuracy 0.9675 on C1-C9 (optimistic,
near-duplicates remain in training) and split-half DNA-A/DNA-B component
separation 393/393 and 364/364.

## Files

`app.py`, `predictor.py`, `model.json`, `references.fasta.gz` (785 DNA-A),
`references.tsv`, `validation_results.tsv`, `examples/`, `tests/`,
`requirements.txt`, `.streamlit/config.toml`.
