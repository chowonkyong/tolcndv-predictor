# ToLCNDV DNA-A Cluster Predictor (expanded)

Streamlit app for identity-cluster assignment (C1-C9) of *tomato leaf curl
New Delhi virus* (ToLCNDV; ICTV *Begomovirus solanumdelhiense*) DNA-A from a
nucleotide sequence. Canonical 6-mer centroid model trained on the verified
cohort of 785 DNA-A genomes (89 identity clusters at 97% identity; major
clusters C1-C9, n = 571: C1 322, C2 114, C3 31, C4 26, C5 21, C6 19, C7 15,
C8 13, C9 10).

Cluster labels are **sequence-derived identity clusters, not phenotypes**.
They do not state host range, symptoms or virulence.

Expanded 2026-12-31 from the 2026-12-26 package: reference genomes as split
text files (no binary archive), completeness check, country similarity,
nearest references with year, updated validation values (manuscript v12).
DNA-B nearest references added the same day.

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
Circular rotation and reverse complement are handled. The web app has an
example selector (C1, C2, C5 and a DNA-B example).

## What it does

- DNA-A/DNA-B component check against separate centroids (785 DNA-A,
  728 DNA-B). DNA-B-like sequences are reported as DNA-B and receive **no**
  DNA-A cluster label, because the two components are separate molecules
  that recombine and reassort. For a DNA-B-like sequence the app shows the
  five nearest DNA-B reference genomes (accession, country, host, year)
  with rotation-aware ungapped identity, plus a DNA-B completeness check
  (full-length DNA-B about 2,693 nt, cohort median). DNA-B has no cluster
  labels in this model; nearest references describe archive similarity of
  the DNA-B sequence only and do not identify a paired DNA-A.
- Major-cluster assignment with centroid cosine, margin and runner-up.
  If the nearest reference belongs to a minor cluster (C10-C89) at 97% or
  higher identity, the app says so and marks the major-cluster label as a
  forced choice.
- Five nearest DNA-A references (accession, cluster, country, host, year)
  with rotation-aware ungapped identity.
- Completeness check: length against full-length DNA-A (about 2,739 nt),
  ambiguous bases and a verdict. Circular genome, so no start/stop check.
- Country similarity: cosine to per-country mean 6-mer profiles of the
  cohort (countries with at least 3 genomes), top 5. Archive similarity
  only; not evidence of geographic origin.
- Primer pair P1 check *in silico* (forward `AACAGGCCGATGAACAGAAA`,
  reverse `TTGATGTTTTCATCCATCCA`, 245 bp; 781/785 cohort genomes within
  one mismatch, weaker primer). Candidates only; laboratory validation
  is still required.
- Auxiliary host archive-similarity scores. Host signal is largely
  lineage-confounded; do not use as host determination.

## Validation

Manuscript v12, C1-C9, deterministic group splits
(`StratifiedGroupKFold(5, shuffle=False)`). Centroid balanced accuracy:
subcluster 0.8421, country holdout 0.5966, batch proxy 0.9448. Country is
the hardest split and no embedding method beat the centroid baseline.

## Files

- `app.py` Streamlit interface; `predictor.py` standard-library core
- `model.json` centroids, primers and examples
- `reference_genomes_1.fasta` ... `reference_genomes_3.fasta`
  785 cohort DNA-A genomes, split text files (each under 1.1 MB)
- `reference_metadata.tsv` accession, cluster, country, host, year
- `reference_dna_b_1.fasta`, `reference_dna_b_2.fasta`
  728 cohort DNA-B genomes, split text files (each under 1.1 MB)
- `reference_dna_b_metadata.tsv` accession, country, host, year, length
- `examples/example_sequences.fasta`, `tests/test_predictor.py`

## Tests

```bash
python3 tests/test_predictor.py
```
