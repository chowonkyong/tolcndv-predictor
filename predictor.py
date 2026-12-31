"""ToLCNDV DNA-A cluster predictor core. Standard library only.

Canonical 6-mer centroid model. Cluster labels (C1-C9) are sequence-derived
identity clusters (97% identity) from 571 of the 785 DNA-A genomes in the
verified cohort; they are not phenotypes, host ranges or virulence classes.
DNA-B-like sequences are detected against a separate 728-genome DNA-B
centroid, are not given a DNA-A cluster label, and are reported with
their five nearest DNA-B reference genomes. Host output is an
auxiliary archive-similarity score only.
"""
import csv, gzip, json, math, os
BASE = os.path.dirname(os.path.abspath(__file__))
MODEL = json.load(open(os.path.join(BASE, "model.json")))
IDX = {k: i for i, k in enumerate(MODEL["kmers"])}
COMP = str.maketrans("ACGT", "TGCA")

def clean(text):
    s = "".join(l for l in text.splitlines() if not l.startswith(">")).upper().replace("U", "T")
    return "".join(c for c in s if c in "ACGTN")

def _rc(s):
    return s.translate(COMP)[::-1]

def feats(s):
    """Canonical 6-mer profile; circular wrap for full-length genomes."""
    v = [0.0] * len(MODEL["kmers"]); n = 0
    circular = len(s) >= 2000
    ss = s + s[:5] if circular else s
    limit = len(s) if circular else len(s) - 5
    for i in range(limit):
        k = ss[i:i + 6]
        if len(k) < 6 or any(ch not in "ACGT" for ch in k):
            continue
        r = k.translate(COMP)[::-1]
        v[IDX[k if k < r else r]] += 1; n += 1
    if not n:
        return v
    v = [math.sqrt(x / n) for x in v]
    norm = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / norm for x in v]

def scores(s, centroids):
    v = feats(s)
    return {lab: sum(a * b for a, b in zip(v, c)) for lab, c in centroids.items()}

def softmax(sc, temp=0.02):
    m = max(sc.values())
    e = {k: math.exp((v - m) / temp) for k, v in sc.items()}
    t = sum(e.values())
    return {k: v / t for k, v in e.items()}

def _primer_site(s, primer):
    """Best binding site of primer on forward strand, circular search."""
    best, pos = 99, -1
    doubled = s + s[:len(primer) - 1]
    for i in range(len(s)):
        mm = sum(1 for a, b in zip(doubled[i:i + len(primer)], primer) if a != b)
        if mm < best:
            best, pos = mm, i + 1
    return best, pos

def primer_check(s, pair=None):
    """In silico check of candidate pair P1 (245 bp, 781/785 within 1 mismatch)."""
    p = pair or MODEL["primers"]
    results = []
    for orient, t in (("as submitted", s), ("reverse complement", _rc(s))):
        fmm, fpos = _primer_site(t, p["forward"])
        rmm, rpos = _primer_site(t, _rc(p["reverse"]))
        amp = None
        if fmm <= 3 and rmm <= 3:
            end = rpos + len(p["reverse"]) - 1
            amp = (end - fpos) % len(s) + 1
        results.append({"orientation": orient, "forward_mismatches": fmm,
                        "forward_position": fpos, "reverse_mismatches": rmm,
                        "reverse_position": rpos, "amplicon_bp": amp})
    return min(results, key=lambda r: r["forward_mismatches"] + r["reverse_mismatches"])

_REFS = None
_VECS = None
def references():
    global _REFS, _VECS
    if _REFS is None:
        meta = {}
        with open(os.path.join(BASE, "reference_metadata.tsv")) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                meta[row["accession"]] = row
        _REFS = []; name = None; buf = []
        parts = sorted(fn for fn in os.listdir(BASE)
                       if fn.startswith("reference_genomes_") and fn.endswith(".fasta"))
        handles = ([open(os.path.join(BASE, fn)) for fn in parts] if parts
                   else [gzip.open(os.path.join(BASE, "references.fasta.gz"), "rt")])
        for fh in handles:
            with fh as f:
                for line in f:
                    line = line.strip()
                    if line.startswith(">"):
                        if name:
                            _REFS.append((name, "".join(buf)))
                        name, buf = line[1:].split("|")[0], []
                    else:
                        buf.append(line)
        if name:
            _REFS.append((name, "".join(buf)))
        _REFS = [(acc, seq, meta.get(acc, {})) for acc, seq in _REFS]
        _VECS = [feats(seq) for _, seq, _ in _REFS]
    return _REFS

def _identity_circular(q, ref):
    """Best ungapped identity over rotation and strand, seed anchored."""
    best = 0.0
    doubled = ref + ref
    for strand in (q, _rc(q)):
        offsets = {0}
        step = max(1, len(strand) // 24)
        for i in range(0, len(strand) - 24, step):
            seed = strand[i:i + 24]
            if any(ch not in "ACGT" for ch in seed):
                continue
            start = 0
            for _ in range(5):
                j = doubled.find(seed, start)
                if j < 0 or j >= len(ref):
                    break
                offsets.add(j - i)
                start = j + 1
        n = min(len(strand), len(ref))
        for off in offsets:
            match = denom = 0
            for i in range(n):
                a, b = strand[i], ref[(i + off) % len(ref)]
                if a in "ACGT" and b in "ACGT":
                    denom += 1
                    match += a == b
            if denom:
                best = max(best, match / denom)
    return best

def nearest(s, top=5):
    references(); v = feats(s)
    scored = sorted(((sum(a * b for a, b in zip(v, rv)), acc, seq, m)
                     for (acc, seq, m), rv in zip(_REFS, _VECS)),
                    key=lambda x: -x[0])[:15]
    out = [{"accession": acc, "cluster": m.get("cluster", ""),
            "country": m.get("country", ""), "host": m.get("host_std", ""),
            "year": m.get("year", ""),
            "kmer_cosine": round(cos, 4),
            "identity_pct": round(100 * _identity_circular(s, seq), 2)}
           for cos, acc, seq, m in scored]
    out.sort(key=lambda r: (-r["identity_pct"], -r["kmer_cosine"]))
    return out[:top]

_B_REFS = None
_B_VECS = None
def dna_b_references():
    """728 DNA-B cohort genomes from split text fasta files."""
    global _B_REFS, _B_VECS
    if _B_REFS is None:
        meta = {}
        with open(os.path.join(BASE, "reference_dna_b_metadata.tsv")) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                meta[row["accession"]] = row
        _B_REFS = []; name = None; buf = []
        parts = sorted(fn for fn in os.listdir(BASE)
                       if fn.startswith("reference_dna_b_") and fn.endswith(".fasta"))
        for fn in parts:
            with open(os.path.join(BASE, fn)) as f:
                for line in f:
                    line = line.strip()
                    if line.startswith(">"):
                        if name:
                            _B_REFS.append((name, "".join(buf)))
                        name, buf = line[1:].split("|")[0], []
                    else:
                        buf.append(line)
        if name:
            _B_REFS.append((name, "".join(buf)))
        _B_REFS = [(acc, seq, meta.get(acc, {})) for acc, seq in _B_REFS]
        _B_VECS = [feats(seq) for _, seq, _ in _B_REFS]
    return _B_REFS

def nearest_dna_b(s, top=5):
    """Five nearest DNA-B references by rotation-aware ungapped identity.
    DNA-B has no cluster labels in this model; none are reported."""
    dna_b_references(); v = feats(s)
    scored = sorted(((sum(a * b for a, b in zip(v, rv)), acc, seq, m)
                     for (acc, seq, m), rv in zip(_B_REFS, _B_VECS)),
                    key=lambda x: -x[0])[:15]
    out = [{"accession": acc, "country": m.get("country", ""),
            "host": m.get("host_std", ""), "year": m.get("year", ""),
            "kmer_cosine": round(cos, 4),
            "identity_pct": round(100 * _identity_circular(s, seq), 2)}
           for cos, acc, seq, m in scored]
    out.sort(key=lambda r: (-r["identity_pct"], -r["kmer_cosine"]))
    return out[:top]

def completeness(s, component="DNA-A"):
    """Length-based completeness check against full-length component
    (DNA-A about 2,739 nt; DNA-B about 2,693 nt, cohort median).
    Circular genome: no start/stop codon check."""
    n = len(s); amb = s.count("N")
    expected = 2693 if component == "DNA-B" else 2739
    if 2500 <= n <= 2900:
        verdict = f"complete-length component ({component} about {expected:,} nt)"
    elif n > 2900:
        verdict = f"longer than {component}; check for concatemer or contamination"
    elif n >= 1000:
        verdict = "fragment; assignment provisional"
    else:
        verdict = "short fragment; assignment provisional"
    return {"length": n, "expected_full_length_nt": expected,
            "ambiguous_bases": amb, "verdict": verdict}

def country_similarity(s, top=5, min_n=3):
    """Cosine to per-country mean 6-mer profiles of the cohort.
    Archive similarity only; not evidence of geographic origin."""
    references(); v = feats(s)
    groups = {}
    for (acc, seq, m), rv in zip(_REFS, _VECS):
        c = (m.get("country") or "").strip()
        if c and c.lower() not in ("missing", "unknown", "nan"):
            groups.setdefault(c, []).append(rv)
    out = []
    for c, vecs in groups.items():
        if len(vecs) < min_n:
            continue
        mean = [sum(vec[i] for vec in vecs) / len(vecs)
                for i in range(len(MODEL["kmers"]))]
        norm = math.sqrt(sum(x * x for x in mean)) or 1.0
        out.append({"country": c, "cohort_n": len(vecs),
                    "cosine": round(sum(a * b / norm for a, b in zip(v, mean)), 4)})
    out.sort(key=lambda r: -r["cosine"])
    return out[:top]

def predict(text):
    s = clean(text)
    if len(s) < 200:
        return {"error": "Sequence too short: at least 200 nt are required.", "length": len(s)}
    comp = scores(s, MODEL["component_centroids"])
    comp_margin = comp["DNA-A"] - comp["DNA-B"]
    r = {"length": len(s), "completeness": completeness(s),
         "component_cosine": {k: round(v, 4) for k, v in comp.items()},
         "component_margin": round(comp_margin, 4)}
    if comp_margin < -0.02:
        r["completeness"] = completeness(s, component="DNA-B")
        r.update({"component": "DNA-B-like", "prediction": None,
                  "nearest_dna_b_references": nearest_dna_b(s),
                  "guidance": "This sequence matches the ToLCNDV DNA-B centroid "
                  "(728-genome separate cohort), not DNA-A. No DNA-A cluster label is "
                  "given. DNA-A and DNA-B are separate molecules that recombine and "
                  "reassort; a DNA-B sequence alone does not identify the paired DNA-A "
                  "cluster. Submit the DNA-A component for cluster assignment. "
                  "The nearest DNA-B references below describe archive similarity "
                  "of this DNA-B sequence only."})
        return r
    r["component"] = "DNA-A-like" if comp_margin > 0.02 else "ambiguous component"
    cs = scores(s, MODEL["cluster_centroids"])
    ranked = sorted(cs, key=cs.get, reverse=True)
    hs = scores(s, MODEL["host_centroids"])
    near = nearest(s)
    r.update({
        "prediction": ranked[0],
        "cluster_cosine": {k: round(v, 4) for k, v in cs.items()},
        "margin": round(cs[ranked[0]] - cs[ranked[1]], 4),
        "runner_up": ranked[1],
        "low_similarity_warning": cs[ranked[0]] < 0.85,
        "reliability": ("full-length range" if len(s) >= 2400 else
                        "fragment, provisional" if len(s) >= 1000
                        else "short fragment, provisional"),
        "nearest_references": near,
        "country_similarity": country_similarity(s),
        "minor_cluster_note": None,
        "host_auxiliary": {
            "scores": {k: round(v, 4) for k, v in hs.items()},
            "softmax_uncalibrated": {k: round(v, 4) for k, v in softmax(hs).items()},
            "warning": "Archive similarity only. Host signal in this cohort is largely "
                       "lineage-confounded, and cluster classification was weakest under "
                       "country holdout (centroid balanced accuracy 0.5966, manuscript v12). "
                       "Do not use as host determination."},
        "primer_p1": primer_check(s),
        "label_note": "Cluster labels are sequence-derived identity clusters (97% "
                      "identity), not phenotypes. A single label can hide mosaic "
                      "ancestry: 201/785 cohort genomes (25.6%) were putative "
                      "recombinant candidates by window ancestry screening."})
    if near and near[0]["cluster"] not in MODEL["cluster_labels"] and near[0]["identity_pct"] >= 97.0:
        r["minor_cluster_note"] = (
            f"Nearest reference {near[0]['accession']} belongs to minor cluster "
            f"{near[0]['cluster']} (outside C1-C9) at {near[0]['identity_pct']}% identity. "
            f"The {ranked[0]} assignment is a forced choice among major clusters.")
    if near and near[0]["identity_pct"] < 91.0:
        r["species_gate_warning"] = (
            "Nearest DNA-A reference identity is below 91%, the species gate used "
            "against NC_004611.1 in the cohort. The sequence may not be ToLCNDV DNA-A, "
            "or may be divergent; treat the cluster label as unreliable.")
    return r

def parse_fasta(text):
    records = []; name = None; buf = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None or buf:
                records.append((name or "query", "\n".join(buf)))
            name, buf = line[1:].strip() or "query", []
        elif line:
            buf.append(line)
    if name is not None or buf:
        records.append((name or "query", "\n".join(buf)))
    return records or [("query", "")]

def predict_records(text):
    return [{"name": name, **predict(seq)} for name, seq in parse_fasta(text)]

if __name__ == "__main__":
    import sys
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
    res = predict_records(text)
    print(json.dumps(res[0] if len(res) == 1 else res, indent=2))
