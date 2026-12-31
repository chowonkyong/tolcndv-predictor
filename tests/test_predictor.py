import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from predictor import MODEL, predict, predict_records, _rc

def test_examples():
    for lab in ("C1", "C2", "C5"):
        ex = MODEL["examples"][lab]
        r = predict(ex["sequence"])
        assert r["component"] == "DNA-A-like", (lab, r["component"])
        assert r["prediction"] == lab, (lab, r["prediction"])
        assert r["nearest_references"][0]["accession"] == ex["accession"]
        assert r["nearest_references"][0]["identity_pct"] == 100.0

def test_dna_b():
    ex = MODEL["examples"]["DNA-B"]
    r = predict(ex["sequence"])
    assert r["component"] == "DNA-B-like"
    assert r["prediction"] is None
    near = r["nearest_dna_b_references"]
    assert len(near) == 5
    assert near[0]["accession"] == ex["accession"]
    assert near[0]["identity_pct"] == 100.0
    assert all(set(n) == {"accession", "country", "host", "year",
                          "kmer_cosine", "identity_pct"} for n in near)
    assert r["completeness"]["expected_full_length_nt"] == 2693
    assert r["completeness"]["verdict"].startswith("complete-length")

def test_rotation_and_rc():
    s = MODEL["examples"]["C1"]["sequence"]
    assert predict(s[1000:] + s[:1000])["prediction"] == "C1"
    assert predict(_rc(s))["prediction"] == "C1"

def test_fragment_and_short():
    s = MODEL["examples"]["C2"]["sequence"]
    assert predict(s[:1000])["prediction"] == "C2"
    assert "error" in predict("ACGT" * 10)

def test_primer():
    r = predict(MODEL["examples"]["C1"]["sequence"])
    assert r["primer_p1"]["forward_mismatches"] <= 1
    assert r["primer_p1"]["reverse_mismatches"] <= 1
    assert r["primer_p1"]["amplicon_bp"] == 245

def test_multi():
    text = open(os.path.join(os.path.dirname(__file__), "..",
                             "examples", "example_sequences.fasta")).read()
    res = predict_records(text)
    assert len(res) == 4
    assert [r.get("prediction") for r in res] == ["C1", "C2", "C5", None]

def test_expanded():
    r = predict(MODEL["examples"]["C1"]["sequence"])
    assert r["completeness"]["verdict"].startswith("complete-length")
    assert len(r["nearest_references"]) == 5
    assert "year" in r["nearest_references"][0]
    assert len(r["country_similarity"]) == 5
    assert all(c["cohort_n"] >= 3 for c in r["country_similarity"])
    frag = predict(MODEL["examples"]["C1"]["sequence"][:800])
    assert "fragment" in frag["completeness"]["verdict"]

if __name__ == "__main__":
    test_examples(); test_dna_b(); test_rotation_and_rc()
    test_fragment_and_short(); test_primer(); test_multi(); test_expanded()
    print("ALL TESTS PASSED")
