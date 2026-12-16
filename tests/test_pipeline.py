import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import ngs_pipeline as p
from app import _guide_cut


def test_wilson():
    lo, hi = p.wilson(70, 100)
    assert 60 < lo < 70 < hi < 80
    assert p.wilson(0, 0) == (None, None)


def test_del_normalization_and_rightmost_repeat():
    ref = "CAAAAAAG"
    event, right = p.normalize(("DEL", 2, "A"), ref)
    assert event[0] == "DEL"
    assert right == 6


def test_guide_pam_plus_and_cut():
    guide = "CCTTGTCAAGGCTATTGGTC"
    ref = "A" * 50 + "TTTG" + guide + "A" * 60
    strand, cut, span = _guide_cut(ref, guide, "NTTR")
    assert strand == "+"
    assert cut == 50 + 4 + 23
    assert span == (54, 74)


def test_guide_pam_minus_and_cut():
    guide = "CCTTGTCAAGGCTATTGGTC"
    oriented = "A" * 60 + "TTTG" + guide + "A" * 50
    ref = p.revcomp(oriented)
    strand, cut, span = _guide_cut(ref, guide, "NTTR")
    assert strand == "-"
    assert cut == len(ref) - (60 + 4 + 23)
    assert span == (len(ref) - (60 + 4 + 20), len(ref) - (60 + 4))


def test_window_anchor_rule(tmp_path):
    ref = "A" * 100
    fasta = tmp_path / "r.fa"
    fasta.write_text(">ref\n" + ref)
    cfg = {
        "gene":"x", "nuclease":"AsCas12f1", "reference_fasta":"r.fa",
        "guide_rna":None, "pam_sequence":None, "cleavage_position":50,
        "quantification_window":{"start":1,"end":50}, "analysis":{"anchor_length":12}
    }
    path = tmp_path / "c.json"; import json; path.write_text(json.dumps(cfg))
    try:
        p.load_config(path)
    except p.ConfigError as e:
        assert "anchor_length" in str(e)
    else:
        assert False, "window should fail the left anchor requirement"


def test_synthetic_100_pair_call_set(tmp_path):
    import json, random
    random.seed(12)
    guide = "CCTTGTCAAGGCTATTGGTC"
    seq = "".join(random.choice("ACGT") for _ in range(160))
    start = 60
    ref = seq[:start-4] + "TTTG" + guide + seq[start+len(guide):]
    cut = start + 23
    window = {"start": cut-30, "end": cut+30}
    (tmp_path / "ref.fa").write_text(">r\n" + ref)
    config = {"gene":"test", "nuclease":"AsCas12f1", "reference_fasta":"ref.fa",
              "guide_rna":guide, "pam_sequence":"NTTR", "cleavage_position":cut,
              "quantification_window":window, "preset":"legacy_v1.3",
              "analysis":{"low_depth_pairs":1}}
    (tmp_path / "config.json").write_text(json.dumps(config))
    cfg = p.load_config(tmp_path / "config.json")
    seqs = [ref] * 70 + [ref[:cut] + ref[cut+5:] for _ in range(20)] + [ref[:cut] + "C" + ref[cut:] for _ in range(10)]
    for mate in ("R1", "R2"):
        with (tmp_path / f"{mate}.fastq").open("w") as f:
            for i, read in enumerate(seqs):
                read = read if mate == "R1" else p.revcomp(read)
                f.write(f"@read{i}/{1 if mate == 'R1' else 2}\n{read}\n+\n{'I'*len(read)}\n")
    result = p.analyse_sample("synthetic", tmp_path/"R1.fastq", tmp_path/"R2.fastq", cfg)
    assert result["informative"] == 100
    assert result["counts"]["WT"] == 70
    assert result["counts"]["DELETION"] == 20
    assert result["counts"]["INSERTION"] == 10
    summary = p.editing_summary_row(result, cfg)
    assert summary["Edited_percent"] == 30.0
