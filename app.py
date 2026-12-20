from __future__ import annotations
import csv, hashlib, json, os, shutil, tempfile, threading, time, uuid, zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, Form, HTTPException, UploadFile, Query
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

import ngs_pipeline as ngs

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "runs"
DATA.mkdir(exist_ok=True)
JOBS: dict[str, dict[str, Any]] = {}
LOCK = threading.Lock()

app = FastAPI(title="AsCas12f1 Amplicon NGS Analyzer", version="1.0.0")
app.mount("/static", StaticFiles(directory=ROOT / "static"), name="static")

WEB_DEFAULTS = dict(ngs.PRESETS["legacy_v1.3"])
WEB_DEFAULTS.update({"low_depth_pairs": 1000, "qc_min_informative_fraction": 0.01,
                     "qc_min_mean_identity": 98.0, "qc_max_control_edited": 5.0})


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_csv(path: Path, rows: list[dict]):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader(); w.writerows(rows)


def _guide_cut(reference: str, guide: str, pam: str) -> tuple[str, int, tuple[int,int]]:
    g = guide.upper().replace("U", "T")
    if len(g) != 20 or set(g) - set("ACGT"):
        raise ValueError("Guide spacer must be exactly 20 DNA bases (A/C/G/T; U is converted to T).")
    p = pam.upper()
    if not p or set(p) - set(ngs.IUPAC):
        raise ValueError("PAM must use IUPAC DNA codes.")
    hits = [("+", i) for i in ngs.find_all(reference, g)]
    rc = ngs.revcomp(reference)
    hits += [("-", len(reference) - i - len(g)) for i in ngs.find_all(rc, g)]
    if len(hits) != 1:
        raise ValueError(f"Guide must match reference exactly once across both strands; found {len(hits)} matches.")
    strand, start = hits[0]
    oriented = reference if strand == "+" else rc
    o_start = start if strand == "+" else len(reference) - (start + len(g))
    found = oriented[max(0, o_start-len(p)):o_start]
    import re
    if not ngs.iupac_regex(p).fullmatch(found):
        raise ValueError(f"PAM mismatch: expected {p} immediately 5′ of guide in guide orientation; found '{found}'.")
    oriented_boundary = o_start + 23
    cut_after = oriented_boundary if strand == "+" else len(reference) - oriented_boundary
    if not 1 <= cut_after < len(reference):
        raise ValueError("Calculated cleavage position falls outside the reference.")
    return strand, cut_after, (start, start + len(g))



def _build_consensus_reference(r1_path: Path, r2_path: Path, out_fasta: Path,
                               max_pairs: int | None = None) -> tuple[str, dict]:
    """Build an unedited consensus from overlapping PE reads on a shared R1 coordinate axis.

    Read lengths may vary between pairs. Do not discard a pair merely because its
    inferred outer span differs from the first pair; accumulate each observed
    base at its actual coordinate and require genuine majority support.
    """
    from collections import Counter, defaultdict
    from itertools import islice

    min_overlap, max_mismatch_fraction, min_pairs = 12, 0.08, 20
    pileup = defaultdict(Counter)
    # Store each merged pair's contiguous fragment with its original coordinate.
    # Paired-end fragments usually do not span the entire amplicon, so they must
    # not be filtered as if they were full-length consensus haplotypes.
    read_haplotypes = Counter()
    total = accepted = rejected = 0
    min_position = 0
    max_position = 0

    pairs = ngs.read_pairs(r1_path, r2_path)
    if max_pairs:
        pairs = islice(pairs, int(max_pairs))

    for read_id, (s1, q1), (s2, q2) in pairs:
        total += 1
        s2, q2 = ngs.revcomp(s2), list(reversed(q2))
        best = None
        for offset in range(-len(s2) + min_overlap, len(s1) - min_overlap + 1):
            lo, hi = max(0, offset), min(len(s1), offset + len(s2))
            overlap = hi - lo
            if overlap < min_overlap:
                continue
            compared = [
                (s1[i], s2[i-offset]) for i in range(lo, hi)
                if isinstance(s1[i], str) and isinstance(s2[i-offset], str)
                and s1[i] in "ACGT" and s2[i-offset] in "ACGT"
            ]
            if len(compared) < min_overlap:
                continue
            mismatches = sum(x != y for x, y in compared)
            if mismatches / len(compared) > max_mismatch_fraction:
                continue
            score = len(compared) - 3*mismatches + overlap*0.001
            if best is None or score > best[0]:
                best = (score, offset)

        if best is None:
            rejected += 1
            continue

        offset = best[1]
        pair_bases = {}
        for pos in range(min(0, offset), max(len(s1), offset + len(s2))):
            i, j = pos, pos - offset
            b1 = s1[i] if 0 <= i < len(s1) else None
            b2 = s2[j] if 0 <= j < len(s2) else None
            if b1 and b2:
                if b1 == b2:
                    base = b1
                elif q1[i] > q2[j]:
                    base = b1
                elif q2[j] > q1[i]:
                    base = b2
                else:
                    base = None
            else:
                base = b1 or b2
            # Equal-quality disagreements are intentionally ignored; do not test None with `in`.
            if base is not None and base in "ACGT":
                pair_bases[pos] = base

        if not pair_bases:
            rejected += 1
            continue
        # Preserve contiguous merged read-pair fragments and their shared-axis
        # coordinates. These fragments can contain the complete guide/PAM even
        # when no single pair spans the entire amplicon.
        pair_lo, pair_hi = min(pair_bases), max(pair_bases) + 1
        if len(pair_bases) == pair_hi - pair_lo:
            fragment = "".join(pair_bases[pos] for pos in range(pair_lo, pair_hi))
            read_haplotypes[(pair_lo, fragment)] += 1
        for pos, base in pair_bases.items():
            pileup[pos][base] += 1
        min_position = min(min_position, min(pair_bases))
        max_position = max(max_position, max(pair_bases) + 1)
        accepted += 1

    if total == 0:
        raise ValueError("Unedited control FASTQ contains no read pairs.")
    if accepted < min_pairs:
        raise ValueError(
            f"Only {accepted}/{total} unedited read pairs provided usable overlapping evidence; "
            f"at least {min_pairs} are required. Check R1/R2 orientation, overlap and quality."
        )

    consensus, mixed_positions, uncovered_positions = [], [], []
    low_coverage = []
    allele_support = []
    for pos in range(min_position, max_position):
        counts = pileup.get(pos, Counter())
        depth = sum(counts.values())
        rel_pos = pos + 1 - min_position
        if depth == 0:
            uncovered_positions.append(rel_pos)
            consensus.append("N")
            continue
        base, count = counts.most_common(1)[0]
        # Keep a deterministic major-base scaffold for alignment, but preserve
        # mixed sites as control background instead of rejecting the whole run.
        if count / depth < 0.70:
            mixed_positions.append(rel_pos)
        allele_support.append({
            "position_1based": rel_pos, "depth": depth,
            "allele_counts": dict(sorted(counts.items())),
            "major_base": base, "major_fraction": round(count / depth, 5),
        })
        consensus.append(base)
        if depth < min_pairs:
            low_coverage.append((rel_pos, depth))

    if uncovered_positions:
        raise ValueError(
            f"Unedited consensus has {len(uncovered_positions)} positions with zero coverage "
            f"(first: {uncovered_positions[:10]}). These cannot be used as reference bases. "
            f"Usable pairs: {accepted}/{total}."
        )

    sequence = "".join(consensus)
    if len(sequence) < 2 * WEB_DEFAULTS["anchor_length"] + 1:
        raise ValueError(f"Consensus amplicon is too short ({len(sequence)} bp).")
    out_fasta.write_text(
        f">Unedited_Control_consensus_{len(sequence)}bp\n{sequence}\n",
        encoding="utf-8"
    )
    return sequence, {
        "control_pairs_total": total,
        "control_pairs_merged": accepted,
        "control_pairs_rejected": rejected,
        "control_merge_fraction": round(accepted / total, 5),
        "consensus_length_bp": len(sequence),
        "minimum_majority_support": 0.70,
        "mixed_control_positions_1based": mixed_positions,
        "mixed_control_position_count": len(mixed_positions),
        "control_allele_support": allele_support,
        "control_read_haplotypes": [
            {"start_position_0based": start, "sequence": seq, "read_pairs": count}
            for (start, seq), count in read_haplotypes.most_common(5000)
        ],
        "control_coordinate_origin_0based": min_position,
        "low_coverage_positions": low_coverage,
    }


def _run_job(job_id: str, folder: Path, params: dict, sample_meta: list[dict], input_files: list[Path]):
    try:
        with LOCK: JOBS[job_id]["status"] = "validating"
        fasta = folder / "reference.fasta"
        if not sample_meta or str(sample_meta[0].get("control_type", "")).lower() not in ngs.CONTROL_TYPES:
            raise ValueError("The first uploaded FASTQ pair must be the Unedited Control.")
        _, consensus_qc = _build_consensus_reference(input_files[0], input_files[1], fasta,
                                                     int(params["max_pairs"]) if params.get("max_pairs") else None)
        _, ref = ngs.read_fasta(fasta)
        guide_text = params.get("guide", "").strip().upper().replace("U", "T")
        pam_text = params.get("pam", "").strip().upper()
        if bool(guide_text) != bool(pam_text):
            raise ValueError("Enter both Guide spacer and PAM, or leave both blank for guide-free analysis.")
        guide_allele_qc = None
        if guide_text:
            # Test the consensus first. If mixed-site majority calling hides the
            # exact guide, scan read-backed merged fragments and translate their
            # local coordinates onto the consensus coordinate axis. Do not require
            # a read pair to span the entire amplicon.
            try:
                strand, auto_cut, protospacer = _guide_cut(ref, guide_text, pam_text)
            except ValueError as primary_error:
                candidates = [
                    x for x in consensus_qc.get("control_read_haplotypes", [])
                    if x["read_pairs"] >= 1
                ]
                valid = []
                origin = int(consensus_qc["control_coordinate_origin_0based"])
                for candidate in candidates:
                    try:
                        hit_strand, local_cut, local_protospacer = _guide_cut(
                            candidate["sequence"], guide_text, pam_text
                        )
                        offset = int(candidate["start_position_0based"]) - origin
                        mapped_cut = offset + local_cut
                        mapped_protospacer = (offset + local_protospacer[0],
                                              offset + local_protospacer[1])
                        if not (0 < mapped_cut < len(ref) and
                                0 <= mapped_protospacer[0] < mapped_protospacer[1] <= len(ref)):
                            continue
                        valid.append((candidate["read_pairs"], hit_strand, mapped_cut,
                                      mapped_protospacer, candidate))
                    except ValueError:
                        continue
                if not valid:
                    raise ValueError(
                        f"{primary_error} Scanned {len(candidates)} read-backed merged "
                        "control fragments (at least 1 supporting read pair each); "
                        "none contained the exact spacer with the requested PAM. "
                        "The search no longer requires full-amplicon read pairs."
                    ) from primary_error
                valid.sort(key=lambda x: x[0], reverse=True)
                support, strand, auto_cut, protospacer, selected = valid[0]
                guide_allele_qc = {
                    "selected_fragment_read_pairs": support,
                    "selected_fragment_start_1based": int(selected["start_position_0based"]) - origin + 1,
                    "selected_fragment_length_bp": len(selected["sequence"]),
                    "selected_fragment_fraction_of_merged_pairs": round(
                        support / max(1, consensus_qc["control_pairs_merged"]), 5
                    ),
                    "candidate_fragments_checked": len(candidates),
                    "selection": "highest-support merged control fragment with exact spacer and PAM; coordinates mapped to consensus"
                }
            cut = int(params["cleavage_position"]) if params.get("cleavage_position") else auto_cut
        else:
            strand, protospacer = "NOT_PROVIDED", None
            cut = int(params["cleavage_position"]) if params.get("cleavage_position") else None
        if cut is not None and not 1 <= cut < len(ref):
            raise ValueError(f"Cleavage position must be between 1 and {len(ref)-1}.")
        if params.get("window_start") or params.get("window_end"):
            if not (params.get("window_start") and params.get("window_end")):
                raise ValueError("Enter both Window start and Window end, or leave both blank.")
            ws, we = int(params["window_start"]), int(params["window_end"])
        elif cut is not None:
            ws, we = max(1, cut-30), min(len(ref), cut+30)
        else:
            ws, we = WEB_DEFAULTS["anchor_length"] + 1, len(ref) - WEB_DEFAULTS["anchor_length"]
        if not 1 <= ws <= we <= len(ref):
            raise ValueError("Quantification window must be within the consensus reference.")
        settings = dict(WEB_DEFAULTS)
        settings.update(json.loads(params.get("settings_json") or "{}"))
        if guide_allele_qc:
            consensus_qc["guide_allele_support"] = guide_allele_qc
        # Do not count inherited HBG1/HBG2 mixed-base sites as de-novo substitutions.
        settings["ignore_substitution_positions"] = [
            int(p) - 1 for p in consensus_qc["mixed_control_positions_1based"]
        ]
        # If the exact guide exists only on a read-backed mixed-control allele,
        # load the consensus config in guide-free mode first. load_config() otherwise
        # re-checks the guide against the major-base consensus and rejects it even
        # though _guide_cut() already validated spacer+PAM on real control reads.
        guide_on_consensus = guide_text and not guide_allele_qc
        config = {"gene": params["gene"].strip() or "Unspecified", "nuclease": "AsCas12f1",
                  "reference_fasta": fasta.name, "guide_rna": guide_text if guide_on_consensus else None,
                  "pam_sequence": pam_text if guide_on_consensus else None, "cleavage_position": cut,
                  "quantification_window": {"start": ws, "end": we},
                  "preset": "legacy_v1.3", "analysis": settings}
        coding = params.get("coding_json")
        if coding:
            c = json.loads(coding)
            if c.get("enabled"):
                config["coding_region"] = c
        cfg_path = folder / "config.json"
        cfg_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
        cfg = ngs.load_config(cfg_path)
        if guide_text and guide_allele_qc:
            # Restore the read-validated guide metadata and its consensus-axis
            # coordinates after generic config validation. The analysis reference
            # remains the unedited consensus; only guide discovery used the
            # supported read-backed allele.
            cfg.guide = guide_text
            cfg.pam = pam_text
            cfg.guide_strand = strand
            cfg.protospacer = protospacer
            cfg.cleavage_position = cut
            cfg.raw.update({
                "guide_rna": guide_text,
                "pam_sequence": pam_text,
                "guide_reference_mode": "read_backed_control_fragment",
                "guide_allele_support": guide_allele_qc,
            })
        sample_rows = []
        for i, meta in enumerate(sample_meta):
            r1, r2 = folder / f"sample_{i+1}_R1.fastq", folder / f"sample_{i+1}_R2.fastq"
            sample_rows.append({"sample_id": meta["sample_id"], "r1_file": str(r1), "r2_file": str(r2),
                                "control_type": meta.get("control_type", "none")})
        with LOCK:
            JOBS[job_id].update(status="running", progress=0, message="Starting analysis", total_samples=len(sample_rows))
        aligner = ngs.Aligner(cfg.reference, cfg.analysis)
        summaries, haps, spectra, dels, ins, reads, qcs, genotype_rows = [], [], [], [], [], [], [], []
        for si, sample in enumerate(sample_rows):
            def progress(msg):
                with LOCK:
                    JOBS[job_id]["message"] = msg
                    JOBS[job_id]["progress"] = int(100 * (si + 0.5) / max(1, len(sample_rows)))
            result = ngs.analyse_sample(sample["sample_id"], sample["r1_file"], sample["r2_file"], cfg,
                                        aligner=aligner, max_pairs=int(params["max_pairs"]) if params.get("max_pairs") else None,
                                        progress=progress)
            hap = ngs.haplotype_rows(result, cfg)
            summary = ngs.editing_summary_row(result, cfg, sample)
            summary["Guide_Strand"] = strand
            summary["Guide_Position_1based"] = f"{protospacer[0]+1}-{protospacer[1]}" if protospacer else "NOT_PROVIDED"
            summary["Cleavage_After_Base"] = cut if cut is not None else "NOT_ASSESSED"
            summary["Window_1based"] = f"{ws}-{we}"
            summaries.append(summary); haps.extend(hap)
            ref_window = cfg.reference[ws-1:we]
            guide_lo, guide_hi = protospacer if protospacer else (-1, -1)
            pam_lo = ((guide_lo-len(pam_text)) if strand == "+" else (guide_hi+len(pam_text))) if protospacer else -1
            marker_chars = []
            for rp in range(ws-1, we):
                in_guide = bool(protospacer) and guide_lo <= rp < guide_hi
                in_pam = bool(protospacer) and ((pam_lo <= rp < pam_lo+len(pam_text)) if strand == "+" else (pam_lo-len(pam_text) <= rp < pam_lo))
                marker_chars.append("g" if in_guide else "P" if in_pam else ".")
            marker_line = "".join(marker_chars)
            genotype_rows.append({"Sample": sample["sample_id"], "Row": "Reference_markers", "Read_Pair_Count": "",
                                  "Frequency_Percent": "", "Aligned_Window": ref_window,
                                  "Markers_PAM_gRNA_cut": (marker_line[:max(0,cut-(ws-1))] + "|" + marker_line[max(0,cut-(ws-1)):]) if cut is not None else marker_line})
            for hrow in hap:
                key = tuple(hrow["Variant_Combination"].split(";")) if hrow["Variant_Combination"] != "WT" else ()
                evs = result["hap_events"].get(key, ())
                chars = list(ref_window)
                insertions = {}
                for event, rightmost in evs:
                    kind, pos, bases = event
                    if kind == "DEL":
                        for rp in range(pos, pos+len(bases)):
                            if ws-1 <= rp < we: chars[rp-(ws-1)] = "-"
                    elif kind == "SUB" and ws-1 <= pos < we:
                        chars[pos-(ws-1)] = bases.lower()
                    elif kind == "INS":
                        insertions.setdefault(pos, []).append(bases)
                aligned = "".join(("".join("^"+x for x in insertions.get(rp, []))) + chars[rp-(ws-1)] for rp in range(ws-1,we))
                hrow["Aligned_Genotype"] = aligned
                genotype_rows.append({"Sample": sample["sample_id"], "Row": hrow["Haplotype_ID"],
                                       "Read_Pair_Count": hrow["Read_Pair_Count"],
                                       "Frequency_Percent": hrow["Frequency_Percent"],
                                       "Aligned_Window": aligned, "Markers_PAM_gRNA_cut": ""})
            spectra.extend(ngs.spectrum_rows(result, cfg))
            dels.extend(ngs.size_rows(result, cfg, "DEL")); ins.extend(ngs.size_rows(result, cfg, "INS"))
            reads.extend(result["reads"]); qcs.append(result["qc"])
        controls = [r for r in summaries if str(r.get("Control_type", "")).lower() in ngs.CONTROL_TYPES]
        control_background = controls[0].get("Edited_percent") if controls else None
        for row in summaries:
            if str(row.get("Control_type", "")).lower() not in ngs.CONTROL_TYPES:
                row["Control_Background_Edited_percent"] = control_background
        run_info = {
            "web_app_version": "1.0.0", "pipeline_version": ngs.__version__,
            "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "gene": config["gene"], "nuclease": "AsCas12f1", "guide": guide_text or None, "pam": pam_text or None,
            "guide_strand": strand, "protospacer_1based": [protospacer[0]+1, protospacer[1]] if protospacer else None,
            "cleavage_after_base_1based": cut, "quantification_window_1based_inclusive": [ws, we],
            "reference_source": "Unedited Control paired FASTQ consensus", "reference_consensus_qc": consensus_qc,
            "reference_sha256": cfg.reference_sha256,
            "input_sha256": [{"sample_id": sm["sample_id"], "R1": _sha(Path(sm["r1_file"])), "R2": _sha(Path(sm["r2_file"]))} for sm in sample_rows],
            "effective_analysis_settings": cfg.analysis, "max_pairs": params.get("max_pairs") or None,
            "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "source_pipeline": "Cas12f paired-end amplicon indel pipeline 0.4.0",
        }
        (folder / "run_info.json").write_text(json.dumps(run_info, indent=2), encoding="utf-8")
        position_rows = []
        for sm in sample_rows:
            denom = next((x["Informative_Pairs"] for x in summaries if x["Sample"] == sm["sample_id"]), 0) or 0
            support = {p: {"Deletion_count": 0, "Insertion_count": 0, "Substitution_count": 0} for p in range(ws, we+1)}
            for row in spectra:
                if row["Sample"] != sm["sample_id"]: continue
                typ, pos, count = row["Variant_Type"], row["Reference_Position"], row["Read_Count"]
                if typ == "Deletion":
                    positions = range(int(pos), int(pos) + int(row["Deletion_Size"]))
                    for p in positions:
                        if p in support: support[p]["Deletion_count"] += count
                elif typ == "Substitution" and int(pos) in support:
                    support[int(pos)]["Substitution_count"] += count
                elif typ == "Insertion":
                    p = min(we, max(ws, int(pos)))
                    support[p]["Insertion_count"] += count
            for p, v in support.items():
                rp = p - 1
                pam_region = bool(protospacer) and ((protospacer[0]-len(pam_text) <= rp < protospacer[0]) if strand == "+" else (protospacer[1] <= rp < protospacer[1]+len(pam_text)))
                guide_region = bool(protospacer) and protospacer[0] <= rp < protospacer[1]
                position_rows.append({"Sample": sm["sample_id"], "Position_1based": p,
                    "Relative_to_cut": p-cut if cut is not None else None, "Guide_region": guide_region, "PAM_region": pam_region, **v,
                    "Deletion_percent": round(100*v["Deletion_count"]/denom, 4) if denom else None,
                    "Insertion_percent": round(100*v["Insertion_count"]/denom, 4) if denom else None,
                    "Substitution_percent": round(100*v["Substitution_count"]/denom, 4) if denom else None})
        _write_csv(folder / "Summary.csv", summaries)
        _write_csv(folder / "Haplotypes.csv", haps)
        _write_csv(folder / "Edited_genotypes.csv", genotype_rows)
        _write_csv(folder / "Spectrum.csv", spectra)
        _write_csv(folder / "Position_spectrum.csv", position_rows)
        _write_csv(folder / "Deletion_distribution.csv", dels)
        _write_csv(folder / "Insertion_distribution.csv", ins)
        _write_csv(folder / "Read_classification.csv", reads)
        _write_csv(folder / "Sample_QC.csv", qcs)
        sheets = {
            "Summary": (summaries, None), "Haplotypes": (haps, None), "Edited_genotypes": (genotype_rows, None), "Spectrum": (spectra, None),
            "Deletion_Insertion": (dels+ins, None), "Read_classification": (reads, None),
            "Sample_QC": (qcs, None), "Run_info": ([{"key": k, "value": json.dumps(v) if not isinstance(v,str) else v} for k,v in run_info.items()], None),
        }
        ngs.write_excel(folder / "AsCas12f1_analysis.xlsx", sheets)
        with zipfile.ZipFile(folder / "results.zip", "w", zipfile.ZIP_DEFLATED) as z:
            for f in folder.iterdir():
                if f.is_file() and f.name not in ("results.zip", "config.json") and not f.name.startswith("sample_"):
                    z.write(f, f.name)
        with LOCK:
            JOBS[job_id].update(status="complete", progress=100, message="Analysis complete", summary=summaries,
                                haplotypes=haps, deletion_distribution=dels, position_spectrum=position_rows, files=[f.name for f in folder.iterdir() if f.is_file() and f.name not in ("config.json",) and not f.name.startswith("sample_")],
                                download=f"/api/jobs/{job_id}/download")
    except Exception as e:
        with LOCK:
            JOBS[job_id].update(status="error", progress=100, error=f"{type(e).__name__}: {e}", message="Analysis failed")


@app.get("/", response_class=HTMLResponse)
def home():
    html = (ROOT / "static" / "index.html").read_text(encoding="utf-8")
    return HTMLResponse(
        content=html,
        headers={
            "Cache-Control": "no-store, no-cache, must-revalidate, max-age=0",
            "Pragma": "no-cache",
            "Expires": "0",
        },
    )


@app.post("/api/analyze")
async def submit_analysis(gene: str = Form(...), guide: str = Form(""), pam: str = Form(""),
                          cleavage_position: str = Form(""), window_start: str = Form(""), window_end: str = Form(""),
                          settings_json: str = Form("{}"), samples_json: str = Form(...), coding_json: str = Form(""),
                          max_pairs: str = Form(""), files: list[UploadFile] = File(...)):
    try:
        samples = json.loads(samples_json)
        if not isinstance(samples, list) or not samples:
            raise ValueError("At least one sample is required.")
        if len(files) != 2 * len(samples):
            raise ValueError("Upload exactly two FASTQ files (R1 then R2) for every sample row.")
        ids = [s.get("sample_id", "").strip() for s in samples]
        if any(not x for x in ids) or len(set(ids)) != len(ids):
            raise ValueError("Sample IDs must be non-empty and unique.")
        jid = uuid.uuid4().hex[:12]; folder = DATA / jid; folder.mkdir()
        saved_files = []
        for i, sample in enumerate(samples):
            for mate, up in (("R1", files[2*i]), ("R2", files[2*i+1])):
                suffix = ".fastq.gz" if up.filename.lower().endswith(".gz") else ".fastq"
                dest = folder / f"sample_{i+1}_{mate}{suffix}"
                with dest.open("wb") as out:
                    while chunk := await up.read(1024*1024): out.write(chunk)
                normalized = folder / f"sample_{i+1}_{mate}.fastq"
                if suffix.endswith(".gz"):
                    import gzip
                    with gzip.open(dest, "rb") as src, normalized.open("wb") as dst: shutil.copyfileobj(src, dst, 1024*1024)
                    dest.unlink()
                else: dest.rename(normalized)
                saved_files.append(normalized)
        params = {"gene": gene, "guide": guide, "pam": pam,
                  "cleavage_position": cleavage_position, "window_start": window_start, "window_end": window_end,
                  "settings_json": settings_json, "coding_json": coding_json, "max_pairs": max_pairs}
        with LOCK: JOBS[jid] = {"status":"queued", "progress":0, "message":"Queued", "created":time.time()}
        t = threading.Thread(target=_run_job, args=(jid, folder, params, samples, saved_files), daemon=True); t.start()
        return {"job_id": jid, "status":"queued"}
    except Exception as e:
        raise HTTPException(400, str(e))


@app.get("/api/jobs/{job_id}")
def job_status(job_id: str):
    with LOCK:
        if job_id not in JOBS: raise HTTPException(404, "Job not found")
        return dict(JOBS[job_id])


@app.get("/api/jobs/{job_id}/download")
def download(job_id: str):
    with LOCK:
        if job_id not in JOBS: raise HTTPException(404, "Job not found")
        if JOBS[job_id]["status"] != "complete": raise HTTPException(409, "Job is not complete")
    path = DATA / job_id / "results.zip"
    return FileResponse(path, filename=f"AsCas12f1_{job_id}_results.zip", media_type="application/zip")


@app.get("/api/health")
def health(): return {"status":"ok", "pipeline_version":ngs.__version__, "web_app_version":"1.0.0"}


@app.get("/api/jobs/{job_id}/reads")
def read_rows(job_id: str, q: str = Query(""), classification: str = Query(""), offset: int = 0, limit: int = 100):
    with LOCK:
        if job_id not in JOBS: raise HTTPException(404, "Job not found")
        if JOBS[job_id]["status"] != "complete": raise HTTPException(409, "Job is not complete")
    path = DATA / job_id / "Read_classification.csv"
    found, total = [], 0
    ql = q.lower()
    with path.open(newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if classification and row.get("classification") != classification: continue
            if ql and ql not in json.dumps(row).lower(): continue
            if total >= offset and len(found) < max(1, min(limit, 500)): found.append(row)
            total += 1
    return {"total": total, "offset": offset, "rows": found}
