"""Cas12f / CRISPR paired-end amplicon NGS indel pipeline 0.4.0 (single file).

Usage:  python ngs_pipeline.py run config.json --samples samples.csv -o results
        python ngs_pipeline.py validate config.json
        python ngs_pipeline.py fastngs-compare --sample DIR --mock DIR -o out
"""
__version__ = "0.4.0"

# ==================== sequence ====================
import re

_COMP = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
         "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
         "V": "ACG", "N": "ACGT"}


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def iupac_regex(pattern: str) -> re.Pattern:
    return re.compile("".join(f"[{IUPAC[b]}]" for b in pattern))


def find_all(haystack: str, needle: str) -> list:
    return [m.start() for m in re.finditer(f"(?={re.escape(needle)})", haystack)]


def read_fasta(path) -> tuple:
    """Return (id, sequence) of a single-record FASTA."""
    name, chunks = None, []
    with open(path, encoding="utf-8-sig") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    raise ValueError(f"{path}: expected exactly one FASTA record")
                name = line[1:].split()[0] if line[1:].split() else "reference"
            elif line:
                if name is None:
                    raise ValueError(f"{path}: sequence found before FASTA header")
                chunks.append(line.upper())
    seq = "".join(chunks)
    if not seq:
        raise ValueError(f"{path}: empty FASTA")
    if set(seq) - set("ACGT"):
        raise ValueError(f"{path}: reference may contain only A, C, G, T")
    return name, seq

# ==================== variants ====================


def normalize(event, ref):
    """Return (left-aligned event, rightmost equivalent start position)."""
    kind, pos, bases = event
    if kind == "DEL":
        length = len(bases)
        left = pos
        while left > 0 and ref[left - 1] == ref[left + length - 1]:
            left -= 1
        right = pos
        while right + length < len(ref) and ref[right] == ref[right + length]:
            right += 1
        return ("DEL", left, ref[left:left + length]), right
    if kind == "INS":
        left, ins = pos, bases
        while left > 0 and ref[left - 1] == ins[-1]:
            ins = ins[-1] + ins[:-1]
            left -= 1
        right, rot = pos, bases
        while right < len(ref) and ref[right] == rot[0]:
            rot = rot[1:] + rot[0]
            right += 1
        return ("INS", left, ins), right
    return event, pos


def extent(event, right):
    """Reference interval touched by any equivalent placement of the event."""
    kind, pos, bases = event
    if kind == "DEL":
        return pos, right + len(bases)
    if kind == "INS":
        return pos, right
    return pos, pos + 1


def in_window(event, right, window):
    lo, hi = extent(event, right)
    ws, we = window
    if event[0] == "INS":
        return lo <= we and hi >= ws
    return lo < we and hi > ws


def name(event, ref):
    """Readable 1-based identifier, unique within one reference."""
    kind, pos, bases = event
    if kind == "DEL":
        return f"del_{pos + 1}_{pos + len(bases)}_{bases}"
    if kind == "INS":
        return f"ins_{pos}_{pos + 1}_{bases}"
    return f"sub_{pos + 1}{ref[pos]}>{bases}"


def apply(events, ref, window):
    """Haplotype sequence across the window (extended to include overlapping events)."""
    start, end = window
    for kind, pos, bases in events:
        start = min(start, pos)
        end = max(end, pos + (len(bases) if kind == "DEL" else 1))
    out = list(ref[start:end])
    for kind, pos, bases in sorted(events, key=lambda e: e[1], reverse=True):
        i = pos - start
        if kind == "DEL":
            del out[i:i + len(bases)]
        elif kind == "INS":
            out[i:i] = list(bases)
        else:
            out[i] = bases
    return "".join(out)

# ==================== config ====================
import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import json

try:
    import yaml
except ImportError:                      # pragma: no cover - depends on the environment
    yaml = None

pass
pass

# Analysis settings that are software choices (not biology). Recorded in run_info.json.
ANALYSIS_DEFAULTS = {
    "quality_threshold": 20,        # minimum mean Phred of a mate
    "substitution_quality": 30,     # minimum base Phred to call a substitution
    "minimum_variant_quality": 20,  # minimum Phred of inserted / deletion-flanking bases
    "minimum_identity": 97.0,       # percent, over aligned (non-gap) columns
    "minimum_aligned_length": 40,
    "anchor_length": 12,            # aligned bases needed beyond window edges and indels
    "anchor_min_quality": None,     # if set, every anchor base beside a breakpoint must reach it
    "minimum_merge_overlap": 10,    # R1/R2 overlap needed when neither covers the window alone
    "count_substitutions": True,
    "ignore_substitution_positions": [],
    "alignment_mode": "semiglobal", # "local" (soft-clips read ends) or "semiglobal"
    "match_score": 2.0,
    "mismatch_score": -4.0,
    "gap_open_score": -12.0,
    "gap_extend_score": -0.5,
    "adapter_r1": None,
    "adapter_r2": None,
    "low_support_reads": 3,         # variants below this are flagged, never removed
    "low_depth_pairs": 1000,        # samples below this are flagged
    "require_single_mate_coverage": False,
    "target_region_flank": 5,       # bp either side of the guide in TARGET_REGION mode
    "qc_min_informative_fraction": 0.01,
    "qc_min_mean_identity": 98.0,   # percent
    "qc_max_control_edited": 5.0,   # percent, for samples whose control_type is a control
}
# Definitions of the in-house WT-reference pipeline (FINAL V1.3, analytical core V1.2.0).
PRESETS = {
    "legacy_v1.3": {
        "alignment_mode": "local", "match_score": 2.0, "mismatch_score": -3.0,
        "gap_open_score": -6.0, "gap_extend_score": -1.0,
        "quality_threshold": 20, "minimum_aligned_length": 40, "minimum_identity": 97.0,
        "substitution_quality": 30, "anchor_length": 12, "anchor_min_quality": 20,
        "minimum_variant_quality": 20, "count_substitutions": True,
        "require_single_mate_coverage": True,   # one accepted mate must cover the whole window
        "target_region_flank": 5, "low_depth_pairs": 100,
    },
}
PLACEHOLDERS = ("ENTER", "REPLACE", "REQUIRED", "YOUR_")


class ConfigError(ValueError):
    pass


@dataclass
class Config:
    gene: str
    nuclease: str
    reference_id: str
    reference: str
    guide: str
    pam: str
    guide_strand: str
    protospacer: tuple               # 0-based half-open on the reference
    window: tuple                    # 0-based half-open on the reference
    cleavage_position: int           # 1-based: cut lies after this reference base; or None
    coding: dict                     # {start, end, strand, cds_start} 0-based half-open, or None
    expected_variants: list = field(default_factory=list)
    analysis: dict = field(default_factory=dict)
    raw: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)
    expected: list = field(default_factory=list)   # (event, rightmost, id), normalised
    window_mode: str = "WINDOW"

    @property
    def reference_sha256(self):
        return hashlib.sha256(self.reference.encode()).hexdigest()


def _required_text(data, key):
    value = str(data.get(key) or "").strip()
    if not value or value.upper().startswith(PLACEHOLDERS):
        raise ConfigError(f"'{key}' is missing or still a placeholder")
    return value


def _interval(block, name, length):
    """Validate a 1-based inclusive {start, end} block and return 0-based half-open."""
    start, end = block.get("start"), block.get("end")
    if not all(isinstance(v, int) and not isinstance(v, bool) for v in (start, end)):
        raise ConfigError(f"{name}.start and {name}.end must be integers (1-based, inclusive)")
    if not 1 <= start <= end <= length:
        raise ConfigError(f"{name} {start}-{end} is outside the reference (1-{length})")
    return start - 1, end


def load_config(path) -> Config:
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".json":
        data = json.loads(text)
    elif yaml is None:
        raise ConfigError("PyYAML is not installed; use a .json config instead")
    else:
        data = yaml.safe_load(text)
    if not isinstance(data, dict):
        raise ConfigError("config must be a YAML mapping")

    gene = _required_text(data, "gene")
    nuclease = _required_text(data, "nuclease")
    fasta = path.parent / _required_text(data, "reference_fasta")
    if not fasta.is_file():
        raise ConfigError(f"reference_fasta not found: {fasta}")
    ref_id, ref = read_fasta(fasta)
    n = len(ref)
    declared = data.get("amplicon_length")
    if declared is not None and declared != n:
        raise ConfigError(f"amplicon_length={declared} but the FASTA is {n} bp")

    analysis = dict(ANALYSIS_DEFAULTS)
    preset = data.get("preset")
    if preset is not None:
        if preset not in PRESETS:
            raise ConfigError(f"unknown preset {preset!r}; known: {', '.join(PRESETS)}")
        analysis.update(PRESETS[preset])
    user = data.get("analysis") or {}
    unknown = set(user) - set(analysis)
    if unknown:
        raise ConfigError(f"unknown analysis setting(s): {', '.join(sorted(unknown))}")
    analysis.update(user)
    if analysis["alignment_mode"] not in ("local", "semiglobal"):
        raise ConfigError("alignment_mode must be 'local' or 'semiglobal'")

    # Variant-only assays (e.g. a dilution series) may have no guide: both must be explicit nulls.
    no_guide = all(k in data and data[k] is None for k in ("guide_rna", "pam_sequence"))
    if no_guide:
        guide, pam, strand, protospacer = None, None, "NOT_PROVIDED", None
    else:
        guide = _required_text(data, "guide_rna").upper().replace("U", "T")
        if set(guide) - set("ACGT"):
            raise ConfigError("guide_rna must be the spacer only (A/C/G/T/U)")
        pam = _required_text(data, "pam_sequence").upper()
        if set(pam) - set(IUPAC):
            raise ConfigError("pam_sequence must use IUPAC DNA codes")

        hits = [("+", i) for i in find_all(ref, guide)]
        hits += [("-", n - i - len(guide)) for i in find_all(revcomp(ref), guide)]
        if len(hits) != 1:
            raise ConfigError(f"guide_rna must match the reference exactly once; found {len(hits)}")
        strand, start = hits[0]
        protospacer = (start, start + len(guide))
        # Cas12f PAMs lie 5' of the protospacer on the non-target strand.
        oriented = ref if strand == "+" else revcomp(ref)
        o_start = start if strand == "+" else n - protospacer[1]
        found = oriented[max(0, o_start - len(pam)):o_start]
        if not iupac_regex(pam).fullmatch(found):
            raise ConfigError(f"PAM mismatch: expected {pam} 5' of the protospacer, found '{found}'")

    cut = data.get("cleavage_position")
    if cut is not None and not (isinstance(cut, int) and 1 <= cut < n):
        raise ConfigError(f"cleavage_position must be null or an integer from 1 to {n - 1}")

    qw = data.get("quantification_window") or {}
    window_mode = "WINDOW"
    if qw == "target_region" or (isinstance(qw, dict) and qw.get("mode") == "target_region"):
        # Explicit opt-in: window = guide +/- flank, for when the cleavage coordinate is unknown.
        if protospacer is None:
            raise ConfigError("TARGET_REGION mode needs guide_rna")
        flank = (qw.get("flank") if isinstance(qw, dict) else None) or analysis["target_region_flank"]
        window = (max(0, protospacer[0] - flank), min(n, protospacer[1] + flank))
        window_mode = "TARGET_REGION"
    elif qw.get("start") is None or qw.get("end") is None:
        raise ConfigError("quantification_window.start and .end are required (1-based, inclusive); "
                          "they are never inferred (or set mode: target_region explicitly)")
    else:
        window = _interval(qw, "quantification_window", n)

    coding = None
    cr = data.get("coding_region") or {}
    if cr.get("enabled"):
        c_start, c_end = _interval(cr, "coding_region", n)
        c_strand = cr.get("strand", "+")
        if c_strand not in ("+", "-"):
            raise ConfigError("coding_region.strand must be '+' or '-'")
        coding = {"start": c_start, "end": c_end, "strand": c_strand,
                  "cds_start": int(cr.get("cds_position_of_first_base", 1))}

    expected = []
    for item in data.get("expected_variants") or []:
        kind, start = str(item["type"]).lower(), item["start"]
        if not isinstance(start, int) or not 1 <= start <= n:
            raise ConfigError(f"expected_variants {item.get('id')}: start must be 1-{n}")
        if kind == "deletion":
            length = item["length"]
            if not isinstance(length, int) or length < 1 or start - 1 + length > n:
                raise ConfigError(f"expected_variants {item['id']}: invalid length")
            event = ("DEL", start - 1, ref[start - 1:start - 1 + length])
            if item.get("sequence") and str(item["sequence"]).upper() != event[2]:
                raise ConfigError(f"expected_variants {item['id']}: reference has {event[2]} at "
                                  f"{start}, not {item['sequence']}")
        elif kind == "insertion":      # start = reference base that the insertion follows
            event = ("INS", start, str(item["sequence"]).upper())
        else:
            raise ConfigError(f"expected_variants type must be deletion or insertion, not {kind}")
        norm, right = normalize(event, ref)
        expected.append((norm, right, str(item["id"])))

    anchor = analysis["anchor_length"]
    warnings = []
    if no_guide:
        warnings.append("no guide/PAM given: guide and PAM checks were skipped")
    for event, right, label in expected:
        lo, hi = extent(event, right)
        if lo >= window[1] or hi <= window[0]:
            raise ConfigError(f"expected variant {label} lies outside the quantification window")
    if window[0] < anchor or window[1] > n - anchor:
        raise ConfigError(f"quantification_window needs at least anchor_length={anchor} "
                          "reference bases on each side")
    if cut is None:
        warnings.append("cleavage_position is null: positions relative to cleavage are NOT_ASSESSED")
    elif not window[0] < cut < window[1]:
        warnings.append("cleavage_position lies outside the quantification window")

    if window_mode == "TARGET_REGION":
        warnings.append(f"TARGET_REGION mode: window is the guide +/- {analysis['target_region_flank']} bp "
                        f"({window[0] + 1}-{window[1]}, 1-based)")
    return Config(gene=gene, nuclease=nuclease, reference_id=ref_id, reference=ref, guide=guide,
                  pam=pam, guide_strand=strand, protospacer=protospacer, window=window,
                  cleavage_position=cut, coding=coding,
                  expected_variants=data.get("expected_variants") or [], expected=expected,
                  analysis=analysis, raw=data, warnings=warnings, window_mode=window_mode)

# ==================== fastq ====================
import gzip
from itertools import zip_longest


class FastqError(ValueError):
    pass


def _open(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def read_fastq(path):
    """Yield (read_id, sequence, phred_list)."""
    with _open(path) as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            number += 1
            seq, plus, qual = (handle.readline().rstrip("\r\n") for _ in range(3))
            if not header.startswith("@") or not plus.startswith("+") or len(seq) != len(qual) or not seq:
                raise FastqError(f"{path}: malformed or truncated record {number}")
            name = header[1:].split()[0]
            if name.endswith(("/1", "/2")):
                name = name[:-2]
            yield name, seq.upper(), [ord(c) - 33 for c in qual]


def read_pairs(r1, r2):
    """Yield (read_id, (seq1, qual1), (seq2, qual2)); mates must be in the same order."""
    for i, (a, b) in enumerate(zip_longest(read_fastq(r1), read_fastq(r2)), 1):
        if a is None or b is None:
            raise FastqError(f"R1 and R2 have different numbers of reads (from record {i})")
        if a[0] != b[0]:
            raise FastqError(f"read ID mismatch at record {i}: {a[0]!r} vs {b[0]!r}")
        yield a[0], (a[1], a[2]), (b[1], b[2])


def trim_adapter(seq, qual, adapter, min_overlap=8, max_error=0.1):
    """Remove a 3' adapter (mismatches only, no indels)."""
    if not adapter:
        return seq, qual
    adapter = adapter.upper()
    for i in range(len(seq) - min_overlap + 1):
        n = min(len(adapter), len(seq) - i)
        if n < min_overlap:
            break
        if sum(x != y for x, y in zip(seq[i:i + n], adapter)) <= int(n * max_error):
            return seq[:i], qual[:i]
    return seq, qual

# ==================== align ====================
import os
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache

pass

try:
    from Bio.Align import PairwiseAligner
except ImportError:                      # pragma: no cover - depends on the environment
    PairwiseAligner = None

NEG = -10 ** 9


@dataclass(frozen=True)
class Alignment:
    orientation: str      # "+" read as sequenced, "-" reverse-complemented
    score: float
    start: int            # reference interval covered by the read
    end: int
    cigar: str
    columns: int          # aligned (non-gap, non-N) columns
    events: tuple         # ((type, pos, bases), query_index) pairs, unnormalised
    blocks: tuple = ()    # (ref_start, query_start, length) of gap-free segments


def scoring(analysis):
    return (analysis["match_score"], analysis["mismatch_score"],
            analysis["gap_open_score"], analysis["gap_extend_score"])


class BiopythonBackend:
    name = "biopython"

    def __init__(self, reference, analysis):
        self.reference = reference
        a = PairwiseAligner()
        self.local = analysis["alignment_mode"] == "local"
        a.mode = "local" if self.local else "global"
        a.match_score, a.mismatch_score, a.open_gap_score, a.extend_gap_score = scoring(analysis)
        if not self.local:
            a.end_deletion_score = 0.0   # unaligned reference ends are free
        self._a = a

    def best(self, seq):
        scored = [(self._a.score(self.reference, s), o, s) for o, s in (("+", seq), ("-", revcomp(seq)))]
        score, orientation, query = max(scored, key=lambda x: x[0])
        if score <= 0:
            return orientation, 0.0, query, []
        coords = self._a.align(self.reference, query)[0].coordinates
        blocks = [(int(coords[0][i]), int(coords[0][i + 1]), int(coords[1][i]), int(coords[1][i + 1]))
                  for i in range(coords.shape[1] - 1)]
        return orientation, float(score), query, blocks


class PurePythonBackend:
    """Banded Gotoh alignment around the diagonal found by k-mer voting."""
    name = "python"
    K = 11
    BAND = 32

    def __init__(self, reference, analysis):
        self.reference = reference
        self.local = analysis["alignment_mode"] == "local"
        self.match, self.mismatch, self.gap_open, self.gap_extend = scoring(analysis)
        self.index = defaultdict(list)
        for i in range(len(reference) - self.K + 1):
            self.index[reference[i:i + self.K]].append(i)

    def _diagonal(self, query):
        votes = Counter()
        for i in range(len(query) - self.K + 1):
            for j in self.index.get(query[i:i + self.K], ()):
                votes[j - i] += 1
        if not votes:
            return 0, 0
        # a diagonal and its neighbours together, so that a small indel does not split the vote
        best = max(votes, key=lambda d: sum(votes.get(d + k, 0) for k in range(-3, 4)))
        return best, sum(votes.get(best + k, 0) for k in range(-3, 4))

    def _gapless(self, query, diagonal):
        """Best gap-free alignment on one diagonal: (score, q_start, q_end, mismatches)."""
        ref, n = self.reference, len(query)
        if self.local:
            best = (0, 0, 0, 0)
            running, start, mism = 0, 0, 0
            for i in range(n):
                j = i + diagonal
                if not 0 <= j < len(ref):
                    running, start, mism = 0, i + 1, 0
                    continue
                hit = query[i] == ref[j]
                running += self.match if hit else self.mismatch
                mism += not hit
                if running <= 0:
                    running, start, mism = 0, i + 1, 0
                elif running > best[0]:
                    best = (running, start, i + 1, mism)
            return best
        if diagonal < 0 or diagonal + n > len(ref):
            return (0, 0, 0, n)
        mism = sum(query[i] != ref[i + diagonal] for i in range(n))
        return ((n - mism) * self.match + mism * self.mismatch, 0, n, mism)

    def best(self, seq):
        options = []
        for orientation, query in (("+", seq), ("-", revcomp(seq))):
            diagonal, votes = self._diagonal(query)
            options.append((votes, orientation, query, diagonal))
        votes, orientation, query, diagonal = max(options, key=lambda x: x[0])
        if votes == 0:
            return orientation, 0.0, query, []
        score, q0, q1, mism = self._gapless(query, diagonal)
        clipped = len(query) - (q1 - q0)
        if mism <= 1 and clipped <= 2 and score > 0:      # a gap cannot pay for itself here
            r0 = q0 + diagonal
            return orientation, float(score), query, [(r0, r0 + q1 - q0, q0, q1)]
        score, blocks = self._banded(query, diagonal)
        return orientation, float(score), query, blocks

    def _banded(self, q, d0):
        ref, n, R, B = self.reference, len(q), len(self.reference), self.BAND
        mt, mm, go, ge, local = self.match, self.mismatch, self.gap_open, self.gap_extend, self.local
        H = [None] * (n + 1)
        PH = [None] * (n + 1)
        PE = [None] * (n + 1)
        PF = [None] * (n + 1)
        E = [None] * (n + 1)
        F = [None] * (n + 1)
        H[0] = {j: 0 for j in range(max(0, d0 - B), min(R, d0 + B) + 1)}
        PH[0] = {j: "S" for j in H[0]}
        E[0], F[0] = {}, {}
        best, best_cell = NEG, None
        for i in range(1, n + 1):
            Hc, Ec, Fc, Ph, Pe, Pf = {}, {}, {}, {}, {}, {}
            Hp, Fp = H[i - 1], F[i - 1]
            for j in range(max(1, i + d0 - B), min(R, i + d0 + B) + 1):
                diag = Hp.get(j - 1)
                sd = NEG if diag is None else diag + (mt if ref[j - 1] == q[i - 1] else mm)
                h_left, e_left = Hc.get(j - 1), Ec.get(j - 1)
                e_open = NEG if h_left is None else h_left + go
                e_ext = NEG if e_left is None else e_left + ge
                if e_open >= e_ext:
                    e, pe = e_open, "o"
                else:
                    e, pe = e_ext, "x"
                h_up, f_up = Hp.get(j), Fp.get(j)
                f_open = NEG if h_up is None else h_up + go
                f_ext = NEG if f_up is None else f_up + ge
                if f_open >= f_ext:
                    f, pf = f_open, "o"
                else:
                    f, pf = f_ext, "x"
                h, ph = sd, "D"
                if e > h:
                    h, ph = e, "E"
                if f > h:
                    h, ph = f, "F"
                if local and h <= 0:
                    h, ph = 0, "S"
                if h > NEG // 2:
                    Hc[j], Ph[j] = h, ph
                if e > NEG // 2:
                    Ec[j], Pe[j] = e, pe
                if f > NEG // 2:
                    Fc[j], Pf[j] = f, pf
                if local and h > best:
                    best, best_cell = h, (i, j)
            H[i], E[i], F[i], PH[i], PE[i], PF[i] = Hc, Ec, Fc, Ph, Pe, Pf
            if not local and i == n and Hc:
                j = max(Hc, key=lambda x: Hc[x])
                best, best_cell = Hc[j], (n, j)
        if best_cell is None or best <= 0:
            return 0.0, []
        i, j = best_cell
        state, ops = "H", []
        while i > 0:
            if state == "H":
                ptr = PH[i][j]
                if ptr == "S":
                    break
                if ptr == "D":
                    ops.append("M")
                    i, j = i - 1, j - 1
                else:
                    state = ptr
            elif state == "E":
                ops.append("D")
                state = "H" if PE[i][j] == "o" else "E"
                j -= 1
            else:
                ops.append("I")
                state = "H" if PF[i][j] == "o" else "F"
                i -= 1
        ops.reverse()
        blocks, r, qi = [], j, i
        k = 0
        while k < len(ops):
            m = k
            while m < len(ops) and ops[m] == ops[k]:
                m += 1
            n_ops = m - k
            if ops[k] == "M":
                blocks.append((r, r + n_ops, qi, qi + n_ops))
                r, qi = r + n_ops, qi + n_ops
            elif ops[k] == "D":
                blocks.append((r, r + n_ops, qi, qi))
                r += n_ops
            else:
                blocks.append((r, r, qi, qi + n_ops))
                qi += n_ops
            k = m
        return best, blocks


def make_backend(reference, analysis):
    forced = os.environ.get("CAS12F_BACKEND", "").lower()
    if PairwiseAligner is not None and forced != "python":
        return BiopythonBackend(reference, analysis)
    return PurePythonBackend(reference, analysis)


class Aligner:
    def __init__(self, reference, analysis):
        self.reference = reference
        self.backend = make_backend(reference, analysis)
        self.align = lru_cache(maxsize=200_000)(self._align)

    def _align(self, seq):
        orientation, score, query, blocks = self.backend.best(seq)
        aligned = [i for i, b in enumerate(blocks) if b[1] > b[0] and b[3] > b[2]]
        if not aligned:
            return Alignment(orientation, score, 0, 0, "", 0, ())
        first, last = aligned[0], aligned[-1]
        ref = self.reference
        events, cigar, columns, segments = [], [], 0, []
        if blocks[first][2]:
            cigar.append(f"{blocks[first][2]}S")
        for r0, r1, q0, q1 in blocks[first:last + 1]:
            rlen, qlen = r1 - r0, q1 - q0
            if rlen and qlen:
                cigar.append(f"{rlen}M")
                segments.append((r0, q0, rlen))
                for k in range(rlen):
                    if query[q0 + k] == "N":
                        events.append((("N", r0 + k, "N"), q0 + k))
                        continue
                    columns += 1
                    if query[q0 + k] != ref[r0 + k]:
                        events.append((("SUB", r0 + k, query[q0 + k]), q0 + k))
            elif rlen:
                cigar.append(f"{rlen}D")
                events.append((("DEL", r0, ref[r0:r1]), q0))
            else:
                cigar.append(f"{qlen}I")
                events.append((("INS", r0, query[q0:q1]), q0))
        tail = len(query) - blocks[last][3]
        if tail:
            cigar.append(f"{tail}S")
        return Alignment(orientation, score, blocks[first][0], blocks[last][1],
                         "".join(cigar), columns, tuple(events), tuple(segments))

# ==================== pairs ====================
from dataclasses import dataclass

pass
pass

CONFIDENT = ("WT", "DELETION", "INSERTION", "SUBSTITUTION", "COMPLEX")
CLASSES = CONFIDENT + ("AMBIGUOUS", "DISCORDANT", "UNINFORMATIVE", "FAILED_QC")
DELINS_DISTANCE = 5


@dataclass
class Mate:
    status: str                  # OK, AMBIGUOUS, UNINFORMATIVE, FAILED_QC
    reason: str = ""
    start: int = 0
    end: int = 0
    orientation: str = ""
    cigar: str = ""
    identity: float = 0.0
    events: tuple = ()           # ((event, rightmost), ...)
    masked: tuple = ()           # reference positions whose base cannot be called


@dataclass
class Call:
    classification: str
    events: tuple = ()           # ((event, rightmost), ...) inside the window
    source: str = ""             # which mate(s) support the call
    reason: str = ""


def _anchors_ok(aln, q, sites, anchor, minimum):
    """True unless a base within `anchor` of a site is below `minimum` quality."""
    query_index = {r0 + k: q0 + k for r0, q0, n in aln.blocks for k in range(n)}
    for lo, hi in sites:
        for pos in (*range(lo - anchor, lo), *range(hi, hi + anchor)):
            i = query_index.get(pos)
            if i is not None and q[i] < minimum:
                return False
    return True


def analyse_mate(seq, qual, adapter, aligner, cfg):
    a = cfg.analysis
    seq, qual = trim_adapter(seq, qual, adapter)
    if len(seq) < a["minimum_aligned_length"]:
        return Mate("FAILED_QC", "too_short")
    if sum(qual) / len(qual) < a["quality_threshold"]:
        return Mate("FAILED_QC", "low_mean_quality")
    aln = aligner.align(seq)
    q = qual if aln.orientation == "+" else qual[::-1]
    # Identity ignores low-quality mismatches so that noisy bases do not remove whole alleles.
    mixed_sites = set(a.get("ignore_substitution_positions", ()))
    mismatches = sum(
        1 for e, qi in aln.events
        if e[0] == "SUB" and e[1] not in mixed_sites and q[qi] >= a["substitution_quality"]
    )
    # Differences at positions already polymorphic in the unedited control do not
    # reduce identity against the single-base alignment scaffold.
    identity = 100.0 * (aln.columns - mismatches) / aln.columns if aln.columns else 0.0
    info = dict(start=aln.start, end=aln.end, orientation=aln.orientation,
                cigar=aln.cigar, identity=round(identity, 2))
    if aln.end - aln.start < a["minimum_aligned_length"]:
        return Mate("UNINFORMATIVE", "aligned_too_short", **info)
    if identity < a["minimum_identity"]:
        return Mate("UNINFORMATIVE", "low_identity", **info)

    # Substitutions beside an indel are part of that allele, even when they are not counted.
    indel_sites = [(e[1], e[1] + (len(e[2]) if e[0] == "DEL" else 0))
                   for e, _ in aln.events if e[0] in ("DEL", "INS")]
    events, masked, ws_we = [], [], cfg.window
    anchor = a["anchor_length"]
    for event, qi in aln.events:
        kind, pos, bases = event
        if kind == "N":
            masked.append(pos)
            continue
        if kind == "SUB":
            # A mixed allele already present in the unedited control is background,
            # not a sample-specific substitution against the chosen scaffold base.
            if pos in a.get("ignore_substitution_positions", ()):
                masked.append(pos)
                continue
            counted = a["count_substitutions"] or any(
                lo - DELINS_DISTANCE <= pos < hi + DELINS_DISTANCE for lo, hi in indel_sites)
            if not counted:
                continue
            if q[qi] < a["substitution_quality"]:
                masked.append(pos)  # unknown, not evidence for the reference base
            else:
                events.append((event, pos))
            continue
        norm, right = normalize(event, cfg.reference)
        if not in_window(norm, right, ws_we):
            continue
        ref_after = pos + (len(bases) if kind == "DEL" else 0)
        if pos - aln.start < anchor or aln.end - ref_after < anchor:
            return Mate("UNINFORMATIVE", "indel_without_anchor", **info)
        flank = q[max(0, qi - 1):qi + (len(bases) if kind == "INS" else 0) + 1]
        if kind == "INS" and set(bases) - set("ACGT"):
            return Mate("AMBIGUOUS", "N_in_insertion", **info)
        if min(flank) < a["minimum_variant_quality"]:
            return Mate("AMBIGUOUS", "low_quality_at_indel", **info)
        events.append((norm, right))
    if a["anchor_min_quality"] is not None:
        # Every read is held to the same standard: anchors beside the window edges (so that WT
        # and edited reads are filtered alike) and beside each indel breakpoint.
        sites = [cfg.window] + [extent(e, r) for e, r in events if e[0] in ("DEL", "INS")]
        if not _anchors_ok(aln, q, sites, anchor, a["anchor_min_quality"]):
            return Mate("AMBIGUOUS", "low_quality_anchor", **info)
    events = tuple(sorted((e for e in events if in_window(e[0], e[1], ws_we)), key=lambda e: e[0][1]))
    return Mate("OK", events=events, masked=tuple(masked), **info)


CLEAN_MARGIN = 5  # reference-matching bases that suffice to contradict the other mate


def _contradicts(other, event, right, anchor):
    """Does `other`, which does not report this event, show that it is not there?"""
    lo, hi = extent(event, right)
    if lo >= other.start + anchor and hi <= other.end - anchor:
        return True
    # Nearer a read end: only a perfectly reference-matching stretch counts, because an
    # indel hidden at a read end shows up as mismatches.
    lo, hi = lo - CLEAN_MARGIN, hi + CLEAN_MARGIN
    if lo < other.start or hi > other.end:
        return False
    return not any(lo <= p < hi for p in other.masked) and \
        not any(extent(e, r)[0] < hi and extent(e, r)[1] >= lo for e, r in other.events)


def _conflict(m1, m2, anchor):
    """Do the mates disagree at a position that both of them read?"""
    for a, b in ((m1, m2), (m2, m1)):
        seen = {e for e, _ in b.events}
        for event, right in a.events:
            if event in seen or (event[0] == "SUB" and event[1] in b.masked):
                continue
            if _contradicts(b, event, right, anchor):
                return True
    return False


def _label(events):
    if not events:
        return "WT"
    if len(events) > 1:
        return "COMPLEX"
    return {"DEL": "DELETION", "INS": "INSERTION", "SUB": "SUBSTITUTION"}[events[0][0][0]]


def call_pair(m1, m2, cfg):
    a = cfg.analysis
    anchor = a["anchor_length"]
    ws, we = cfg.window
    mates = {"R1": m1, "R2": m2}
    usable = {k: m for k, m in mates.items() if m.status == "OK"}
    if not usable:
        for status in ("AMBIGUOUS", "UNINFORMATIVE", "FAILED_QC"):
            for key, m in mates.items():
                if m.status == status:
                    return Call(status, source=key, reason=m.reason)
    if len(usable) == 2:
        if m1.orientation == m2.orientation:
            return Call("AMBIGUOUS", reason="mates_same_orientation")
        if _conflict(m1, m2, anchor):
            return Call("DISCORDANT", source="R1+R2", reason="mates_disagree")

    covering = {k: m for k, m in usable.items()
                if m.start <= ws - anchor and m.end >= we + anchor}
    if not covering:
        if a["require_single_mate_coverage"]:
            return Call("UNINFORMATIVE", reason="window_not_covered_by_one_mate")
        if len(usable) < 2 or min(m1.end, m2.end) - max(m1.start, m2.start) < a["minimum_merge_overlap"] \
                or min(m1.start, m2.start) > ws - anchor or max(m1.end, m2.end) < we + anchor:
            return Call("UNINFORMATIVE", reason="window_not_covered")
        covering = usable

    supporting = usable if len(usable) == 2 else covering
    events = sorted({e for m in supporting.values() for e in m.events}, key=lambda e: e[0][1])
    # A base is unknown only when no supporting mate can read it.
    sub_positions = {e[1] for e, _ in events if e[0] == "SUB"}
    for pos in range(ws, we):
        readers = [m for m in supporting.values() if m.start <= pos < m.end and pos not in m.masked]
        deleted = any(e[0] == "DEL" and e[1] <= pos < e[1] + len(e[2]) for e, _ in events)
        if not readers and not deleted and pos not in sub_positions:
            return Call("AMBIGUOUS", source="+".join(supporting), reason="uncallable_base_in_window")
    events = tuple(events)
    return Call(_label(events), events, "+".join(sorted(supporting)))

# ==================== frameshift ====================
pass


def assess(events, coding):
    """events: ((event, rightmost), ...). Returns (status, net_bp, cds_positions)."""
    if coding is None:
        return "NOT_ASSESSED", None, ""
    start, end = coding["start"], coding["end"]
    net, positions, indels = 0, [], 0
    for event, right in events:
        kind, pos, bases = event
        lo, hi = extent(event, right)
        if kind == "INS":
            inside = start < lo and hi < end
            outside = hi < start or lo > end
            touches_edge = not inside and not outside
        else:
            inside = lo >= start and hi <= end
            outside = hi <= start or lo >= end
            touches_edge = not inside and not outside
        if outside:
            continue
        if touches_edge:
            return "NOT_ASSESSED_CDS_BOUNDARY", None, ""
        offset = pos - start if coding["strand"] == "+" else end - 1 - pos
        if kind == "INS" and coding["strand"] == "-":
            offset += 1
        positions.append(str(offset + coding["cds_start"]))
        if kind != "SUB":
            indels += 1
            net += len(bases) if kind == "INS" else -len(bases)
    if not positions:
        return "OUTSIDE_CODING", None, ""
    if not indels:
        return "NO_LENGTH_CHANGE", 0, ";".join(positions)
    return ("IN_FRAME" if net % 3 == 0 else "FRAMESHIFT"), net, ";".join(positions)

# ==================== analyze ====================
from collections import Counter

pass
pass
pass
pass
pass


def analyse_sample(sample, r1, r2, cfg, aligner=None, max_pairs=None, progress=None):
    aligner = aligner or Aligner(cfg.reference, cfg.analysis)
    a = cfg.analysis
    expected = {name(e, cfg.reference): label for e, _, label in cfg.expected}
    counts, haplotypes, hap_events, rows = Counter(), Counter(), {}, []
    qc, assay = Counter(), Counter()
    lengths = {"R1": Counter(), "R2": Counter()}
    qual_sum = {"R1": 0, "R2": 0}
    identity = [0.0, 0]          # sum and count over accepted mates

    for read_id, (s1, q1), (s2, q2) in read_pairs(r1, r2):
        if max_pairs and qc["total_pairs"] >= max_pairs:
            break
        qc["total_pairs"] += 1
        if progress and qc["total_pairs"] % 5000 == 0:
            progress(f"{sample}: {qc['total_pairs']} pairs processed")
        mates = []
        for tag, seq, qual, adapter in (("R1", s1, q1, a["adapter_r1"]), ("R2", s2, q2, a["adapter_r2"])):
            lengths[tag][len(seq)] += 1
            qual_sum[tag] += sum(qual) / len(qual)
            mates.append(analyse_mate(seq, qual, adapter, aligner, cfg))
        m1, m2 = mates
        for m in mates:
            if m.status == "OK":
                identity[0] += m.identity
                identity[1] += 1
        ok1, ok2 = m1.status != "FAILED_QC", m2.status != "FAILED_QC"
        qc["r1_pass"] += ok1
        qc["r2_pass"] += ok2
        qc["both_pass"] += ok1 and ok2

        call = call_pair(m1, m2, cfg)
        counts[call.classification] += 1
        ids = [name(e, cfg.reference) for e, _ in call.events]
        if call.classification in CONFIDENT:
            key = tuple(ids)
            haplotypes[key] += 1
            hap_events[key] = call.events
        if call.classification == "WT":
            assay_class = "WT"
        elif call.classification in CONFIDENT:
            assay_class = "EXACT_TARGET" if len(ids) == 1 and ids[0] in expected else "OTHER"
        else:
            assay_class = call.classification
        assay[assay_class] += 1
        rows.append({
            "sample_id": sample, "read_pair_id": read_id, "classification": call.classification,
            "assay_class": assay_class, "variants": ";".join(ids), "evidence": call.source,
            "exclusion_reason": call.reason,
            **{f"{t}_{k}": getattr(m, k) for t, m in (("r1", m1), ("r2", m2))
               for k in ("status", "reason", "orientation", "start", "end", "cigar", "identity")},
        })
    for row in rows:  # report alignment starts 1-based
        for t in ("r1", "r2"):
            if row[f"{t}_cigar"]:
                row[f"{t}_start"] += 1

    n = qc["total_pairs"]
    informative = sum(counts[c] for c in CONFIDENT)
    sample_qc = {
        "sample_id": sample, "total_read_pairs": n, "r1_accepted": qc["r1_pass"],
        "r2_accepted": qc["r2_pass"], "both_mates_accepted": qc["both_pass"],
        "informative_pairs": informative,
        **{f"{c.lower()}_count": counts[c] for c in CLASSES},
    }
    for tag in ("R1", "R2"):
        t, dist = tag.lower(), lengths[tag]
        sample_qc[f"{t}_mean_read_quality"] = round(qual_sum[tag] / n, 2) if n else None
        sample_qc[f"{t}_length_min"] = min(dist) if dist else None
        sample_qc[f"{t}_length_mode"] = dist.most_common(1)[0][0] if dist else None
        sample_qc[f"{t}_length_max"] = max(dist) if dist else None
    flags = []
    if informative < a["low_depth_pairs"]:
        flags.append("LOW_DEPTH")
    if n and informative / n < 0.5:
        flags.append("LOW_INFORMATIVE_FRACTION")
    if n and counts["DISCORDANT"] / n > 0.05:
        flags.append("HIGH_DISCORDANT")
    if max_pairs and n >= max_pairs:
        flags.append("SUBSAMPLED_FIRST_%d_PAIRS" % max_pairs)
    sample_qc["qc_status"] = ";".join(flags) or "PASS"

    kinds = Counter()
    for key, count in haplotypes.items():
        types = {e[0] for e, _ in hap_events[key]}
        if not key:
            continue
        kinds["edited"] += count
        kinds["insertion"] += count * ("INS" in types)
        kinds["deletion"] += count * ("DEL" in types)
        kinds["substitution_only"] += count * (types == {"SUB"})
        kinds["complex"] += count * (len(key) > 1)
    return {"sample": sample, "qc": sample_qc, "kinds": kinds,
            "accepted_identity": identity[0] / identity[1] if identity[1] else None, "counts": counts, "haplotypes": haplotypes,
            "hap_events": hap_events, "reads": rows, "informative": informative,
            "expected": expected, "assay": assay}


def pct(count, total):
    return round(100.0 * count / total, 4) if total else None


def haplotype_rows(result, cfg):
    total, rows = result["informative"], []
    ordered = sorted(result["haplotypes"].items(), key=lambda kv: (-kv[1], kv[0]))
    for i, (key, count) in enumerate(ordered, 1):
        events = result["hap_events"][key]
        status, net, cds = assess(events, cfg.coding)
        if not key:
            status, net = "NOT_APPLICABLE_WT", 0
        rows.append({
            "Sample": result["sample"], "Haplotype_ID": f"H{i}",
            "Variant_Combination": ";".join(key) or "WT",
            "Haplotype_Sequence": apply([e for e, _ in events], cfg.reference, cfg.window),
            "Read_Pair_Count": count, "Frequency_Percent": pct(count, total),
            "Denominator_Informative_Pairs": total,
            "Frame_Status": status, "Net_Coding_Change_bp": net, "CDS_Positions": cds,
            "QC_Status": "LOW_SUPPORT" if count < cfg.analysis["low_support_reads"] else "PASS",
        })
    return rows


def spectrum_rows(result, cfg):
    """Event based: a pair with two events appears in two rows. Do not sum to 100%."""
    total = result["informative"]
    support, lookup = Counter(), {}
    for key, count in result["haplotypes"].items():
        for event, right in result["hap_events"][key]:
            vid = name(event, cfg.reference)
            support[vid] += count
            lookup[vid] = event
    rows = []
    for vid, count in sorted(support.items(), key=lambda kv: (-kv[1], kv[0])):
        kind, pos, bases = lookup[vid]
        cut = cfg.cleavage_position
        rows.append({
            "Sample": result["sample"], "Variant_ID": vid,
            "Variant_Type": {"DEL": "Deletion", "INS": "Insertion", "SUB": "Substitution"}[kind],
            "Reference_Position": pos if kind == "INS" else pos + 1,
            "Position_Relative_to_Cleavage": "NOT_ASSESSED" if cut is None else pos - cut,
            "Deletion_Size": len(bases) if kind == "DEL" else 0,
            "Insertion_Size": len(bases) if kind == "INS" else 0,
            "Inserted_Sequence": bases if kind == "INS" else "",
            "Deleted_Sequence": bases if kind == "DEL" else "",
            "Read_Count": count, "Frequency_Percent": pct(count, total),
            "Denominator_Informative_Pairs": total,
            "Expected_Variant_ID": result["expected"].get(vid, ""),
            "Confidence_or_QC_Status": "LOW_SUPPORT" if count < cfg.analysis["low_support_reads"] else "PASS",
        })
    return rows


def size_rows(result, cfg, kind):
    """Pairs carrying at least one deletion (or insertion) of each size."""
    total, sizes = result["informative"], Counter()
    for key, count in result["haplotypes"].items():
        for size in {len(e[2]) for e, _ in result["hap_events"][key] if e[0] == kind}:
            sizes[size] += count
    sign = "-" if kind == "DEL" else "+"
    return [{"Sample": result["sample"], "Size_bp": s, "Label": f"{sign}{s}", "Read_Count": c,
             "Frequency_Percent": pct(c, total), "Denominator_Informative_Pairs": total}
            for s, c in sorted(sizes.items())]


def comparison_row(result, cfg, haps):
    total, c = result["informative"], result["counts"]
    with_kind = Counter()
    for key, count in result["haplotypes"].items():
        for kind in {e[0] for e, _ in result["hap_events"][key]}:
            with_kind[kind] += count
        if any(e[0] in ("DEL", "INS") for e, _ in result["hap_events"][key]):
            with_kind["INDEL"] += count
    frame = Counter()
    for h in haps:
        frame[h["Frame_Status"]] += h["Read_Pair_Count"]
    row = {"sample_id": result["sample"], "gene": cfg.gene, "denominator_informative_pairs": total}
    for label in ("WT", "DELETION", "INSERTION", "SUBSTITUTION", "COMPLEX"):
        row[f"{label.lower()}_class_pct"] = pct(c[label], total)
    row["non_wt_pct"] = pct(total - c["WT"], total)
    row["any_indel_pct"] = pct(with_kind["INDEL"], total)
    row["any_deletion_event_pct"] = pct(with_kind["DEL"], total)
    row["any_insertion_event_pct"] = pct(with_kind["INS"], total)
    assay = result["assay"]
    for key in ("WT", "EXACT_TARGET", "OTHER", "AMBIGUOUS", "DISCORDANT", "UNINFORMATIVE", "FAILED_QC"):
        row[f"{key.lower()}_count"] = assay[key]
    if result["expected"]:
        row["exact_target_pct_among_informative"] = pct(assay["EXACT_TARGET"], total)
        row["denominator_wt_plus_exact_target"] = assay["WT"] + assay["EXACT_TARGET"]
        row["exact_target_pct_among_wt_plus_target"] = pct(assay["EXACT_TARGET"],
                                                          assay["WT"] + assay["EXACT_TARGET"])
    row["other_pct_among_informative"] = pct(assay["OTHER"], total)
    assessed = cfg.coding is not None
    row["frameshift_pct"] = pct(frame["FRAMESHIFT"], total) if assessed else "NOT_ASSESSED"
    row["in_frame_pct"] = pct(frame["IN_FRAME"], total) if assessed else "NOT_ASSESSED"
    for vid, label in result["expected"].items():
        exact = result["haplotypes"].get((vid,), 0)
        row[f"{label}_count"] = exact
        row[f"{label}_pct_of_informative"] = pct(exact, total)
        row[f"{label}_denominator_wt_plus_target"] = c["WT"] + exact
        row[f"{label}_pct_among_wt_plus_target"] = pct(exact, c["WT"] + exact)
    row["qc_status"] = result["qc"]["qc_status"]
    return row


def wilson(successes, n, z=1.959964):
    """Wilson score interval (percent) for a proportion."""
    if n == 0:
        return None, None
    p = successes / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / (1 + z * z / n)
    return round(100 * max(0.0, centre - half), 4), round(100 * min(1.0, centre + half), 4)


CONTROL_TYPES = ("mock", "control", "untreated", "wt", "negative")


def editing_summary_row(result, cfg, meta=None):
    """Metrics defined by the in-house pipeline; denominator is Informative_Pairs."""
    a, total, kinds = cfg.analysis, result["informative"], result["kinds"]
    pairs = result["qc"]["total_read_pairs"]
    row = {"Sample": result["sample"], "Mode": cfg.window_mode, "Total_Pairs": pairs,
           "Informative_Pairs": total,
           "Informative_fraction_percent": pct(total, pairs)}
    counts = {"WT": total - kinds["edited"], "Edited": kinds["edited"], "Insertion": kinds["insertion"],
              "Deletion": kinds["deletion"], "Substitution_only": kinds["substitution_only"],
              "Complex_Edit": kinds["complex"]}
    for label, count in counts.items():
        lo, hi = wilson(count, total)
        row[f"{label}_count"] = count
        row[f"{label}_percent"] = pct(count, total)
        row[f"{label}_CI95_low"], row[f"{label}_CI95_high"] = lo, hi
    ident = result["accepted_identity"]
    row["Mean_accepted_base_identity_percent"] = None if ident is None else round(ident, 3)
    flags = []
    if total < 100:
        flags.append("INFORMATIVE_PAIRS_LT_100")
    if pairs and total / pairs < a["qc_min_informative_fraction"]:
        flags.append("INFORMATIVE_FRACTION_LT_1PCT")
    if ident is not None and ident < a["qc_min_mean_identity"]:
        flags.append("MEAN_IDENTITY_LT_98PCT")
    control = str((meta or {}).get("control_type") or "").lower()
    if control in CONTROL_TYPES and total and 100.0 * kinds["edited"] / total > a["qc_max_control_edited"]:
        flags.append("CONTROL_EDITED_GT_5PCT")
    row["QC_Status"] = "REVIEW" if flags else "CLEAR"
    row["QC_Flags"] = ";".join(flags)
    row["Control_type"] = control
    return row

# ==================== dilution ====================
import math

# two-sided 95% Student t critical values, df 1-30
T95 = (12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179,
       2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064,
       2.060, 2.056, 2.052, 2.048, 2.045, 2.042)


def points(rows, nominal, measured):
    out = []
    for row in rows:
        x, y = row.get(nominal), row.get(measured)
        if x not in (None, "") and y not in (None, ""):
            out.append((float(x), float(y)))
    return out


def fit(data):
    """Least squares measured = slope * nominal + intercept, plus error against identity."""
    n = len(data)
    if n < 3 or len({x for x, _ in data}) < 2:
        raise ValueError("dilution analysis needs at least 3 points and 2 nominal levels")
    mx = sum(x for x, _ in data) / n
    my = sum(y for _, y in data) / n
    sxx = sum((x - mx) ** 2 for x, _ in data)
    syy = sum((y - my) ** 2 for _, y in data)
    slope = sum((x - mx) * (y - my) for x, y in data) / sxx
    intercept = my - slope * mx
    sse = sum((y - slope * x - intercept) ** 2 for x, y in data)
    variance = sse / (n - 2)
    t = T95[n - 3] if n - 2 <= len(T95) else 1.96
    se_slope = math.sqrt(variance / sxx)
    se_intercept = math.sqrt(variance * (1 / n + mx ** 2 / sxx))
    return {
        "n_points": n, "slope": slope, "slope_ci95_low": slope - t * se_slope,
        "slope_ci95_high": slope + t * se_slope, "intercept": intercept,
        "intercept_ci95_low": intercept - t * se_intercept,
        "intercept_ci95_high": intercept + t * se_intercept,
        "r_squared": 1 - sse / syy if syy else float("nan"),
        "mean_absolute_error": sum(abs(y - x) for x, y in data) / n,
        "rmse": math.sqrt(sum((y - x) ** 2 for x, y in data) / n),
    }

# ==================== report ====================
import csv
import hashlib
import os
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

try:
    import Bio
except ImportError:                      # pragma: no cover - depends on the environment
    Bio = None
try:
    import openpyxl
    import openpyxl.styles
    import openpyxl.utils
except ImportError:                      # pragma: no cover
    openpyxl = None
try:
    import yaml
except ImportError:                      # pragma: no cover
    yaml = None

pass

SPECTRUM = ["Sample", "Variant_ID", "Variant_Type", "Reference_Position", "Position_Relative_to_Cleavage",
            "Deletion_Size", "Insertion_Size", "Inserted_Sequence", "Deleted_Sequence", "Read_Count",
            "Frequency_Percent", "Denominator_Informative_Pairs", "Expected_Variant_ID",
            "Confidence_or_QC_Status"]
SIZES = ["Sample", "Size_bp", "Label", "Read_Count", "Frequency_Percent", "Denominator_Informative_Pairs"]
HAPLOTYPES = ["Sample", "Haplotype_ID", "Variant_Combination", "Haplotype_Sequence", "Read_Pair_Count",
              "Frequency_Percent", "Denominator_Informative_Pairs", "Frame_Status",
              "Net_Coding_Change_bp", "CDS_Positions", "QC_Status"]
FRAMES = ["Sample", "Frame_Status", "Read_Pair_Count", "Frequency_Percent", "Denominator_Informative_Pairs"]


def write_csv(path, rows, columns=None):
    columns = columns or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, restval="")
        writer.writeheader()
        writer.writerows(rows)


def write_excel(path, sheets):
    if openpyxl is None:
        return False
    book = openpyxl.Workbook()
    book.remove(book.active)
    for title, (rows, columns) in sheets.items():
        sheet = book.create_sheet(title[:31])
        columns = columns or list(dict.fromkeys(k for r in rows for k in r))
        sheet.append(columns)
        for row in rows:
            sheet.append([row.get(c, "") for c in columns])
        for cell in sheet[1]:
            cell.font = openpyxl.styles.Font(bold=True)
        sheet.freeze_panes = "B2"
        for i, column in enumerate(columns, 1):
            sheet.column_dimensions[openpyxl.utils.get_column_letter(i)].width = max(12, min(40, len(column) + 2))
    book.save(path)
    return True


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_run_info(out, cfg, samples):
    info = {
        "pipeline_version": __version__, "python": platform.python_version(), "biopython": Bio.__version__ if Bio else "not installed",
        "alignment_backend": os.environ.get("CAS12F_BACKEND") or ("biopython" if Bio else "python"),
        "pyyaml": yaml.__version__ if yaml else "not installed", "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "config": cfg.raw, "effective_analysis_settings": cfg.analysis,
        "reference_id": cfg.reference_id, "reference_sha256": cfg.reference_sha256,
        "guide_strand": cfg.guide_strand,
        "coordinates": {"system": "1-based inclusive", "protospacer": cfg.protospacer and [cfg.protospacer[0] + 1, cfg.protospacer[1]],
                        "quantification_window": [cfg.window[0] + 1, cfg.window[1]],
                        "cleavage_after_base": cfg.cleavage_position},
        "warnings": cfg.warnings,
        "inputs": [{"sample_id": s["sample_id"], "r1": Path(s["r1_file"]).name, "r1_sha256": file_sha256(s["r1_file"]),
                    "r2": Path(s["r2_file"]).name, "r2_sha256": file_sha256(s["r2_file"]),
                    "metadata": {k: v for k, v in s.items() if k not in ("r1_file", "r2_file")}}
                   for s in samples],
    }
    (Path(out) / "run_info.json").write_text(json.dumps(info, indent=2, default=str), encoding="utf-8")

# ==================== fastngs ====================
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

pass
pass

FILE = re.compile(r"^(?P<prefix>.+)\.(?P<index>\d+)\.(?P<kind>fasta|depth\.xls|variants\.xls|ab1)$")
BASES = "ACGT"
COMPLEMENT = dict(zip("ACGT", "TGCA"))


class InputError(ValueError):
    pass


@dataclass
class Contig:
    index: int
    seq: str
    counts: dict = field(default_factory=dict)     # 0-based position -> {A, C, G, T}
    variants: list = field(default_factory=list)   # (pos 1-based, ref, alt, evidence)


def find_sets(path):
    """Group result files by sample prefix. `path` is a directory or one file of the set."""
    path = Path(path)
    folder = path if path.is_dir() else path.parent
    groups = defaultdict(lambda: defaultdict(dict))
    for item in sorted(folder.iterdir()):
        m = FILE.match(item.name)
        if m:
            groups[m["prefix"]][int(m["index"])][m["kind"]] = item
    if not path.is_dir():
        m = FILE.match(path.name)
        if not m:
            raise InputError(f"{path.name} does not look like a FastNGS result file")
        return {m["prefix"]: groups[m["prefix"]]}
    return dict(groups)


def load_set(path, prefix=None):
    groups = find_sets(path)
    if prefix:
        groups = {k: v for k, v in groups.items() if k == prefix}
    if len(groups) != 1:
        raise InputError(f"{path}: expected one sample, found {len(groups)} "
                         f"({', '.join(sorted(groups)) or 'none'}); pass the prefix to choose")
    name, files = next(iter(groups.items()))
    contigs = {}
    for index, kinds in sorted(files.items()):
        if "fasta" not in kinds or "depth.xls" not in kinds:
            raise InputError(f"{name}.{index}: both .fasta and .depth.xls are required")
        _, seq = read_fasta(kinds["fasta"])
        contig = Contig(index, seq)
        with open(kinds["depth.xls"], newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                pos = int(row["pos"]) - 1
                if pos < 0 or pos >= len(seq):
                    continue                    # the provider may report positions beyond the contig
                contig.counts[pos] = {b: int(row[b]) for b in BASES}
        if not contig.counts:
            raise InputError(f"{name}.{index}: no depth rows inside the contig")
        if "variants.xls" in kinds:
            with open(kinds["variants.xls"], newline="", encoding="utf-8-sig") as handle:
                contig.variants = [(int(r["POS"]), r["REF"], r["ALT"], r["EVIDENCE"])
                                   for r in csv.DictReader(handle, delimiter="\t")]
        contigs[index] = contig
    return name, contigs


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher test for [[a, b], [c, d]]."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if n == 0:
        return 1.0
    lo, hi = max(0, c1 - r2), min(r1, c1)

    def log_p(k):
        return (math.lgamma(r1 + 1) + math.lgamma(r2 + 1) + math.lgamma(c1 + 1) + math.lgamma(n - c1 + 1)
                - math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(r1 - k + 1)
                - math.lgamma(c1 - k + 1) - math.lgamma(r2 - c1 + k + 1))

    observed = log_p(a)
    return min(1.0, sum(math.exp(lp) for lp in (log_p(k) for k in range(lo, hi + 1))
                        if lp <= observed + 1e-9))


def benjamini_hochberg(pvalues):
    order = sorted(range(len(pvalues)), key=lambda i: pvalues[i])
    q, running = [1.0] * len(pvalues), 1.0
    for rank in range(len(order), 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * len(pvalues) / rank)
        q[i] = running
    return q


LOCAL = {"alignment_mode": "local", "match_score": 2, "mismatch_score": -3,
         "gap_open_score": -8, "gap_extend_score": -1}


def map_contig(sample, mock_contigs, prefer=None):
    """Best mock contig for a sample contig: (mock, orientation, blocks) or None."""
    best = None
    for mock in mock_contigs.values():
        orientation, score, _, blocks = make_backend(mock.seq, LOCAL).best(sample.seq)
        key = (score, mock.index == prefer)
        if blocks and (best is None or key > best[0]):
            best = (key, mock, orientation, blocks)
    return None if best is None else best[1:]


def alignment_columns(blocks, strand, sample_length):
    """Return aligned columns and gap events in mock/sample 0-based coordinates."""
    columns, events = [], []
    for m0, m1, q0, q1 in blocks:
        if m1 - m0 == q1 - q0:
            columns += [(m0 + k, q0 + k) for k in range(m1 - m0)]
        elif m1 > m0:
            events.append(("DELETION_IN_SAMPLE", m0, m1 - m0, q0))
        else:
            events.append(("INSERTION_IN_SAMPLE", m0, q1 - q0, q0))
    to_sample = (lambda q: q) if strand == "+" else (lambda q: sample_length - 1 - q)
    return [(m, to_sample(q)) for m, q in columns], events, to_sample


def compare(sample_contigs, mock_contigs, min_depth=100, min_delta=0.02, q_cutoff=0.01,
            min_identity=0.9, min_coverage=0.5):
    contig_rows, diff_rows, allele_rows = [], [], []
    for sample in sample_contigs.values():
        found = map_contig(sample, mock_contigs, prefer=sample.index)
        if found is None:
            contig_rows.append({"sample_contig": sample.index, "status": "UNMATCHED"})
            continue
        mock, strand, blocks = found
        columns, events, to_sample = alignment_columns(blocks, strand, len(sample.seq))
        same = sum(mock.seq[m] == (sample.seq[q] if strand == "+" else COMPLEMENT[sample.seq[q]])
                   for m, q in columns)
        identity = same / len(columns) if columns else 0.0
        coverage = len(columns) / len(sample.seq)
        status = "MATCHED" if identity >= min_identity and coverage >= min_coverage else "UNMATCHED"
        contig_rows.append({
            "sample_contig": sample.index, "mock_contig": mock.index, "strand": strand,
            "sample_length": len(sample.seq), "mock_length": len(mock.seq),
            "aligned_columns": len(columns), "consensus_identity_pct": round(100 * identity, 3),
            "sample_covered_pct": round(100 * coverage, 1), "status": status})
        if status != "MATCHED":
            continue
        for m, q in columns:
            s_base = sample.seq[q] if strand == "+" else COMPLEMENT[sample.seq[q]]
            if s_base != mock.seq[m]:
                diff_rows.append({"sample_contig": sample.index, "mock_contig": mock.index,
                                  "type": "SUBSTITUTION", "mock_position": m + 1, "sample_position": q + 1,
                                  "mock_base": mock.seq[m], "sample_base": s_base, "length": 1})
        for kind, m, length, q in events:
            diff_rows.append({"sample_contig": sample.index, "mock_contig": mock.index, "type": kind,
                              "mock_position": m + 1, "sample_position": to_sample(q) + 1, "length": length})
        tested = []
        for m, q in columns:
            s = sample.counts.get(q)
            k = mock.counts.get(m)
            if s is None or k is None:
                continue
            if strand == "-":
                s = {COMPLEMENT[b]: n for b, n in s.items()}
            s_depth, k_depth = sum(s.values()), sum(k.values())
            ref = max(BASES, key=lambda b: k[b])
            s_alt, k_alt = s_depth - s[ref], k_depth - k[ref]
            row = {"sample_contig": sample.index, "mock_contig": mock.index,
                   "mock_position": m + 1, "sample_position": q + 1, "mock_major_base": ref,
                   "sample_depth": s_depth, "mock_depth": k_depth,
                   "sample_alt_fraction": round(s_alt / s_depth, 5) if s_depth else None,
                   "mock_alt_fraction": round(k_alt / k_depth, 5) if k_depth else None,
                   "sample_counts_ACGT": "/".join(str(s[b]) for b in BASES),
                   "mock_counts_ACGT": "/".join(str(k[b]) for b in BASES),
                   "delta_alt_fraction": None, "p_value": None, "q_value": None, "flag": "LOW_DEPTH"}
            if min(s_depth, k_depth) >= min_depth:
                row["delta_alt_fraction"] = round(s_alt / s_depth - k_alt / k_depth, 5)
                row["p_value"] = fisher_two_sided(s_alt, s_depth - s_alt, k_alt, k_depth - k_alt)
                row["flag"] = ""
                tested.append(row)
            allele_rows.append(row)
        for row, q in zip(tested, benjamini_hochberg([r["p_value"] for r in tested])):
            row["q_value"] = q
            if q < q_cutoff and abs(row["delta_alt_fraction"]) >= min_delta:
                row["flag"] = "DIFFERS_FROM_MOCK"
    return contig_rows, diff_rows, allele_rows


def write_outputs(out, sample_name, mock_name, sample_contigs, mock_contigs, tables, params):
    pass
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    contig_rows, diff_rows, allele_rows = tables
    for row in allele_rows:
        for key in ("p_value", "q_value"):
            if row[key] is not None:
                row[key] = f"{row[key]:.3g}"
    write_csv(out / "contig_map.csv", contig_rows)
    write_csv(out / "consensus_differences.csv", diff_rows,
              ["sample_contig", "mock_contig", "type", "mock_position", "sample_position",
               "mock_base", "sample_base", "length"])
    write_csv(out / "allele_comparison.csv", allele_rows)
    flagged = [r for r in allele_rows if r["flag"] == "DIFFERS_FROM_MOCK"]
    mixed = lambda contigs: sum(1 for c in contigs.values() for p, n in c.counts.items()  # noqa: E731
                                if sum(n.values()) and sorted(n.values())[-2] / sum(n.values()) >= 0.2)
    summary = [{"sample": sample_name, "mock": mock_name,
                "sample_contigs": len(sample_contigs), "mock_contigs": len(mock_contigs),
                "contigs_matched": sum(r.get("status") == "MATCHED" for r in contig_rows),
                "contigs_unmatched": sum(r.get("status") == "UNMATCHED" for r in contig_rows),
                "consensus_substitutions": sum(r["type"] == "SUBSTITUTION" for r in diff_rows),
                "consensus_deletions_in_sample": sum(r["type"] == "DELETION_IN_SAMPLE" for r in diff_rows),
                "consensus_insertions_in_sample": sum(r["type"] == "INSERTION_IN_SAMPLE" for r in diff_rows),
                "positions_tested": sum(r["p_value"] is not None for r in allele_rows),
                "positions_low_depth": sum(r["flag"] == "LOW_DEPTH" for r in allele_rows),
                "positions_differing_from_mock": len(flagged),
                "sample_positions_with_minor_allele_ge_20pct": mixed(sample_contigs),
                "mock_positions_with_minor_allele_ge_20pct": mixed(mock_contigs),
                **{f"param_{k}": v for k, v in params.items()}}]
    write_csv(out / "fastngs_summary.csv", summary)
    return summary[0]

# ==================== cli ====================
import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

pass
pass
pass


def load_samples(path):
    path = Path(path)
    with open(path, newline="", encoding="utf-8-sig") as handle:
        rows = [dict(r) for r in csv.DictReader(handle)]
    if not rows or not {"sample_id", "r1_file", "r2_file"} <= set(rows[0]):
        raise ValueError("sample sheet needs columns sample_id, r1_file, r2_file and at least one row")
    seen = set()
    for row in rows:
        sid = row["sample_id"]
        if not re.fullmatch(r"[A-Za-z0-9._-]+", sid or "") or sid in seen:
            raise ValueError(f"invalid or duplicate sample_id: {sid!r}")
        seen.add(sid)
        for key in ("r1_file", "r2_file"):
            row[key] = str(path.parent / row[key])
            if not Path(row[key]).is_file():
                raise ValueError(f"{sid}: file not found: {row[key]}")
    return rows


def run(cfg, samples, out, max_pairs=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    aligner = Aligner(cfg.reference, cfg.analysis)
    qc, reads, spectrum, dels, ins, haps, frames, comparison, editing = ([] for _ in range(9))
    for s in samples:
        result = analyze.analyse_sample(
            s["sample_id"], s["r1_file"], s["r2_file"], cfg, aligner, max_pairs=max_pairs,
            progress=lambda msg: print(msg, flush=True))
        hap = analyze.haplotype_rows(result, cfg)
        qc.append(result["qc"])
        editing.append(analyze.editing_summary_row(result, cfg, s))
        reads += result["reads"]
        haps += hap
        spectrum += analyze.spectrum_rows(result, cfg)
        dels += analyze.size_rows(result, cfg, "DEL")
        ins += analyze.size_rows(result, cfg, "INS")
        comparison.append(analyze.comparison_row(result, cfg, hap))
        by_status = Counter()
        for h in hap:
            by_status[h["Frame_Status"]] += h["Read_Pair_Count"]
        total = result["informative"]
        frames += [{"Sample": s["sample_id"], "Frame_Status": k, "Read_Pair_Count": v,
                    "Frequency_Percent": analyze.pct(v, total), "Denominator_Informative_Pairs": total}
                   for k, v in sorted(by_status.items())]
        print(f"{s['sample_id']}: {result['qc']['total_read_pairs']} pairs, {total} informative, "
              f"Edited {editing[-1]['Edited_percent']}%, QC_Status {editing[-1]['QC_Status']}")
    tables = {
        "editing_summary": (editing, None), "sample_qc": (qc, None), "read_classification": (reads, None),
        "indel_spectrum": (spectrum, report.SPECTRUM), "deletion_distribution": (dels, report.SIZES),
        "insertion_distribution": (ins, report.SIZES), "haplotype_summary": (haps, report.HAPLOTYPES),
        "frameshift_summary": (frames, report.FRAMES), "sample_comparison": (comparison, None),
    }
    for s, row in zip(samples, comparison):
        row["nominal_variant_pct"] = s.get("nominal_variant_pct") or ""
    fits = []
    for measured in ("exact_target_pct_among_wt_plus_target", "exact_target_pct_among_informative"):
        data = dilution.points(comparison, "nominal_variant_pct", measured)
        if len(data) >= 3 and len({x for x, _ in data}) >= 2:
            fits.append({"measured_column": measured, **dilution.fit(data)})
    if fits:
        tables["dilution_analysis"] = (fits, None)
    for stem, (rows, columns) in tables.items():
        report.write_csv(out / f"{stem}.csv", rows, columns)
    # Per-read rows stay in CSV only: they can exceed Excel's row limit.
    if not report.write_excel(out / "analysis_summary.xlsx",
                              {k: v for k, v in tables.items() if k != "read_classification"}):
        print("note: openpyxl is not installed, so analysis_summary.xlsx was not written (CSV files are complete)")
    report.write_run_info(out, cfg, samples)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="cas12f", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    v = sub.add_parser("validate", help="check a config")
    v.add_argument("config")
    r = sub.add_parser("run", help="analyse samples")
    r.add_argument("config")
    r.add_argument("--samples", help="CSV with sample_id,r1_file,r2_file plus any metadata")
    r.add_argument("--r1")
    r.add_argument("--r2")
    r.add_argument("--sample-id", default="sample")
    r.add_argument("-o", "--output", required=True)
    r.add_argument("--max-pairs", type=int, help="analyse only the first N read pairs of each sample")
    d = sub.add_parser("dilution", help="regression of measured on nominal percentages")
    d.add_argument("table", help="CSV with one row per sample")
    d.add_argument("--nominal-column", default="nominal_variant_pct")
    d.add_argument("--measured-column", required=True)
    f = sub.add_parser("fastngs-compare", help="compare FastNGS result files of a sample with a mock")
    f.add_argument("--sample", required=True, help="folder (or one file) of the sample's results")
    f.add_argument("--mock", required=True, help="folder (or one file) of the mock's results")
    f.add_argument("--sample-prefix")
    f.add_argument("--mock-prefix")
    f.add_argument("-o", "--output", required=True)
    f.add_argument("--min-depth", type=int, default=100)
    f.add_argument("--min-delta", type=float, default=0.02, help="minimum change in non-major fraction")
    f.add_argument("--q-cutoff", type=float, default=0.01, help="Benjamini-Hochberg q-value limit")
    args = parser.parse_args(argv)
    try:
        if args.command == "fastngs-compare":
            s_name, s_contigs = fastngs.load_set(args.sample, args.sample_prefix)
            m_name, m_contigs = fastngs.load_set(args.mock, args.mock_prefix)
            params = {"min_depth": args.min_depth, "min_delta": args.min_delta, "q_cutoff": args.q_cutoff}
            tables = fastngs.compare(s_contigs, m_contigs, **params)
            summary = fastngs.write_outputs(args.output, s_name, m_name, s_contigs, m_contigs, tables, params)
            for key, value in summary.items():
                if not key.startswith("param_"):
                    print(f"{key}: {value}")
            return 0
        if args.command == "dilution":
            with open(args.table, newline="", encoding="utf-8-sig") as handle:
                data = dilution.points(list(csv.DictReader(handle)), args.nominal_column, args.measured_column)
            for key, value in dilution.fit(data).items():
                print(f"{key}: {value:.6g}")
            return 0
        cfg = load_config(args.config)
        for warning in cfg.warnings:
            print(f"WARNING: {warning}", file=sys.stderr)
        if args.command == "validate":
            print(f"OK: {cfg.gene}, {len(cfg.reference)} bp, guide on {cfg.guide_strand} strand, "
                  f"window {cfg.window[0] + 1}-{cfg.window[1]} (1-based)")
            return 0
        if args.samples and not (args.r1 or args.r2):
            samples = load_samples(args.samples)
        elif args.r1 and args.r2 and not args.samples:
            samples = [{"sample_id": args.sample_id, "r1_file": args.r1, "r2_file": args.r2}]
        else:
            parser.error("give either --samples, or both --r1 and --r2")
        run(cfg, samples, args.output, args.max_pairs)
        return 0
    except (ValueError, OSError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2




class _Namespace:
    """Lets the CLI code keep writing analyze.x / report.x in a single file."""

    def __getattr__(self, item):
        return globals()[item]


analyze, report, dilution, fastngs = (_Namespace(), _Namespace(), _Namespace(), _Namespace())

if __name__ == "__main__":
    sys.exit(main())
