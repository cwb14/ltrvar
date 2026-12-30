#!/usr/bin/env python3
"""ltrvar: call every SNP and indel in the LTRs of LTR retrotransposon copies
and say when each one arose.

The two LTRs of a copy are identical when it inserts, and its relatives show
what the sequence looked like before. So for each copy, compared with its
closest relatives (a comparison group):

  inherited   in both LTRs, and in both LTRs of another copy: older than the copy
  private     in both LTRs, and in both LTRs of no other copy: arose in the
              copying cycle that made this copy, or in an ancestor with no
              other sampled descendant
  post        in one LTR only: arose after insertion
  ambiguous   cannot be timed

`note` qualifies a call:
  recurrent    (private, post) the change is in one LTR of more copies than
               chance predicts from the group's own rate for that kind of
               change: a site that mutates often (a hotspot), or more rarely a
               change passed between copies. Only very hot sites can be
               recognized in groups of fewer than about 200 copies
  maybe_backward (post) the new state is in both LTRs of at least 5% of the
               relatives, so the copy may have inserted with it and changed
               back in the other LTR: the true change is then new>old, in the
               other LTR
  nested       (post) the change sits on top of an inherited variant; old and
               new are the copy's own states, not the consensus
  overwritten  (inherited) now in one LTR only, because the other changed again
  tied         (inherited) at least half of the copies have the change, so which
               state is the old one is not known
  distant      (inherited) in a group of more than 20 copies, none of the copy's
               19 nearest relatives has the change in both LTRs: a repeated
               mutation (as at a hotspot), or descent through a rare or
               recombinant lineage
  unpolarized  (post) the LTRs differ and both differ from the consensus, with
               no relative to say which is old; `old` is the 5' LTR's state
  outside      (post) in an end of the LTR that reaches beyond the consensus,
               so no relative to compare with; `old` is the 5' LTR's state
  unpaired     (ambiguous) the other LTR does not reach the site
  few_relatives (ambiguous) fewer than two relatives reach the site

How: the two LTRs of a copy are first aligned to each other, so that what
differs between them is fixed before any relative is consulted. The longer LTR
is then aligned to the consensus of its group. Each LTR-to-LTR difference is
compared with the consensus inside a window bounded by bases on which both LTRs
and the consensus agree, wide enough to hold every placement of an indel in a
repeat. An indel is named at its leftmost placement on the consensus, and
located in the record where that LTR has it. The old state is the one most
copies of the group have.

Inputs are what Kmer2LTR writes: the element FASTA, its table of LTR
coordinates, and one or more of its family tables (tightest first). A copy is
compared with the tightest group that holds at least MIN_UNIT copies.

Known limits: two identical mutations, one in each LTR, read as `private`
(expected to grow with the square of a copy's age); a `private` change lost
again from one LTR reads as `post` in the other; in a large group a `private`
change at a mutation hotspot is usually seen in another copy too and so reads
as `inherited`, which strips hotspots from `private`. A planted excess read
true in groups of 3, 7 and 20 copies and was halved at 60, so `spectrum.tsv`
and `summary.tsv` keep groups of up to 20 copies apart from larger ones, and
in the larger ones the note `distant` marks the `inherited` calls that may be
such changes. In a small group the majority state can be the new one: the
copy that kept the old state then shows a `private` change read backward.

Coordinates in every table are 1-based; `variants.bed` is BED (0-based start,
end not included), sorted by chromosome (in the order of the genome) and start.
"""
from __future__ import annotations

import argparse
import bisect
import collections
import gzip
import math
import os
import re
import sys
import tempfile
import time
import multiprocessing

import numpy as np
import parasail

# --------------------------------------------------------------------------- #
# Fixed constants, each with its reason.
# --------------------------------------------------------------------------- #
MIN_UNIT = 3          # copies in a comparison group: two relatives are the fewest that can outvote a copy's own state
CONS_SAMPLE = 100     # copies whose LTRs vote on a group's consensus; a majority vote is stable well below 200 sequences
CONS_ROUNDS = 4       # realign-and-revote rounds; the consensus normally stops changing after two
MATCH, MISMATCH = 2, -4      # log-odds in bits for sequences a few percent apart
GAP_OPEN, GAP_EXTEND = 10, 1  # bits; opening an indel is rare, extending one is cheap (Kmer2LTR's static scheme)
BACKWARD_SHARE = 0.05  # relatives with the new state in both LTRs. With equal rates both ways this share is the chance
#                        that the copy inserted with that state, and 5% is the usual level of doubt
SMALL_GROUP = 20      # largest group in which a planted hotspot excess still read true (3, 7, 20 copies; halved at 60)
RECURRENT_LEVEL = 0.05  # chance, over all changes possible in a group's consensus, of calling a site recurrent that is not
NEAR = SMALL_GROUP - 1  # nearest relatives asked whether a change is shared by descent: with the copy, a group of that size
SIZE_CLASSES = (f"{MIN_UNIT}-{SMALL_GROUP}", f"{SMALL_GROUP + 1}+")
CHANGES = [(f"C>{b}", site) for b in "TAG" for site in ("CG", "CHG", "CHH")] + [(f"T>{b}", ".") for b in "CAG"]
BED_HEADER = 'track name=ltrvar description="LTR changes by timing" itemRgb=On\n'
BED_COLOR = {"inherited": "156,203,232", "private": "0,114,178", "post": "213,94,0", "ambiguous": "150,150,150"}

_BASES = "ACGT"
_IDX = {b: i for i, b in enumerate(_BASES)}
_RC = str.maketrans("ACGTN", "TGCAN")
_CLEAN = str.maketrans("acgtnACGTN", "ACGTNACGTN")
_NOT_BASE = re.compile(r"[^ACGTN]")
_CIGAR = re.compile(r"(\d+)([=XID])")


def _matrix():
    m = parasail.matrix_create("ACGTN", MATCH, MISMATCH)
    for i in range(5):
        m[4, i] = 0
        m[i, 4] = 0
    return m


MATRIX = _matrix()


def revcomp(seq: str) -> str:
    return seq.translate(_RC)[::-1]


def clean(seq: str) -> str:
    """Upper case; every symbol that is not A, C, G or T becomes N."""
    return _NOT_BASE.sub("N", seq.translate(_CLEAN))


# --------------------------------------------------------------------------- #
# Alignment.
# --------------------------------------------------------------------------- #
class Aln:
    """Aligned part of a query on a reference: half-open, 0-based intervals."""
    __slots__ = ("rs", "re", "qs", "qe", "ops", "score")

    def __init__(self, rs, re_, qs, qe, ops, score=0):
        self.rs, self.re, self.qs, self.qe, self.ops, self.score = rs, re_, qs, qe, ops, score


def _run(name, query, ref):
    res = getattr(parasail, name + "_16")(query, ref, GAP_OPEN, GAP_EXTEND, MATRIX)
    if res.saturated:
        res = getattr(parasail, name + "_32")(query, ref, GAP_OPEN, GAP_EXTEND, MATRIX)
    return res


def _ops(res):
    text = res.cigar.decode
    if isinstance(text, bytes):
        text = text.decode()
    return [(int(n), op) for n, op in _CIGAR.findall(text)]


def score_only(query: str, ref: str) -> int:
    return _run("sg_scan", query, ref).score


def _trimmed(res):
    """An alignment without the gaps at its two ends."""
    if res.score <= 0:
        return None
    ops = _ops(res)
    qs, rs = res.cigar.beg_query, res.cigar.beg_ref
    first = 0
    while first < len(ops) and ops[first][1] in "ID":
        n, op = ops[first]
        if op == "I":
            qs += n
        else:
            rs += n
        first += 1
    last = len(ops)
    while last > first and ops[last - 1][1] in "ID":
        last -= 1
    ops = ops[first:last]
    if not ops:
        return None
    qe = qs + sum(n for n, op in ops if op != "D")
    re_ = rs + sum(n for n, op in ops if op != "I")
    return Aln(rs, re_, qs, qe, ops, res.score)


def align(query: str, ref: str) -> Aln | None:
    """Best overlap of two sequences (ends free on both), or None."""
    if not query or not ref:
        return None
    return _trimmed(_run("sg_trace_scan", query, ref))


def align_local(query: str, ref: str) -> Aln | None:
    """Best local alignment: the part of the query that resembles the reference."""
    if not query or not ref:
        return None
    return _trimmed(_run("sw_trace_scan", query, ref))


def align_global(query: str, ref: str) -> Aln:
    """End-to-end alignment of two short pieces."""
    if len(query) == len(ref) and sum(a != b for a, b in zip(query, ref)) <= 1:
        ops, start = [], 0                         # at most one mismatch: no gap can do better
        for i, (a, b) in enumerate(zip(query, ref)):
            if a != b:
                ops += [(i - start, "=")] * (i > start) + [(1, "X")]
                start = i + 1
        ops += [(len(ref) - start, "=")] * (len(ref) > start)
        return Aln(0, len(ref), 0, len(query), ops)
    return Aln(0, len(ref), 0, len(query), _ops(_run("nw_trace_scan", query, ref)))


def raw_events(aln: Aln, query: str, ref: str):
    """Differences of an aligned query from the reference, placed as aligned.

    Returns (variants, masked). A variant is (pos, ref_seq, alt_seq, qpos):
    pos is a 0-based reference index; a deletion removes ref[pos:pos+len(ref_seq)],
    an insertion sits before ref[pos]; qpos is the query index of the variant's
    first base (for a deletion, of the base after the gap). `masked` lists the
    reference positions where either sequence has an N.
    """
    out, masked = [], []
    r, q = aln.rs, aln.qs
    for n, op in aln.ops:
        if op == "=":
            r += n
            q += n
        elif op == "X":
            for k in range(n):
                b = query[q + k]
                if b == "N" or ref[r + k] == "N":
                    masked.append(r + k)
                else:
                    out.append((r + k, ref[r + k], b, q + k))
            r += n
            q += n
        elif op == "D":
            out.append((r, ref[r:r + n], "", q))
            r += n
        else:
            if "N" in query[q:q + n]:
                masked.append(min(r, len(ref) - 1))
            else:
                out.append((r, "", query[q:q + n], q))
            q += n
    return out, masked


def normalize(ref: str, p: int, rseq: str, aseq: str, q: int = 0, query: str | None = None):
    """Slide an indel as far left as the reference allows, so that the same
    indel has one name however it was aligned. Returns (pos, ref_seq, alt_seq, qpos).

    qpos moves as far as pos does. Where the query has another difference in
    the stretch slid over, it does not have the indel at that place: given
    `query`, qpos is the leftmost place where the query does have it (for an
    insertion, one that holds the bases as named if there is one)."""
    p0, q0 = p, q
    if rseq and not aseq:
        n = len(rseq)
        while p > 0 and ref[p - 1] == ref[p + n - 1]:
            p -= 1
        rseq = ref[p:p + n]
    elif aseq and not rseq:
        n = len(aseq)
        while p > 0 and ref[p - 1] == aseq[-1]:
            aseq = aseq[-1] + aseq[:-1]
            p -= 1
    else:
        return p, rseq, aseq, q
    steps = p0 - p
    if query is None or not steps:
        return p, rseq, aseq, q0 - steps
    left = 0                                           # how far the query itself lets the indel slide
    if rseq:                                           # a gap keeps a base of the query below it
        while left < steps and q0 - left > 1 and query[q0 - left - 1] == ref[p0 + n - left - 1]:
            left += 1
        return p, rseq, aseq, q0 - left
    while left < steps and q0 - left > 0 and query[q0 - left - 1] == query[q0 + n - left - 1]:
        left += 1
    right = 0
    if left < steps:                                   # the named bases may then lie to the right of where it was aligned
        room = homology(ref, p, rseq, aseq) - steps
        while right < room and q0 + n + right < len(query) and query[q0 + right] == query[q0 + n + right]:
            right += 1
    q = next((q0 + k for k in range(-left, right + 1) if query[q0 + k:q0 + k + n] == aseq), q0 - left)
    return p, rseq, aseq, q


def events(aln: Aln, query: str, ref: str):
    """`raw_events` with every indel slid to its leftmost place."""
    var, masked = raw_events(aln, query, ref)
    return [normalize(ref, *v, query) for v in var], masked


def homology(ref: str, pos: int, ref_seq: str, alt_seq: str) -> int:
    """How many positions a left-placed indel can slide to the right.

    For a deletion this is the microhomology at its two ends; a value at least
    the indel's length means a whole unit of a tandem repeat was lost or gained.
    """
    shift = 0
    if ref_seq:
        n, p = len(ref_seq), pos
        while p + n < len(ref) and ref[p] == ref[p + n]:
            p += 1
            shift += 1
    else:
        s, p = alt_seq, pos
        while p < len(ref) and ref[p] == s[0]:
            s = s[1:] + s[0]
            p += 1
            shift += 1
    return shift


def snp_class(context: str, old: str, new: str) -> tuple[str, str]:
    """A SNP named on the pyrimidine strand (C>T also stands for G>A), and for a
    C its plant methylation context: CG, CHG or CHH, NA where a neighbour is
    unknown. `context` is the five bases around the SNP, old state in the middle."""
    if old in "AG":
        context, old, new = revcomp(context), old.translate(_RC), new.translate(_RC)
    if old != "C":
        return f"{old}>{new}", "."
    a, b = context[3], context[4]
    return f"C>{new}", "CG" if a == "G" else "NA" if "N" in (a, b) else "CHG" if b == "G" else "CHH"


def site_counts(seq: str) -> collections.Counter:
    """Positions of each kind on the two strands of a sequence: C by methylation
    context (CG, CHG, CHH) and T ('.'). A C whose context is not known is left out."""
    out = collections.Counter()
    for s in (seq, revcomp(seq)):
        padded = s + "NN"
        for i, base in enumerate(s):
            if base == "T":
                out["."] += 1
            elif base == "C":
                a, b = padded[i + 1], padded[i + 2]
                if a == "G":
                    out["CG"] += 1
                elif "N" not in (a, b):
                    out["CHG" if b == "G" else "CHH"] += 1
    return out


def double_hits(counts: dict, sites: dict) -> dict:
    """SNPs expected in both LTRs because the same change hit each LTR on its own.

    counts: {(change, site): one-LTR changes of a copy}; sites: {site: such
    positions per LTR}. n changes at S sites per LTR are n/2S per LTR site, so
    S * (n/2S)^2 = n^2/4S sites are hit in both. Sites of a kind are taken to
    mutate at one rate, so with hotspots the true number is higher."""
    return {k: n * n / (4 * sites[k[1]]) for k, n in counts.items() if sites.get(k[1], 0) > 0}


def runs(aln: Aln, exact: bool):
    """Gap-free runs of an alignment as (ref start, query start, length);
    with `exact`, runs of identical bases only."""
    out = []
    r, q = aln.rs, aln.qs
    for n, op in aln.ops:
        if op == "=" or (op == "X" and not exact):
            if out and out[-1][0] + out[-1][2] == r and out[-1][1] + out[-1][2] == q:
                out[-1] = (out[-1][0], out[-1][1], out[-1][2] + n)
            else:
                out.append((r, q, n))
        if op != "I":
            r += n
        if op != "D":
            q += n
    return out


def intersect(a, b):
    """Overlaps of two sorted lists of (start, other start, length), on `start`.
    Returns (start, a's other start, b's other start, length)."""
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][0] + a[i][2], b[j][0] + b[j][2])
        if s < e:
            out.append((s, a[i][1] + s - a[i][0], b[j][1] + s - b[j][0], e - s))
        if a[i][0] + a[i][2] < b[j][0] + b[j][2]:
            i += 1
        else:
            j += 1
    return out


# --------------------------------------------------------------------------- #
# Consensus of a comparison group.
# --------------------------------------------------------------------------- #
def polish(ref: str, seqs: list[str]) -> str:
    """One round: align every sequence to `ref` and take the majority state."""
    L, n = len(ref), len(seqs)
    cov = np.zeros(L + 1, dtype=np.int64)
    dele = np.zeros(L + 1, dtype=np.int64)
    gone = np.zeros(L + 1, dtype=np.int64)        # masked or substituted: not the reference base
    sub = np.zeros((L, 4), dtype=np.int64)
    ins: dict[int, collections.Counter] = collections.defaultdict(collections.Counter)
    left, right = [], []
    for s in seqs:
        a = align(s, ref)
        if a is None:
            continue
        cov[a.rs] += 1
        cov[a.re] -= 1
        var, masked = events(a, s, ref)
        for p in masked:
            gone[p] += 1
        for p, rseq, aseq, _ in var:
            if rseq and aseq:
                sub[p, _IDX[aseq]] += 1
                gone[p] += 1
            elif rseq:
                dele[p] += 1
                dele[p + len(rseq)] -= 1
            else:
                ins[p][aseq] += 1
        if a.rs == 0 and a.qs:
            left.append(s[:a.qs])
        if a.re == L and a.qe < len(s):
            right.append(s[a.qe:])
    cov, dele = np.cumsum(cov)[:L], np.cumsum(dele)[:L]
    half = n / 2.0
    out = []
    if len(left) > half:                               # most copies start before the reference does
        k = sorted(map(len, left))[len(left) // 2]
        out.append(collections.Counter(x[-k:] for x in left if len(x) >= k).most_common(1)[0][0])
    for j in range(L):
        if cov[j] <= half:                             # most copies do not reach this position
            continue
        if j in ins:
            seq, _ = ins[j].most_common(1)[0]
            if sum(ins[j].values()) > cov[j] / 2.0:
                out.append(seq)
        if dele[j] > cov[j] / 2.0:
            continue
        counts = sub[j].copy()
        if ref[j] in _IDX:
            counts[_IDX[ref[j]]] += cov[j] - dele[j] - gone[j]
        tied = counts.sum() == 0 or ref[j] in _IDX and counts[_IDX[ref[j]]] == counts.max()
        out.append(ref[j] if tied else _BASES[int(np.argmax(counts))])    # a tie keeps the base already there
    if len(right) > half:
        k = sorted(map(len, right))[len(right) // 2]
        out.append(collections.Counter(x[:k] for x in right if len(x) >= k).most_common(1)[0][0])
    return "".join(out)


def build_consensus(pairs: list[tuple[str, str]]) -> str:
    """Consensus LTR of a group from the (first LTR, second LTR) pairs of its copies.

    Copies may sit on either strand, so each is first turned to match a seed,
    the copy whose first LTR has the median length.
    """
    order = sorted(range(len(pairs)), key=lambda i: (len(pairs[i][0]), i))
    seed = pairs[order[len(order) // 2]][0]
    seqs = []
    for a, b in pairs:
        if score_only(revcomp(a), seed) > score_only(a, seed):
            a, b = revcomp(b), revcomp(a)
        seqs.extend((a, b))
    ref = seed
    for _ in range(CONS_ROUNDS):
        new = polish(ref, seqs)
        if new == ref or not new:
            break
        ref = new
    return ref


# --------------------------------------------------------------------------- #
# One copy: its two LTRs against each other, and against the consensus.
# --------------------------------------------------------------------------- #
def _kind(rseq: str, aseq: str) -> str:
    return "snp" if rseq and aseq else ("del" if rseq else "ins")


def _extent(key, cons: str) -> tuple[int, int]:
    """Consensus interval a variant can occupy, wherever its indel is placed."""
    p, rseq, aseq = key
    if rseq and aseq:
        return p, p + 1
    return p, p + len(rseq) + homology(cons, p, rseq, aseq)


def same_site(keys5, keys3, cons: str) -> bool:
    """Do variants of the two LTRs sit on one site?

    They may then be one event aligned two ways, or a change on top of an
    older one. Two SNPs share a site at the same position; an indel shares one
    with whatever it overlaps or touches."""
    for k in keys5:
        s, e = _extent(k, cons)
        snp = bool(k[1] and k[2])
        for k2 in keys3:
            s2, e2 = _extent(k2, cons)
            if (s == s2) if (snp and k2[1] and k2[2]) else (s2 <= e and s <= e2):
                return True
    return False


class Window:
    """A stretch where the two LTRs differ, between two bases that both LTRs
    and the consensus share. Indices are those of the first shared base."""
    __slots__ = ("u", "d", "c", "seq5", "seq3", "common", "only5", "only3")


class Copy:
    """The two LTRs of one copy, in the orientation of the group's consensus.

    The LTRs are aligned to each other, and the longer one (the main LTR) to
    the consensus; the other follows it wherever the two are identical. So the
    LTRs can only differ where their sequences differ, never because they were
    aligned to the consensus in two ways. Each stretch where they do differ is
    cut out between two bases that both LTRs and the consensus share (a
    Window), wide enough to hold every place its indels could slide to.
    """
    __slots__ = ("seq", "primary", "aln", "shared", "unpaired", "windows", "outside", "paired_sites",
                 "outside_sites", "identity")

    def __init__(self, up: str, down: str, cons: str):
        self.seq = {"5p": up, "3p": down}
        self.primary = "5p" if len(up) >= len(down) else "3p"
        first = self.primary == "5p"
        main, other = (up, down) if first else (down, up)
        self.shared, self.unpaired, self.windows, self.outside = [], [], [], []
        self.paired_sites = self.outside_sites = 0
        self.identity = "NA"
        pair = align(other, main)                      # reference: the main LTR
        self.aln = ca = align_local(main, cons)
        # the main LTR against the consensus: (key, index in the main LTR, first index involved, end)
        named = []
        moved = {}                                     # indels the main LTR does not have at their leftmost place
        if ca is not None:
            self.identity = f"{sum(n for n, op in ca.ops if op == '=') / sum(n for n, _ in ca.ops):.4f}"
            for v in raw_events(ca, main, cons)[0]:
                p, rseq, aseq, q = normalize(cons, *v)
                key = (p, rseq, aseq)
                named.append((q, q + len(aseq) + (1 if rseq and aseq else homology(cons, p, rseq, aseq)), key))
                if p != v[0] and normalize(cons, *v, main)[3] != q:
                    moved[key] = normalize(cons, *v, main)[3]
        if pair is None:
            self.unpaired = [(key, moved.get(key, q)) for q, _, key in named]
            return
        differences = [normalize(main, *v, other) for v in raw_events(pair, other, main)[0]]
        pair_any = runs(pair, False)
        both = intersect(pair_any, sorted((q, r, n) for r, q, n in runs(ca, False))) if ca is not None else []
        self.paired_sites = sum(n for *_, n in both)
        self.outside_sites = sum(n for *_, n in pair_any) - self.paired_sites
        if ca is None:
            self.outside = self._as_5p(differences)
            return
        # bases shared by both LTRs and the consensus: (main index, other index, consensus index, length)
        anchors = intersect(runs(pair, True), sorted((q, r, n) for r, q, n in runs(ca, True)))
        starts = [a[0] for a in anchors]
        ends = [a[0] + a[3] for a in anchors]

        def left(i):                                   # last shared base at or before main index i
            j = bisect.bisect_right(starts, i) - 1
            if j < 0:
                return None
            m, o, c, n = anchors[j]
            k = min(i, m + n - 1) - m
            return m + k, o + k, c + k

        def right(i):                                  # first shared base at or after main index i
            j = bisect.bisect_right(ends, i)
            if j == len(anchors):
                return None
            m, o, c, n = anchors[j]
            k = max(i, m) - m
            return m + k, o + k, c + k

        named.sort()
        lows = [x[0] for x in named]
        reach = max((hi - lo for lo, hi, _ in named), default=0)

        def touching(a, b):                            # consensus differences not clear of the stretch a..b
            i = bisect.bisect_left(lows, a - reach)
            j = bisect.bisect_right(lows, b)
            return [x for x in named[i:j] if x[1] > a]

        spans, lost = [], []
        for v in differences:
            a, b = left(v[0] - 1), right(_extent(v[:3], main)[1])
            if a is None or b is None:
                lost.append(v)
            else:
                spans.append([a, b, [v]])
        changed = True
        while changed:                                 # widen and merge until nothing straddles a boundary
            changed = False
            spans.sort(key=lambda s: s[0])
            merged = []
            for a, b, vs in spans:
                if merged and a[0] < merged[-1][1][0]:
                    merged[-1][1] = max(merged[-1][1], b)
                    merged[-1][2] += vs
                else:
                    merged.append([a, b, vs])
            spans = []
            for a, b, vs in merged:
                inside = touching(a[0], b[0])
                lo = min([x[0] for x in inside] + [a[0] + 1])
                hi = max([x[1] for x in inside] + [b[0]])
                if lo - 1 < a[0] or hi > b[0]:
                    a, b = left(lo - 1), right(hi)
                    changed = True
                    if a is None or b is None:
                        lost += vs
                        continue
                spans.append([a, b, vs])
        self.outside = self._as_5p(sorted(lost))

        taken = set()
        for a, b, _ in spans:
            piece = cons[a[2]:b[2] + 1]
            seq_main, seq_other = main[a[0]:b[0] + 1], other[a[1]:b[1] + 1]
            inside = touching(a[0], b[0])
            taken.update(key for _, _, key in inside)
            if "N" in seq_main or "N" in seq_other:
                continue
            # the main LTR keeps the names its full alignment gave; the other LTR is named within the stretch
            keys_main = {key: moved.get(key, q) for q, _, key in inside}
            var = raw_events(align_global(seq_other, piece), seq_other, piece)[0] if seq_other != piece else []
            keys_other = {k[:3]: k[3] for k in (normalize(cons, p + a[2], r, t, q + a[1], other) for p, r, t, q in var)}
            keys5, keys3 = (keys_main, keys_other) if first else (keys_other, keys_main)
            w = Window()
            w.u, w.d = (a[0], a[1]) if first else (a[1], a[0])
            w.c = a[2]
            w.seq5, w.seq3 = (seq_main, seq_other) if first else (seq_other, seq_main)
            w.common = [(k, keys5[k], keys3[k]) for k in sorted(keys5) if k in keys3]
            w.only5 = [(k, q) for k, q in sorted(keys5.items()) if k not in keys3]
            w.only3 = [(k, q) for k, q in sorted(keys3.items()) if k not in keys5]
            self.windows.append(w)
        # the main LTR's other differences from the consensus are in both LTRs, or beyond the other LTR's reach
        mate_starts = [x[0] for x in pair_any]
        apart = [(v[0], max(_extent(v[:3], main)[1], v[0] + 1)) for v in lost]    # already compared LTR to LTR
        for q, end, key in named:
            if key in taken or any(q < b and a < max(end, q + 1) for a, b in apart):
                continue
            gap = bool(key[1]) and not key[2]          # a deletion: the other LTR must reach a base on each side of it
            if not (pair.rs + gap <= q and q + len(key[2]) <= pair.re - gap):
                self.unpaired.append((key, moved.get(key, q)))
                continue
            q = moved.get(key, q)
            j = bisect.bisect_right(mate_starts, q) - 1
            mate = pair_any[j][1] + q - pair_any[j][0] if j >= 0 and q < pair_any[j][0] + pair_any[j][2] else None
            self.shared.append((key, q, mate) if first else (key, mate, q))

    def _as_5p(self, var):
        """Differences of the other LTR from the main one, restated as 3' LTR against 5' LTR."""
        if self.primary == "5p":
            return var
        return [(q, aseq, rseq, p) for p, rseq, aseq, q in var]


def poisson_tail(k: int, mean: float) -> float:
    """Chance of k or more events where `mean` are expected."""
    if k <= 0:
        return 1.0
    if mean <= 0:
        return 0.0

    def term(i):
        return math.exp(i * math.log(mean) - mean - math.lgamma(i + 1))

    if k > mean:                                       # the terms fall from k upward: add them
        total = t = term(k)
        i = k
        while t > total * 1e-16:
            i += 1
            t *= mean / i
            total += t
        return min(total, 1.0)
    total = t = term(k - 1)                            # they fall from k - 1 downward: one minus the chance of fewer
    i = k - 1
    while i > 0 and t > total * 1e-16:
        t *= i / mean
        i -= 1
        total += t
    return max(1.0 - total, 0.0)


def recurrent_changes(cons: str, single_count, cover) -> set:
    """The changes seen in one LTR of more copies than chance predicts.

    A change in one LTR arose in that copy, so each copy that has it is a
    mutation of its own. Chance is the group's own rate for that kind of change
    (each base change in each methylation context; insertions; deletions) times
    the copies that reach the site. A change is recurrent when as many copies or
    more would be seen with a chance below RECURRENT_LEVEL divided by the changes
    possible in the consensus (five kinds at each position)."""
    L = len(cons)
    reach = collections.Counter()                      # (pyrimidine-strand base, site) -> copies at such positions
    for p in range(L):
        if cons[p] != "N":
            change, site = snp_class(_around(cons, p, cons[p]), cons[p], "ACGT"[cons[p] == "A"])
            reach[(change[0], site)] += int(cover[p])
    reach["ins"] = reach["del"] = int(cover.sum())

    def kind(key):
        p, rseq, aseq = key
        if not (rseq and aseq):
            return _kind(rseq, aseq), None
        change, site = snp_class(_around(cons, p, rseq), rseq, aseq)
        return (change, site), (change[0], site)

    hits = collections.Counter()
    for key, k in single_count.items():
        hits[kind(key)[0]] += k
    level, out = RECURRENT_LEVEL / (5 * L), set()
    for key, k in single_count.items():
        name, base = kind(key)
        copies = reach[name if base is None else base]
        if k >= 2 and copies and (base is None or name[1] != "NA"):
            if poisson_tail(k, hits[name] / copies * int(cover[min(key[0], L - 1)])) < level:
                out.add(key)
    return out


def distant_changes(members, copies, targets, length) -> dict[int, set]:
    """For each target copy (by its index), the both-LTR changes that none of its
    NEAR nearest relatives has in both LTRs: NEAR or more relatives without the
    change come before the nearest relative with it.

    In a large group some other copy nearly always has a hotspot change too, so
    "another copy has it" no longer means descent. Two copies are near when
    their both-LTR changes differ little; the change in question is left out of
    that count, so that sharing it does not by itself make a relative. A
    relative lacks the change only if its LTR reaches the site. Relatives
    exactly as near as the nearest one with the change count half (ties share
    their ranks), so the answer does not depend on the order of the copies."""
    own = [{key for key, *_ in c.shared + c.unpaired} | {key for w in c.windows for key, *_ in w.common} for c in copies]
    carriers = collections.defaultdict(list)
    for i, keys in enumerate(own):
        for key in keys:
            carriers[key].append(i)
    carriers = {key: np.array(v, dtype=np.int64) for key, v in carriers.items()}
    sizes = np.array([len(keys) for keys in own], dtype=np.int64)
    first = np.array([c.aln.rs if c.aln is not None else 0 for c in copies], dtype=np.int64)   # reach on the consensus
    last = np.array([c.aln.re if c.aln is not None else 0 for c in copies], dtype=np.int64)
    n, far = len(members), {}
    has = np.zeros(n, dtype=bool)
    for t, m in enumerate(members):
        asked = [key for key in own[t] if len(carriers[key]) > 1] if m in targets else []
        if not asked:
            continue
        shared = np.bincount(np.concatenate([carriers[key] for key in own[t]]), minlength=n)
        d = len(own[t]) + sizes - 2 * shared           # changes that one of the two copies has and the other lacks
        d[t] = np.iinfo(np.int64).max
        by_distance = np.argsort(d, kind="stable")
        order = d[by_distance]
        out = set()
        for key in asked:
            with_it = carriers[key]
            nearest = d[with_it].min()                 # the carrier most like this copy
            # the change left out, a copy without it is one difference nearer: nearer than that carrier up to
            # `nearest`, exactly as near at `nearest` + 1
            k1, k2 = (int(x) for x in np.searchsorted(order, (nearest, nearest + 1), side="right"))
            of_carriers = d[with_it]
            ahead = (k1 - np.count_nonzero(of_carriers <= nearest)
                     + (k2 - k1 - np.count_nonzero(of_carriers == nearest + 1)) / 2)
            if ahead < NEAR:                           # too few even if all of them reach the site
                continue
            p = min(key[0], length - 1)
            has[with_it] = True
            ahead, lo, step = 0.0, 0, 4 * NEAR
            while ahead < NEAR and lo < k2:            # nearest first, until enough of them reach the site
                hi = min(k2, lo + step)
                part = by_distance[lo:hi]
                lacks = ~has[part] & (first[part] <= p) & (p < last[part])
                nearer = max(0, min(hi, k1) - lo)      # of this stretch; the rest are exactly as near
                ahead += np.count_nonzero(lacks[:nearer]) + np.count_nonzero(lacks[nearer:]) / 2
                lo, step = hi, step * 2
            has[with_it] = False
            if ahead >= NEAR:
                out.add(key)
        if out:
            far[t] = out
    return far


def _record_pos(kind, q, n_alt, start, length, flipped):
    """1-based position in the element record as supplied.

    SNP: the base. Insertion: its lowest-coordinate base. Deletion: the base
    just below the gap."""
    if kind == "snp":
        i = length - 1 - q if flipped else q
    elif kind == "ins":
        i = length - q - n_alt if flipped else q
    else:
        i = length - 1 - q if flipped else q - 1
    return start + i


def _around(seq: str, q: int, old: str) -> str:
    """The five bases around a SNP in the LTR itself, old state in the middle."""
    padded = "NN" + seq[max(q - 2, 0):q] if q < 2 else seq[q - 2:q]
    after = (seq[q + 1:q + 3] + "NN")[:2]
    return f"{padded[-2:]}{old}{after}"


def _genome_span(at, record, place):
    """Genome interval (1-based, inclusive) of a variant in one LTR of a placed record.

    at: (kind, 1-based record position, bases) as `_record_pos` gives it. A SNP
    is its base, an insertion its bases, a deletion the two bases beside the gap.
    Each LTR is counted from its own end of the genome interval, so sequence
    that the record lacks between the LTRs (a nested insertion cut out) does
    not move it."""
    kind, pos, n = at
    _, _, _, second, length = record
    _, start, end, reverse = place
    last = pos if kind == "snp" else pos + 1 if kind == "del" else pos + n - 1
    if pos < second:                                   # in the LTR at the start of the record
        a, b = (end - pos + 1, end - last + 1) if reverse else (start + pos - 1, start + last - 1)
    else:
        a, b = (start + length - pos, start + length - last) if reverse else (end - length + pos, end - length + last)
    return min(a, b), max(a, b)


def call_copy(m, uid, size, copy: Copy, flip, cons, pair_count, single_count, cover, far=(), hot=()):
    """Variant rows of one copy, its BED lines, and its tallies: by timing, by
    (timing, note, type), and of SNPs of known direction by (column, change, site)."""
    record = LTRS[m]
    s5, s3 = record[2], record[3]
    start = {"5p": s3 if flip else s5, "3p": s5 if flip else s3}     # 1-based start of each LTR in the record
    L = len(cons)
    place = PLACED.get(m)
    strand = "+" if place is None or flip == place[3] else "-"       # strand of the genome the bases are written on
    rows, bed, tally, notes, classes = [], [], collections.Counter(), collections.Counter(), collections.Counter()

    def where(name, kind, q, n_alt):
        """(kind, 1-based record position, bases) of a variant in one LTR, or None."""
        if q is None:
            return None
        return kind, _record_pos(kind, q, n_alt, start[name], len(copy.seq[name]), flip), n_alt

    def emit(ltr, cons_pos, kind, old, new, timing, note, n_pair, n_single, covering, context, slide, at5, at3):
        change = site = "."
        if kind == "snp" and note not in ("tied", "unpolarized", "outside"):      # the direction is known
            change, site = snp_class(context, old, new)
            if timing in ("private", "post") and site != "NA":
                classes[("post_maybe_backward" if note == "maybe_backward" else timing, change, site)] += 1
            elif note == "distant" and site != "NA":
                classes[("inherited_distant", change, site)] += 1
        n = max(len(old), len(new))
        rows.append((m, uid, size, ltr, cons_pos, kind, old or "-", new or "-", n, change, site, timing, note,
                     n_pair, n_single, covering, context, slide, at5[1] if at5 else ".", at3[1] if at3 else "."))
        tally[(timing, "snp" if kind == "snp" else "indel",
               {"5p": "5p", "3p": "3p"}.get(ltr, "unpolarized") if timing == "post" else "")] += 1
        notes[(timing, note, kind)] += 1
        if place is not None:
            name = f"{timing}:{f'{old}>{new}' if kind == 'snp' else f'{kind}{n}'}{'' if note == '.' else ':' + note}"
            for at in (at5, at3):
                if at is not None:
                    a, b = _genome_span(at, record, place)
                    bed.append((place[0], a - 1, b, name, 0, strand, a - 1, b, BED_COLOR[timing]))

    def emit_key(key, ltr, timing, note, n_pair, n_single, q5, q3):
        """A variant named against the consensus; q5/q3: where it is in each LTR."""
        p, rseq, aseq = key
        kind = _kind(rseq, aseq)
        covering = int(cover[min(p, L - 1)]) - 1
        if timing in ("private", "post") and covering < MIN_UNIT - 1:
            timing, note = "ambiguous", "few_relatives"
        elif timing == "post" and n_pair and n_pair >= BACKWARD_SHARE * covering:
            note = "maybe_backward"                # common in both LTRs of relatives: the copy may have inserted with it
        elif timing in ("post", "private") and key in hot:
            note = "recurrent"                     # in one LTR of more copies than chance predicts
        elif timing == "inherited" and note == "." and 2 * (n_pair + 1) >= covering + 1:
            note = "tied"                          # as many copies with the change as without
        elif timing == "inherited" and note == "." and key in far:
            note = "distant"                       # no near relative has it: not clearly by descent
        name, q = ("5p", q5) if q5 is not None else ("3p", q3)
        context, slide = (_around(copy.seq[name], q, rseq), ".") if kind == "snp" else (".", homology(cons, p, rseq, aseq))
        emit(ltr, p + 1 if kind != "ins" else p, kind, rseq, aseq, timing, note, n_pair, n_single, covering,
             context, slide, where("5p", kind, q5, len(aseq)), where("3p", kind, q3, len(aseq)))

    def emit_direct(var, old, new, changed, note, cons_pos, covering):
        """Differences found by aligning the two LTRs to each other. `old` and
        `new` are (LTR name, index where the compared piece starts)."""
        for p, rseq, aseq, q in var:
            kind = _kind(rseq, aseq)
            i_old, i_new = old[1] + p, new[1] + q
            context, slide = ((_around(copy.seq[new[0]], i_new, rseq), ".") if kind == "snp"
                              else (".", homology(copy.seq[old[0]], i_old, rseq, aseq)))
            at = {new[0]: where(new[0], kind, i_new, len(aseq))}
            if changed == ".":                     # no telling which is old: give the place in both LTRs
                mirror = {"snp": "snp", "ins": "del", "del": "ins"}[kind]
                at[old[0]] = where(old[0], mirror, i_old, len(rseq))
            emit(changed, cons_pos, kind, rseq, aseq, "post", note, "NA", "NA", covering, context, slide,
                 at.get("5p"), at.get("3p"))

    def both(key, q5, q3, note="."):
        n_pair = pair_count[key] - 1
        emit_key(key, "both", "inherited" if n_pair else "private", note, n_pair, single_count[key], q5, q3)

    for key, q5, q3 in copy.shared:
        both(key, q5, q3)
    for key, q in copy.unpaired:
        q5, q3 = (q, None) if copy.primary == "5p" else (None, q)
        emit_key(key, copy.primary, "ambiguous", "unpaired", pair_count[key] - 1, single_count[key], q5, q3)
    for w in copy.windows:
        for key, q5, q3 in w.common:
            both(key, q5, q3)
        keys5, keys3 = [k for k, _ in w.only5], [k for k, _ in w.only3]
        if not same_site(keys5, keys3, cons):      # each change sits where the other LTR shows the consensus
            for key, q in w.only5:
                emit_key(key, "5p", "post", ".", pair_count[key], single_count[key] - 1, q, None)
            for key, q in w.only3:
                emit_key(key, "3p", "post", ".", pair_count[key], single_count[key] - 1, None, q)
            continue
        # the LTRs differ and both differ from the consensus: the LTR whose state relatives share is the old one
        seen5, seen3 = min(pair_count[k] for k in keys5), min(pair_count[k] for k in keys3)
        if seen5 and not seen3:
            old, new, changed, note = ("5p", w.u, w.seq5), ("3p", w.d, w.seq3), "3p", "nested"
            for key, q in w.only5:
                emit_key(key, "5p", "inherited", "overwritten", pair_count[key], single_count[key] - 1, q, None)
        elif seen3 and not seen5:
            old, new, changed, note = ("3p", w.d, w.seq3), ("5p", w.u, w.seq5), "5p", "nested"
            for key, q in w.only3:
                emit_key(key, "3p", "inherited", "overwritten", pair_count[key], single_count[key] - 1, None, q)
        else:
            old, new, changed, note = ("5p", w.u, w.seq5), ("3p", w.d, w.seq3), ".", "unpolarized"
        var, _ = events(align_global(new[2], old[2]), new[2], old[2])
        emit_direct(var, old, new, changed, note, w.c + 2, int(cover[min(w.c + 1, L - 1)]) - 1)
    # where the LTRs reach beyond the consensus (or do not resemble it) they are compared with each other only
    emit_direct(copy.outside, ("5p", 0), ("3p", 0), ".", "outside", ".", 0)
    # along the consensus; the ends beyond it last, in the order of the record
    rows.sort(key=lambda r: (1, r[-2] if r[-2] != "." else r[-1]) if r[4] == "." else (0, r[4]))
    return rows, bed, tally, notes, classes


def process_unit(task):
    """Align one group, call and time the variants of its target copies."""
    uid, level, members, targets, strands, representative = task
    pairs = [LTRS[m][:2] for m in members]
    step = max(1, len(members) // CONS_SAMPLE)
    cons = build_consensus([pairs[i] for i in range(0, len(members), step)][:CONS_SAMPLE])
    L = len(cons)
    rc_cons = revcomp(cons)
    flips = [score_only(a, rc_cons) > score_only(a, cons) for a, _ in pairs]
    # put the consensus on the coding strand when the annotation says which that is
    votes = [(strands[m] == "+") != flip for m, flip in zip(members, flips) if strands.get(m) in ("+", "-")]
    sense = "unknown"
    if votes:
        agree = sum(votes)
        if agree * 2 < len(votes):
            cons, rc_cons = rc_cons, cons
            flips = [not f for f in flips]
            agree = len(votes) - agree
        sense = f"{agree}/{len(votes)}"

    copies = []
    pair_count: dict[tuple, int] = collections.Counter()    # copies with the change in both LTRs (or in the only LTR there)
    single_count: dict[tuple, int] = collections.Counter()  # copies with it in one LTR while the other LTR lacks it
    cover = np.zeros(L + 1, dtype=np.int64)
    for (a, b), flip in zip(pairs, flips):
        copy = Copy(revcomp(b), revcomp(a), cons) if flip else Copy(a, b, cons)
        copies.append(copy)
        for key, *_ in copy.shared + copy.unpaired:
            pair_count[key] += 1
        for w in copy.windows:
            for key, *_ in w.common:
                pair_count[key] += 1
            for key, _ in w.only5 + w.only3:
                single_count[key] += 1
        if copy.aln is not None:
            cover[copy.aln.rs] += 1
            cover[copy.aln.re] -= 1
    cover = np.cumsum(cover)[:L]

    per_ltr = site_counts(cons)                         # positions of each kind in one LTR
    far = distant_changes(members, copies, targets, L) if len(members) > SMALL_GROUP else {}
    hot = recurrent_changes(cons, single_count, cover)
    stats = {k: collections.Counter() for k in ("notes", "classes", "sites", "double")}
    vrows, erows, brows = [], [], []
    for i, (m, copy, flip) in enumerate(zip(members, copies, flips)):
        if m not in targets:
            continue
        rows, bed, tally, notes, classes = call_copy(m, uid, len(members), copy, flip, cons, pair_count,
                                                     single_count, cover, far.get(i, ()), hot)
        vrows.extend(rows)
        brows.extend(bed)
        sites = {k: v * copy.paired_sites / L for k, v in per_ltr.items()}       # of them, those this copy compares
        after = collections.Counter()                   # one-LTR SNPs by (change, site)
        for (column, change, site), n in classes.items():
            if column.startswith("post"):
                after[(change, site)] += n
        twice = double_hits(after, sites)
        stats["notes"].update(notes)
        stats["classes"].update(classes)
        stats["sites"].update(sites)
        stats["double"].update(twice)
        snps = {t: sum(n for (timing, kind, _), n in tally.items() if timing == t and kind == "snp")
                for t in ("post", "private", "inherited")}
        compared = {"post": copy.paired_sites + copy.outside_sites, "private": copy.paired_sites,
                    "inherited": copy.paired_sites}
        erows.append((m, uid, level, len(members), "-" if flip else "+", copy.paired_sites, copy.outside_sites,
                      copy.identity, *(tally[k] for k in _TALLY),
                      *(f"{snps[t] / compared[t]:.5f}" if compared[t] else "NA" for t in snps),
                      f"{sum(twice.values()):.3f}", "." if m not in PLACED else "+" if flip == PLACED[m][3] else "-"))
    labels = collections.Counter(m.split("#", 1)[1] for m in members if "#" in m)
    label, votes = labels.most_common(1)[0] if labels else (".", 0)
    urow = (uid, level, representative, label, f"{votes}/{sum(labels.values())}" if labels else ".", len(members),
            sum(m in targets for m in members), L, sense)
    text = ["".join("\t".join(map(str, row)) + "\n" for row in rows) for rows in ([urow], erows, vrows, brows)]
    return uid, len(members), text, cons, stats


_TALLY = [(t, k, l) for t, ls in (("inherited", ("",)), ("private", ("",)), ("post", ("5p", "3p", "unpolarized")),
                                  ("ambiguous", ("",))) for l in ls for k in ("snp", "indel")]
_TALLY_NAMES = [f"{t}{'_' + l if l else ''}_{k}" for t, k, l in _TALLY]

VARIANT_COLUMNS = ["element", "group", "group_size", "ltr", "cons_pos", "type", "old", "new", "length", "change", "site",
                   "timing", "note", "pair_carriers", "single_carriers", "other_copies", "context", "slide",
                   "pos_5p", "pos_3p"]
ELEMENT_COLUMNS = ["element", "group", "level", "group_size", "orientation", "paired_sites", "outside_sites",
                   "identity"] + _TALLY_NAMES + ["post_snp_per_site", "private_snp_per_site", "inherited_snp_per_site",
                                                 "double_hits_expected", "genome_strand"]
GROUP_COLUMNS = ["group", "level", "representative", "classification", "classification_votes", "copies",
                 "copies_reported", "consensus_length", "strand_votes"]
SUMMARY_COLUMNS = ["group_size", "timing", "note", "type", "n"]
SPECTRUM_COLUMNS = ["group_size", "change", "site", "sites", "private", "inherited_distant", "double_hits_expected",
                    "post", "post_maybe_backward"]


# --------------------------------------------------------------------------- #
# Input.
# --------------------------------------------------------------------------- #
LTRS: dict[str, tuple[str, str, int, int, int]] = {}   # element -> (first LTR, second LTR, their 1-based starts, record length)
PLACED: dict[str, tuple[str, int, int, bool]] = {}     # element -> (chromosome, start, end (1-based, inclusive), record is the reverse strand)
_LOCUS = re.compile(r"^(.+):(\d+)-(\d+)(?:#.*)?$")


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_coordinates(path) -> dict[str, tuple[int, int, int, int]]:
    """LTR coordinates (1-based, inclusive) of elements with a called LTR pair."""
    out = {}
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        need = ["seq_id", "ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end"]
        missing = [c for c in need if c not in header]
        if missing:
            sys.exit(f"ltrvar: {path} lacks column(s) {', '.join(missing)}; expected a Kmer2LTR table")
        col = [header.index(c) for c in need]
        status = header.index("status") if "status" in header else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if status is not None and f[status] != "pass":
                continue
            try:
                out[f[col[0]]] = tuple(int(f[c]) for c in col[1:])
            except ValueError:
                continue
    if not out:
        sys.exit(f"ltrvar: no element with an LTR pair in {path}")
    return out


def read_ltrs(path, coords) -> dict[str, tuple[str, str, int, int, int]]:
    """Stream the element FASTA and keep only the two LTRs of each element."""
    out = {}

    def keep(name, chunks):
        if name in out:
            sys.exit(f"ltrvar: {name} occurs twice in {path}; element names must be unique")
        if name in coords:
            seq = "".join(chunks)
            a, b, c, d = coords[name]
            if not (1 <= a <= b < c <= d <= len(seq)):
                sys.exit(f"ltrvar: LTR coordinates of {name} do not fit its sequence ({len(seq)} bp)")
            out[name] = (clean(seq[a - 1:b]), clean(seq[c - 1:d]), a, c, len(seq))

    name, chunks = None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    keep(name, chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        keep(name, chunks)
    return out


def read_groups(path) -> dict[str, list[str]]:
    """A two-column table (representative, member) as {representative: members}."""
    groups: dict[str, list[str]] = collections.defaultdict(list)
    with _open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                groups[f[0]].append(f[1])
    return {rep: list(dict.fromkeys(g)) for rep, g in groups.items()}


def fasta_index(path) -> dict[str, tuple[int, int, int, int]]:
    """{sequence: (length, offset of its first base, bases per line, bytes per line)},
    from the .fai beside the FASTA or, without one, by reading the FASTA once."""
    index = {}
    if os.path.exists(path + ".fai"):
        size = os.path.getsize(path)
        with open(path + ".fai") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                try:
                    length, offset, bases, width = (int(x) for x in f[1:5])
                except ValueError:
                    sys.exit(f"ltrvar: {path}.fai is not a FASTA index (name, length, offset, bases and bytes per line)")
                if length and (bases < 1 or offset + (length - 1) // bases * width + (length - 1) % bases + 1 > size):
                    sys.exit(f"ltrvar: {path}.fai does not fit {path} ({f[0]} would run past the end of the file); "
                             "remove it or index the genome again with samtools faidx")
                index[f[0]] = (length, offset, bases, width)
        return index
    name, short, pos = None, False, 0
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if not line[1:].split():
                    sys.exit(f"ltrvar: a sequence without a name in {path}")
                name, short = line[1:].split()[0].decode(), False
                index[name] = [0, pos + len(line), 0, 0]
            elif name is not None:
                n, entry = len(line.rstrip(b"\r\n")), index[name]
                if n and (short or entry[2] and n > entry[2]):
                    sys.exit(f"ltrvar: {name} in {path} has a blank line or lines of different lengths; rewrap it "
                             "(or index it with samtools faidx, which says where)")
                if n and not entry[2]:
                    entry[2], entry[3] = n, len(line)
                short = short or n < entry[2] or len(line) != entry[3]
                entry[0] += n
            pos += len(line)
    return {k: tuple(v) for k, v in index.items()}


def fetch(fh, entry, start: int, end: int) -> str:
    """Bases start..end (0-based, end not included) of an indexed sequence."""
    length, offset, bases, width = entry
    end = min(end, length)
    if start >= end or not bases:
        return ""
    fh.seek(offset + start // bases * width + start % bases)
    lines = end // bases - start // bases + 1
    return fh.read(end - start + lines * (width - bases)).translate(None, b"\r\n")[:end - start].decode()


def place(name: str, record, fh, index):
    """Where a record sits in the genome: (chromosome, start, end, reverse), or None.

    The record's name gives the interval (chrom:start-end, 1-based, inclusive).
    Its two LTRs must be found as written at the two ends of that interval, on
    one strand or the other. The strand is read from the sequence, not from an
    annotation, and the part between the LTRs need not match."""
    m = _LOCUS.match(name)
    if m is None or m.group(1) not in index:
        return None
    chrom, start, end = m.group(1), int(m.group(2)), int(m.group(3))
    if not 1 <= start <= end <= index[chrom][0]:
        return None
    first, second, a, c, length = record
    span = clean(fetch(fh, index[chrom], start - 1, end))

    def fits(g):
        tail = len(g) - (length - c + 1)                # the second LTR, counted from the end
        return tail >= 0 and g[a - 1:a - 1 + len(first)] == first and g[tail:tail + len(second)] == second

    forward, reverse = fits(span), fits(revcomp(span))
    return (chrom, start, end, reverse) if forward != reverse else None


def write_bed(path, texts, index, parts: int = 64):
    """Write BED lines sorted by chromosome (in the order of the genome) and
    start. The lines are first dealt into `parts` stretches of the genome, so
    that only one stretch is in memory at a time."""
    rank, before, total = {}, {}, 0
    for i, (name, entry) in enumerate(index.items()):
        rank[name], before[name] = i, total
        total += entry[0]
    width = total // parts + 1

    def key(line):
        chrom, start, end, _ = line.split("\t", 3)
        return rank[chrom], int(start), int(end)

    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(path))) as tmp, open(path, "w") as out:
        files = [open(os.path.join(tmp, str(i)), "w+") for i in range(parts)]
        for text in texts:
            for line in text.splitlines(keepends=True):
                chrom, start, _ = line.split("\t", 2)
                files[(before[chrom] + int(start)) // width].write(line)
        out.write(BED_HEADER)
        for fh in files:
            fh.seek(0)
            out.writelines(sorted(fh, key=key))
            fh.close()


def read_strands(path) -> dict[str, str]:
    """Two columns: element, strand (+ or -; anything else is unknown)."""
    out = {}
    with _open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2 and f[1] in ("+", "-"):
                out[f[0]] = f[1]
    return out


def plan(tables: list[list[list[str]]], have: set[str]):
    """Give each copy the tightest group with at least MIN_UNIT copies.

    Returns the tasks (group id, level, members, target copies, first member
    listed in the table) and the copies left without a group."""
    tasks, placed = [], set()
    for level, groups in enumerate(tables, start=1):
        groups = [([m for m in g if m in have], g[0]) for g in groups if g]
        groups = sorted((x for x in groups if len(x[0]) >= MIN_UNIT), key=lambda x: (-len(x[0]), x[0][0]))
        for rank, (g, first) in enumerate(groups, start=1):
            targets = frozenset(m for m in g if m not in placed)
            if targets:
                tasks.append((f"L{level}.{rank}", level, g, targets, first))
                placed |= targets
    return tasks, have - placed


# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="ltrvar.py", description="Call SNPs and indels in the LTRs of each LTR retrotransposon copy and say "
        "whether each is inherited, private to the copy (both LTRs) or arose after insertion (one LTR).")
    ap.add_argument("fasta", help="element FASTA given to Kmer2LTR (may be gzipped)")
    ap.add_argument("table", help="Kmer2LTR table with the LTR coordinates of each element")
    ap.add_argument("-c", "--clusters", action="append", required=True, metavar="TSV",
                    help="Kmer2LTR family table (representative, member); repeat from tightest to loosest, "
                    "e.g. the 0.90 table then the 0.75 table")
    ap.add_argument("-o", "--out", required=True, metavar="DIR", help="output directory")
    ap.add_argument("-s", "--strand", metavar="TSV", help="optional: element and its strand (+/-), to put each "
                    "group on the coding strand so that 5p/3p mean the 5' and 3' LTR")
    ap.add_argument("-g", "--genome", metavar="FASTA", help="optional: the genome the elements came from (not "
                    "gzipped), to write the calls as variants.bed. Element names must be chrom:start-end (1-based, "
                    "inclusive), with or without #label after it, as LTR_peel writes them")
    ap.add_argument("-t", "--threads", type=int, default=1, help="worker processes [1]")
    ap.add_argument("-v", "--verbose", action="store_true", help="report each group as it finishes")
    args = ap.parse_args(argv)

    t0 = time.time()
    for path in [args.fasta, args.table, *args.clusters] + [p for p in (args.strand, args.genome) if p]:
        if not os.path.exists(path):
            sys.exit(f"ltrvar: no such file: {path}")
    if args.genome and args.genome.endswith(".gz"):
        sys.exit(f"ltrvar: {args.genome} is gzipped; -g needs a plain FASTA to read parts of it")
    coords = read_coordinates(args.table)
    LTRS.clear()
    LTRS.update(read_ltrs(args.fasta, coords))
    if not LTRS:
        sys.exit("ltrvar: none of the table's elements is in the FASTA")
    PLACED.clear()
    if args.genome:
        index = fasta_index(args.genome)
        with open(args.genome, "rb") as fh:
            for name, record in LTRS.items():
                where = place(name, record, fh, index)
                if where is not None:
                    PLACED[name] = where
        if not PLACED:
            sys.exit(f"ltrvar: no element could be placed on {args.genome}: element names must be chrom:start-end "
                     "(1-based, inclusive; #label may follow) with chrom a sequence of the genome, and both LTRs "
                     "must be in the genome there as written")
        print(f"ltrvar: {len(PLACED)} of {len(LTRS)} elements placed on the genome", file=sys.stderr)
    strands = read_strands(args.strand) if args.strand else {}
    families = [read_groups(p) for p in args.clusters]
    representative = [{g[0]: rep for rep, g in table.items() if g} for table in families]   # by first member
    tasks, alone = plan([list(table.values()) for table in families], set(LTRS))
    print(f"ltrvar: {len(LTRS)} elements with an LTR pair; {len(tasks)} comparison groups; "
          f"{len(alone)} elements without {MIN_UNIT - 1} relatives", file=sys.stderr)
    tasks = [(uid, level, g, targets, {m: strands[m] for m in g if m in strands}, representative[level - 1][key])
             for uid, level, g, targets, key in tasks]
    tasks.sort(key=lambda t: -len(t[2]))

    os.makedirs(args.out, exist_ok=True)
    bed = os.path.join(args.out, "variants.bed")
    if args.genome and os.path.isdir(bed):
        sys.exit(f"ltrvar: {bed} is a directory")
    results = {}
    done = 0
    if args.threads > 1 and len(tasks) > 1:
        with multiprocessing.get_context("fork").Pool(args.threads) as pool:   # workers inherit the LTRs
            it = pool.imap_unordered(process_unit, tasks, chunksize=1)
            for res in it:
                results[res[0]] = res
                done += 1
                if args.verbose:
                    print(f"ltrvar: [{done}/{len(tasks)}] {res[0]} {res[1]} copies "
                          f"({time.time() - t0:.0f} s)", file=sys.stderr)
    else:
        for task in tasks:
            res = process_unit(task)
            results[res[0]] = res
            if args.verbose:
                print(f"ltrvar: {res[0]} {res[1]} copies ({time.time() - t0:.0f} s)", file=sys.stderr)

    order = sorted(results, key=lambda u: tuple(int(x) for x in u[1:].split(".")))
    totals = {size: {k: collections.Counter() for k in ("notes", "classes", "sites", "double")} for size in SIZE_CLASSES}
    with open(os.path.join(args.out, "variants.tsv"), "w") as fv, \
            open(os.path.join(args.out, "elements.tsv"), "w") as fe, \
            open(os.path.join(args.out, "groups.tsv"), "w") as fg, \
            open(os.path.join(args.out, "consensus.fa"), "w") as fc:
        fv.write("\t".join(VARIANT_COLUMNS) + "\n")
        fe.write("\t".join(ELEMENT_COLUMNS) + "\n")
        fg.write("\t".join(GROUP_COLUMNS) + "\n")
        for uid in order:
            _, size, (gtext, etext, vtext, btext), cons, stats = results[uid]
            fg.write(gtext)
            fc.write(f">{uid}\n{cons}\n")
            fe.write(etext)
            fv.write(vtext)
            for k, counts in stats.items():
                totals[SIZE_CLASSES[size > SMALL_GROUP]][k].update(counts)
        for m in sorted(alone):
            fe.write("\t".join([m, "."] + ["NA"] * (len(ELEMENT_COLUMNS) - 3) + ["."]) + "\n")
    if args.genome:
        write_bed(bed, (results[uid][2][3] for uid in order), index)
    elif os.path.isfile(bed):
        with open(bed, "rb") as fh:
            ours = fh.readline() == BED_HEADER.encode()
        if ours:                                        # of an earlier run with -g: it would not match the new tables
            os.remove(bed)
    timings = ("inherited", "private", "post", "ambiguous")
    n_var = collections.Counter()
    with open(os.path.join(args.out, "summary.tsv"), "w") as fh:
        fh.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for size in SIZE_CLASSES:
            notes = totals[size]["notes"]
            for timing, note, kind in sorted(notes, key=lambda k: (timings.index(k[0]), k[1], k[2] != "snp", k[2])):
                fh.write(f"{size}\t{timing}\t{note}\t{kind}\t{notes[(timing, note, kind)]}\n")
                n_var[timing] += notes[(timing, note, kind)]
    with open(os.path.join(args.out, "spectrum.tsv"), "w") as fh:
        fh.write("\t".join(SPECTRUM_COLUMNS) + "\n")
        for size in SIZE_CLASSES:
            t = totals[size]
            for change, site in CHANGES:
                fh.write(f"{size}\t{change}\t{site}\t{round(t['sites'][site])}\t{t['classes'][('private', change, site)]}\t"
                         f"{t['classes'][('inherited_distant', change, site)]}\t"
                         f"{t['double'][(change, site)]:.3f}\t{t['classes'][('post', change, site)]}\t"
                         f"{t['classes'][('post_maybe_backward', change, site)]}\n")
    summary = ", ".join(f"{n_var[k]} {k}" for k in timings)
    print(f"ltrvar: {sum(n_var.values())} variants ({summary}) in {time.time() - t0:.0f} s -> {args.out}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
