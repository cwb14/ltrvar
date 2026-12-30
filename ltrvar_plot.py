#!/usr/bin/env python3
"""ltrvar_plot: the figure of an ltrvar run.

usage: ltrvar_plot.py OUTDIR [-o PREFIX] [--family ID] [-v]

Reads the tables ltrvar wrote to OUTDIR and writes PREFIX.pdf (the figure, then
its legend page), PREFIX.png (300 dpi, figure only) and PREFIX_numbers.tsv
(every number on the figure and in the legend, with the table it came from).

  A  one typical family: every copy a row, its 5' and 3' LTR side by side on
     the family's consensus, every change a mark colored by its timing
  B  a stretch of A at base pairs, each copy's two LTRs written out
  C  SNPs per site for the 12 kinds of change, born with the copy beside after
     insertion, with their nulls, over every family of the small size class
     as a heatmap row
  D  C>T at CG and CHG relative to CHH sites in small and in large families
  E  all calls by timing

Intervals are 95% percentile intervals from resampling families.

The family of A is chosen by rule (see choose_family); --family overrides it.
SNPs are counted as in spectrum.tsv: direction and site known; born with =
`private`; after insertion = `post` without the note `maybe_backward`.
Positions are 1-based on the consensus LTR, as in the tables. variants.tsv is
read once, line by line.
"""
from __future__ import annotations

import argparse
import collections
import csv
import math
import os
import re
import socket
import statistics
import sys
import time
from datetime import date

W = 180.0                                                  # figure width (mm)
AFTER, BORN, OLD, OLD_TEXT = "#D55E00", "#0072B2", "#9CCBE8", "#5FA5CF"
INK, GRAY, MID, PALE = "#1a1a1a", "#6b6b6b", "#b0b0b0", "#efefef"
HUE = {"inherited": OLD, "private": BORN, "post": AFTER, "ambiguous": MID}
WORD = {"inherited": "inherited", "private": "born with the copy", "post": "after insertion", "ambiguous": "not timed"}
TIMINGS = ("inherited", "private", "post", "ambiguous")
SITES = ("CG", "CHG", "CHH", ".")
KINDS = [(f"C>{b}", s) for s in SITES[:3] for b in "TAG"] + [(f"T>{b}", ".") for b in "CAG"]
KIND = {c + s: i for i, (c, s) in enumerate(KINDS)}
BLOCKS = ("private", "post", "inherited_distant")          # per-family counts: 12 kinds for each
NEED = {"variants.tsv": ["element", "group", "ltr", "cons_pos", "type", "old", "new", "length", "change", "site",
                         "timing", "note", "pos_5p", "pos_3p"],
        "elements.tsv": ["element", "group", "paired_sites", "private_snp", "post_5p_snp", "post_3p_snp",
                         "post_unpolarized_snp"],
        "groups.tsv": ["group", "level", "classification", "copies", "consensus_length"],
        "summary.tsv": ["group_size", "timing", "note", "type", "n"],
        "spectrum.tsv": ["group_size", "change", "site", "sites", "private", "inherited_distant",
                         "double_hits_expected", "post", "post_maybe_backward"],
        "consensus.fa": []}
SIZE_STEPS = ((12, 20), (8, 20), (5, 20), (3, 20), (3, 60), (3, 10 ** 9))   # copies per family, relaxed in this order
ZOOM_COPIES, ZOOM_BP = 6, 100                              # copies and bases that fit panel B at a readable letter size
SPAN = 0.9                                                 # a copy spans the consensus if its LTRs pair over this share of it
SHARE_MAX = 40                                             # top of the heatmap's color scale (% of a family's SNPs)
BOOT = 1000                                                # resamples of families behind every interval
NUMBERS: list[tuple] = []
_RC = str.maketrans("ACGTN", "TGCAN")


def die(msg):
    sys.exit(f"ltrvar_plot: {msg}")


def note(panel, item, value, source):
    NUMBERS.append((panel, item, value, source))


# --------------------------------------------------------------------------- #
# The tables.
# --------------------------------------------------------------------------- #
def header(outdir, name):
    path = os.path.join(outdir, name)
    if not os.path.isfile(path):
        die(f"{name} is missing from {outdir}: this is not an ltrvar output directory")
    with open(path) as fh:
        first = fh.readline().rstrip("\n")
    missing = [c for c in NEED[name] if c not in first.split("\t")]
    if missing or (name == "consensus.fa" and not first.startswith(">")):
        die(f"{path} is not a table of this version of ltrvar (no column {', '.join(missing) or 'header'})")
    return path


def site_counts(seq):
    """Positions of each kind on the two strands of a consensus: C at CG, CHG and
    CHH, and T ('.'), counted as ltrvar counts them."""
    out = dict.fromkeys(SITES, 0)
    for s in (seq, seq.translate(_RC)[::-1]):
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


def load(outdir):
    """Everything but variants.tsv. Family sizes follow `copies` of groups.tsv."""
    if not os.path.isdir(outdir):
        die(f"no such directory: {outdir}")
    paths = {name: header(outdir, name) for name in NEED}
    run = {"dir": os.path.abspath(outdir), "variants": paths["variants.tsv"]}
    with open(paths["groups.tsv"]) as fh:
        run["groups"] = {r["group"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for r in run["groups"].values():
        for k in ("level", "copies", "consensus_length"):
            r[k] = int(r[k])
    cons, name = collections.defaultdict(str), None
    with open(paths["consensus.fa"]) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name:
                cons[name] += line.strip().upper()
    run["consensus"] = dict(cons)
    members = collections.defaultdict(list)                # family -> (copy, sites compared, born-with SNPs, later SNPs)
    with open(paths["elements.tsv"]) as fh:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["group"]] != ".":
                members[f[ix["group"]]].append((f[0], int(f[ix["paired_sites"]]), int(f[ix["private_snp"]]),
                                                sum(int(f[ix[f"post_{k}_snp"]]) for k in ("5p", "3p", "unpolarized"))))
    run["members"] = members
    with open(paths["spectrum.tsv"]) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    run["sizes"] = list(dict.fromkeys(r["group_size"] for r in rows))
    if len(run["sizes"]) != 2 or not re.fullmatch(r"\d+-\d+", run["sizes"][0]):
        die(f"{paths['spectrum.tsv']}: expected two family-size classes, the first like 3-20")
    run["small"] = tuple(int(x) for x in run["sizes"][0].split("-"))
    run["spectrum"] = {(r["group_size"], r["change"] + r["site"]): {k: float(r[k]) for k in NEED["spectrum.tsv"][3:]}
                       for r in rows}
    with open(paths["summary.tsv"]) as fh:
        run["summary"] = list(csv.DictReader(fh, delimiter="\t"))
    for g in run["groups"]:
        if g not in run["consensus"]:
            die(f"family {g} of groups.tsv has no consensus in consensus.fa")
    return run


def choose_family(run, wanted=None):
    """The family of panels A and B, and how it was found.

    Tight families (level 1) of 12-20 copies: enough rows to show a family, and
    of the size class whose spectrum panel C draws; of those, the middle half by
    consensus length; of those, the ones whose
    consensus ends TG..CA, if any does. The family taken is the one whose mean
    born-with and after-insertion SNPs per copy lie nearest the medians of these
    eligible families (distance of the log2 ratios). If no family has 12-20
    copies the size limits are relaxed step by step (SIZE_STEPS), and last of
    all families of any level are taken."""
    groups, cons, members = run["groups"], run["consensus"], run["members"]
    if wanted is not None:
        if wanted not in groups or not members.get(wanted):
            die(f"--family {wanted}: no such family with reported copies in groups.tsv")
        return wanted, [("family given with --family", wanted)]
    mean = {g: [statistics.mean(m[i] for m in members[g]) for i in (2, 3)] for g in groups if members.get(g)}
    tight = [g for g in mean if groups[g]["level"] == 1]
    tries = [(f"level-1 families of {lo}-{hi} copies" if hi < 10 ** 9 else f"level-1 families of {lo} or more copies",
              [g for g in tight if lo <= groups[g]["copies"] <= hi]) for lo, hi in SIZE_STEPS]
    tries.append(("families of any level", list(mean)))
    screen = [("level-1 families with reported copies", len(tight))]
    for step, (label, keep) in enumerate(tries, 1):
        if keep:
            break
    else:
        die("no family with reported copies to draw")
    screen += [("size rule applied", f"step {step} of {len(tries)}: {label}"), (label, len(keep))]
    lengths = sorted(groups[g]["consensus_length"] for g in keep)
    q1, q3 = lengths[len(lengths) // 4], lengths[3 * len(lengths) // 4]
    keep = [g for g in keep if q1 <= groups[g]["consensus_length"] <= q3]
    screen.append((f"consensus {q1}-{q3} bp (middle half)", len(keep)))
    ends = [g for g in keep if cons[g][:2] == "TG" and cons[g][-2:] == "CA"]
    screen.append(("consensus ends TG..CA", len(ends) if ends else "no family has them: not applied"))
    keep = ends or keep
    mid = [statistics.median(mean[g][i] for g in keep) for i in (0, 1)]
    dist = {g: math.hypot(*(math.log2(max(mean[g][i], 0.01) / max(mid[i], 0.01)) for i in (0, 1))) for g in keep}
    order = sorted(keep, key=lambda g: (dist[g], g))
    screen += [("median over eligible families: born-with SNPs per copy", f"{mid[0]:.2f}"),
               ("median over eligible families: after-insertion SNPs per copy", f"{mid[1]:.2f}"),
               ("nearest families (log2 distance)", "; ".join(f"{g} {dist[g]:.3f}" for g in order[:5]))]
    return order[0], screen


def stream(run, family, say):
    """One pass over variants.tsv: SNPs of each family by kind (as spectrum.tsv
    counts them) and every row of the family to draw."""
    counts, rows, last, cur, take, n = {}, [], None, None, False, 0
    with open(run["variants"], buffering=1 << 20) as fh:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        if [ix[c] for c in ("group", "type", "change", "site", "timing", "note")] != [1, 5, 9, 10, 11, 12]:
            die(f"{run['variants']}: columns are not in the order ltrvar writes them")
        for line in fh:
            f = line.split("\t", 13)
            if f[1] != last:
                last = f[1]
                cur = counts.setdefault(last, [0] * 36)
                take = last == family
            if take:
                rows.append(dict(zip(ix, line.rstrip("\n").split("\t"))))
            n += 1
            if not n % 2000000:
                say(f"{n:,} rows of variants.tsv")
            kind = KIND.get(f[9] + f[10]) if f[5] == "snp" else None
            if kind is None:                               # an indel, or direction or site not known
                continue
            timing = f[11]
            if timing == "private":
                cur[kind] += 1
            elif timing == "post":
                if f[12] != "maybe_backward":
                    cur[12 + kind] += 1
            elif f[12] == "distant" and timing == "inherited":
                cur[24 + kind] += 1
    say(f"{n:,} rows of variants.tsv read")
    return counts, rows


def tabulate(run, counts, np):
    """Per size class: families, their SNP counts (36 columns) and sites (4), the
    pooled values of spectrum.tsv, and resampled pooled counts and sites."""
    rng, out = np.random.default_rng(1), {}
    lo, hi = run["small"]
    for size in run["sizes"]:
        fam = [g for g, r in run["groups"].items() if (lo <= r["copies"] <= hi) == (size == run["sizes"][0])
               and run["members"].get(g)]
        c = np.array([counts.get(g, [0] * 36) for g in fam], float).reshape(len(fam), 36)
        s = np.zeros((len(fam), 4))
        for i, g in enumerate(fam):
            per, paired = site_counts(run["consensus"][g]), sum(m[1] for m in run["members"][g])
            s[i] = [per[k] * paired / len(run["consensus"][g]) for k in SITES]
        spec = run["spectrum"]
        pooled = np.array([[spec[(size, c_ + s_)][b] for c_, s_ in KINDS] for b in BLOCKS]).ravel()
        sites = np.array([spec[(size, "C>T" + k)]["sites"] if k != "." else spec[(size, "T>C.")]["sites"] for k in SITES])
        if not np.array_equal(c.sum(0), pooled) or np.abs(s.sum(0) - sites).max() > 1:
            die(f"variants.tsv and elements.tsv do not add up to spectrum.tsv for families of {size} copies: "
                "the tables are not from one run")
        w = rng.multinomial(len(fam), [1 / len(fam)] * len(fam), size=BOOT) if len(fam) > 1 else None
        out[size] = dict(fam=fam, counts=c, sites=s, pooled=pooled, total=sites,
                         boot=None if w is None else (w @ c, w @ s))
    return out


def rate(counts, sites, block, extra=None):
    """SNPs per site for the 12 kinds of one block of counts (plus another block)."""
    c = counts[..., 12 * block:12 * block + 12] + (0 if extra is None else counts[..., 12 * extra:12 * extra + 12])
    return c / sites[..., [SITES.index(s) for _, s in KINDS]]


def interval(np, values):
    return np.nanpercentile(values, [2.5, 97.5], axis=0)


# --------------------------------------------------------------------------- #
# The example family.
# --------------------------------------------------------------------------- #
def family_data(run, family, rows, np):
    """Rows of the family ready to draw: copies in drawing order, marks, the
    stretch for panel B.

    Panel B takes up to ZOOM_COPIES adjacent rows of panel A and ZOOM_BP bases:
    the most copies for which a block exists whose LTRs all span the consensus,
    and of these blocks and all stretches the one that shows every timing the
    family has, with the fewest bases touched by anything but a plain SNP, and
    with SNP counts per timing nearest those expected from the family's mean
    density."""
    L, cons = len(run["consensus"][family]), run["consensus"][family]
    tally = {m[0]: collections.Counter() for m in run["members"][family]}
    short = {m[0] for m in run["members"][family] if m[1] < SPAN * L}
    marks, hidden, offsets = [], collections.Counter(), collections.defaultdict(list)
    for r in rows:
        tally.setdefault(r["element"], collections.Counter())[r["timing"]] += 1
        if r["cons_pos"] == "." or r["ltr"] == ".":
            hidden["outside the consensus" if r["cons_pos"] == "." else "LTR not known"] += 1
            if r["cons_pos"] == ".":
                continue
        marks.append(dict(r, pos=int(r["cons_pos"]), n=int(r["length"]),
                          tall=r["change"] == "C>T" and r["site"] in ("CG", "CHG")))
        if r["ltr"] == "both" and r["type"] == "snp" and r["pos_5p"] != "." and r["pos_3p"] != ".":
            offsets[r["element"]].append(abs(int(r["pos_3p"]) - int(r["pos_5p"])))
    order = sorted(tally, key=lambda e: (tally[e]["post"], tally[e]["private"], e))
    inner = [statistics.median(v) - L for v in offsets.values()]
    fam = dict(id=family, L=L, cons=cons, order=order, tally=tally, marks=marks, hidden=hidden, short=short,
               internal=statistics.median(inner) if inner else None)
    n, width = len(order), min(L, ZOOM_BP)
    cut = np.cumsum([0] + [e in short for e in order])
    k = next((k for k in range(min(n, ZOOM_COPIES), 1, -1) if (cut[k:] == cut[:n - k + 1]).any()), min(n, ZOOM_COPIES))
    row = {e: i for i, e in enumerate(order)}
    a = np.zeros((4, n, L + 2), np.int32)                  # inherited, born with, after insertion; 3: not a plain SNP
    for m in marks:
        if m["type"] == "snp" and m["timing"] != "ambiguous" and m["ltr"] != ".":
            a[TIMINGS.index(m["timing"]), row[m["element"]], m["pos"]] += 1
        else:
            a[3, row[m["element"]], max(m["pos"], 1):min(m["pos"] + (m["n"] if m["type"] == "del" else 1), L + 1)] += 1
    total = a[:3, :, 1:L + 1].sum((1, 2))
    a = a.cumsum(2, dtype=np.int32)
    a = a[:, :, width:L + 1] - a[:, :, :L + 1 - width]     # per copy, stretches starting at 1 .. L - width + 1
    a = np.concatenate([np.zeros_like(a[:, :1]), a.cumsum(1, dtype=np.int32)], 1)
    a = a[:, k:] - a[:, :n - k + 1]                        # blocks of k adjacent rows
    expect = total * k * width / (n * L)
    missing = sum(((a[t] == 0) & (total[t] > 0)).astype(int) for t in range(3))
    score = sum(np.abs(np.log2((a[t] + 1) / (expect[t] + 1))) for t in range(3))
    cut = np.repeat((cut[k:] - cut[:n - k + 1])[:, None], score.shape[1], 1)
    r0, s0 = np.unravel_index(np.lexsort((score.ravel(), a[3].ravel(), missing.ravel(), cut.ravel()))[0], score.shape)
    fam.update(rows=(int(r0), int(r0) + k), window=(int(s0) + 1, int(s0) + width),
               zoom=dict(inherited=int(a[0, r0, s0]), private=int(a[1, r0, s0]), post=int(a[2, r0, s0]),
                         other=int(a[3, r0, s0]), expected=[round(float(x), 2) for x in expect]))
    return fam


def letters(fam, element):
    """The two LTRs of a copy over the stretch of panel B: the consensus with the
    copy's changes written in. Returns per LTR a list of (letter, timing or
    None) and the insertions as (position before it, timing). Where the LTRs
    differ and it is not known which changed (`ltr` is '.'), `old` is the state
    of the 5' LTR and `new` that of the 3' LTR; the timing is then 'unknown'."""
    lo, hi = fam["window"]
    out = {k: [[c, None] for c in fam["cons"][lo - 1:hi]] for k in ("5p", "3p")}
    ins = {k: [] for k in out}
    mine = [m for m in fam["marks"] if m["element"] == element]
    for m in sorted(mine, key=lambda m: TIMINGS.index(m["timing"]) if m["timing"] != "ambiguous" else -1):
        timing = m["timing"] if m["ltr"] != "." else "unknown"
        if m["ltr"] == "." and m["type"] == "snp" and lo <= m["pos"] <= hi:
            out["5p"][m["pos"] - lo] = [m["old"], timing]
        for k in {"both": ("5p", "3p"), ".": ("3p",)}.get(m["ltr"], (m["ltr"],)):
            if m["type"] == "ins":
                if lo <= m["pos"] < hi:
                    ins[k].append((m["pos"], timing))
                continue
            for p in range(m["pos"], m["pos"] + (m["n"] if m["type"] == "del" else 1)):
                if lo <= p <= hi:
                    out[k][p - lo] = [m["new"] if m["type"] == "snp" else "–", timing]
    return out, ins


# --------------------------------------------------------------------------- #
# The figure.
# --------------------------------------------------------------------------- #
def setup(mpl):
    from matplotlib import font_manager as fm
    have = {f.name for f in fm.fontManager.ttflist}
    if not have & {"Arial", "Liberation Sans"}:            # fonts of the system that matplotlib has not listed
        for path in sorted(fm.findSystemFonts()):          # sorted: the same file on every run
            if os.path.basename(path).lower().startswith(("arial", "liberationsans-", "liberationmono-")):
                try:
                    fm.fontManager.addfont(path)
                except Exception:
                    pass
        have = {f.name for f in fm.fontManager.ttflist}
    sans = next(n for n in ("Arial", "Liberation Sans", "DejaVu Sans") if n in have or n == "DejaVu Sans")
    mono = next(n for n in ("Liberation Mono", "DejaVu Sans Mono") if n in have or n == "DejaVu Sans Mono")
    mpl.rcParams.update({"font.family": sans, "font.size": 7, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2, "ytick.major.size": 2,
                         "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "axes.edgecolor": INK, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "hatch.linewidth": 0.5})
    return sans, mono


def steps(top, most=4):
    """Round tick values from 0 up to top."""
    step = next(s for e in range(-3, 9) for s in (10 ** e, 2 * 10 ** e, 5 * 10 ** e) if top / s <= most)
    return [i * step for i in range(int(top / step) + 1)]


def draw(run, fam, tab, mono):
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Polygon, Rectangle

    small, large = run["sizes"]
    words = {small: small.replace("-", "–"), large: large}
    order, L, n = fam["order"], fam["L"], len(fam["order"])
    # heights (mm), top to bottom: A, B, then C beside D over E
    ya, rows_h = 15.0, min(50.0, 3.2 * n)
    pitch = rows_h / n
    k = fam["rows"][1] - fam["rows"][0]
    yb = ya + rows_h + 8.5
    b_pitch, b_gap = 2.35, 0.9
    yc = yb + 4.4 + k * (2 * b_pitch + b_gap) + 6.5
    n_small = len(tab[small]["fam"])
    heat_h = min(40.0, max(32.0, 2.2 * n_small))           # at least as tall as D over E beside it
    c_h = 2 + 22 + 1.5 + heat_h + 9
    d_h = min(30.0, max(20.0, c_h - 46))                   # D and E fill the column beside C
    H = yc + max(c_h, d_h + 47)
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    cv = fig.add_axes([0, 0, 1, 1], zorder=-1)             # canvas in mm from the top left corner
    cv.set(xlim=(0, W), ylim=(H, 0))
    cv.axis("off")
    rend = fig.canvas.get_renderer()

    def axes(x, y, w, h):
        a = fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        return a

    def text(x, y, s, a=cv, **kw):
        return a.text(x, y, s, **{"va": "center", "ha": "left", **kw})

    def rects(boxes, color, a=cv, **kw):
        """Rectangles (x, y, w, h) of one color."""
        if boxes:
            a.add_collection(PolyCollection([[(x, y), (x + w, y), (x + w, y + h), (x, y + h)] for x, y, w, h in boxes],
                                            **{"facecolors": color, "edgecolors": "none", "linewidths": 0, **kw}))

    def triangle(x, y, color, size=0.45, a=cv, zorder=6):
        a.add_patch(Polygon([(x - size, y), (x + size, y), (x, y + 1.8 * size)], fc=color, ec="none", zorder=zorder))

    def letter(s, x, y):
        text(x, y, s, fontsize=10, fontweight="bold", va="top")

    def whisker(a, x, lo, hi, half=0.09):
        a.plot([x, x], [lo, hi], color=INK, lw=0.7, solid_capstyle="butt", zorder=6)
        for e in (lo, hi):
            a.plot([x - half, x + half], [e, e], color=INK, lw=0.7, zorder=6)

    # ---- A: one family ---------------------------------------------------- #
    letter("A", 0, 0.5)
    x5, x3, wl, xb, wb = 22.0, 95.0, 62.0, 160.5, 18.0
    drawn = collections.Counter((m["timing"], m["type"] == "snp") for m in fam["marks"] if m["ltr"] != ".")
    x = x5                                                 # the key: each timing named once in its hue, then the marks
    for t in TIMINGS:
        if t != "ambiguous" or any(m["timing"] == t for m in fam["marks"]):
            label = text(x, 3.0, WORD[t], color=OLD_TEXT if t == "inherited" else GRAY if t == "ambiguous" else HUE[t],
                         fontweight="bold")
            x += label.get_window_extent(rend).width / fig.dpi * 25.4 + 3.5
    x = max(x + 2, x3 + 6)
    for label, h, kind in (("C>T at CG or CHG", 2.0, "snp"), ("other SNP", 0.9, "snp"), ("indel", 0, "indel")):
        if kind == "snp":
            rects([(x, 3.0 - h / 2, 0.45, h)], INK)
        else:
            triangle(x + 0.3, 2.5, INK)
        label = text(x + 1.5, 3.0, label, fontsize=6.5)
        x += label.get_window_extent(rend).width / fig.dpi * 25.4 + 5
    text(x5 - 2.6, 8.3, "position (bp)", ha="right", fontsize=6.5, color=GRAY)
    xpos = lambda x0, p: x0 + (p - 0.5) / L * wl           # noqa: E731
    unit = next(s for s in (50, 100, 200, 500, 1000, 2000, 5000, 10000) if L / s <= 7)
    for x0, name in ((x5, "5′ LTR"), (x3, "3′ LTR")):
        rects([(x0, 10.2, wl, 2.8)], "#c9c9c9")
        text(x0 + wl / 2, 11.6, name, ha="center", fontsize=6.5)
        for p in [1] + [q for q in range(unit, L, unit) if L - q > 0.09 * L] + [L]:
            cv.plot([xpos(x0, p)] * 2, [9.4, 10.2], color=INK, lw=0.6)
            text(xpos(x0, p), 8.3, f"{p:,}", ha="center", fontsize=6.5)
        for open_row in (False, True):                     # open: the LTRs of the copy do not span the consensus
            rects([(x0, ya + i * pitch + 0.08 * pitch, wl, 0.84 * pitch) for i, e in enumerate(order)
                   if (e in fam["short"]) == open_row], "white" if open_row else PALE, zorder=1,
                  edgecolors="#c4c4c4" if open_row else "none", linewidths=0.4 if open_row else 0)
    cv.plot([x5 + wl, x3], [11.6] * 2, color="#9a9a9a", lw=1.0, zorder=0)
    mid = (x5 + wl + x3) / 2
    rects([(mid - 1.2, 10.4, 2.4, 2.4)], "white", zorder=1)
    for d in (-0.6, 0.6):
        cv.plot([mid + d - 0.45, mid + d + 0.45], [12.7, 10.5], color=GRAY, lw=0.7, zorder=2)
    if fam["internal"] is not None and fam["internal"] > 0:
        text(mid, 14.6, f"{fam['internal'] / 1000:.1f} kb", ha="center", color=GRAY, fontsize=6.5)
        note("A", "internal region left out, median over copies (bp)", f"{fam['internal']:.0f}",
             "variants.tsv (pos_3p - pos_5p of changes in both LTRs) minus consensus_length")
    row = {e: ya + i * pitch for i, e in enumerate(order)}
    for z, t in enumerate(TIMINGS):
        boxes = []
        for m in fam["marks"]:
            if m["timing"] != t:
                continue
            y = row[m["element"]]
            for x0 in {"both": (x5, x3), "5p": (x5,), "3p": (x3,)}.get(m["ltr"], ()):
                if m["type"] == "snp":
                    h = pitch * (0.84 if m["tall"] else 0.4)
                    boxes.append((xpos(x0, m["pos"]) - 0.19, y + (pitch - h) / 2, 0.38, h))
                else:
                    edge = m["pos"] + (0.5 if m["type"] == "ins" else 0)
                    triangle(xpos(x0, edge), y + 0.08 * pitch, HUE[t], size=min(0.45, 0.22 * pitch), zorder=3 + z)
        rects(boxes, HUE[t], zorder=3 + z)
    for t in TIMINGS:
        note("A", f"{WORD[t]}: SNPs drawn", drawn[(t, True)], "variants.tsv")
        note("A", f"{WORD[t]}: indels drawn", drawn[(t, False)], "variants.tsv")
    for why, v in sorted(fam["hidden"].items()):
        note("A", f"changes not drawn, {why}", v, "variants.tsv")
    note("A", f"copies whose LTRs pair over less than {SPAN:.0%} of the consensus (open rows)", len(fam["short"]),
         "elements.tsv (paired_sites), groups.tsv (consensus_length)")
    text(4.5, ya + rows_h / 2, f"one family, {n} copies", rotation=90, ha="center")
    per = wb / max(1, max(c["private"] + c["post"] for c in fam["tally"].values()))
    rects([(xb, row[e] + 0.14 * pitch, fam["tally"][e]["private"] * per, 0.72 * pitch) for e in order], BORN)
    rects([(xb + fam["tally"][e]["private"] * per, row[e] + 0.14 * pitch, fam["tally"][e]["post"] * per, 0.72 * pitch)
           for e in order], AFTER)
    cv.plot([xb, xb + wb], [13.0] * 2, color=INK, lw=0.6)
    for v in steps(wb / per, 3):
        cv.plot([xb + v * per] * 2, [12.2, 13.0], color=INK, lw=0.6)
        text(xb + v * per, 10.8, f"{v:g}", ha="center", fontsize=6.5)
    text(xb + wb / 2, 5.6, "changes per copy", ha="center")
    for t in ("private", "post"):
        note("A", f"{WORD[t]}: changes per copy, mean", f"{statistics.mean(c[t] for c in fam['tally'].values()):.2f}",
             "variants.tsv")

    # ---- B: the base pairs ------------------------------------------------- #
    letter("B", 0, yb - 3.5)
    lo, hi = fam["window"]
    r0, r1 = fam["rows"]
    xl, step = x5, (W - 1.0 - x5) / (hi - lo + 1)
    y0, y1 = ya + r0 * pitch, ya + r1 * pitch
    for x0, corner, to in ((x5, lo - 1, xl), (x3, hi, xl + (hi - lo + 1) * step)):
        cv.add_patch(Rectangle((x0 + (lo - 1) / L * wl, y0), (hi - lo + 1) / L * wl, y1 - y0, fc="none", ec=INK, lw=0.8,
                               zorder=9))
        edge = x0 + corner / L * wl
        cv.plot([edge, edge], [y1, ya + rows_h + 0.8], color="#9a9a9a", lw=0.5, ls=(0, (2, 2)), zorder=2)
        cv.plot([edge, to], [ya + rows_h + 0.8, yb - 2.6], color="#9a9a9a", lw=0.5, zorder=2)
    text(mid, (y0 + y1) / 2, f"{hi - lo + 1} bp", ha="center", fontweight="bold", fontsize=6.5)
    for p in [lo] + [p for p in range(lo + 8, hi + 1) if p % 20 == 0]:
        text(xl + (p - lo + 0.5) * step, yb - 0.6, f"{p:,}", ha="center", fontsize=6.5, color=GRAY)
    font = dict(ha="center", va="center", family=mono, fontsize=min(6.6, 4.3 * step))
    text(xl - 1.5, yb + 2.2, "consensus", ha="right", color=GRAY)
    for i, c in enumerate(fam["cons"][lo - 1:hi]):
        cv.text(xl + (i + 0.5) * step, yb + 2.2, c, color=INK, **font)
    boxes = collections.defaultdict(list)
    for j, e in enumerate(order[r0:r1]):
        seqs, ins = letters(fam, e)
        top = yb + 4.4 + j * (2 * b_pitch + b_gap)
        cv.plot([xl - 8.6] * 2, [top + 0.3, top + 2 * b_pitch - 0.3], color=INK, lw=0.6)
        for h, name in enumerate(("5p", "3p")):
            y = top + (h + 0.5) * b_pitch
            text(xl - 1.5, y, "5′ LTR" if h == 0 else "3′ LTR", ha="right", fontsize=6.5)
            for i, (c, t) in enumerate(seqs[name]):
                if t:
                    boxes[t].append((xl + i * step, y - b_pitch / 2 + 0.1, step, b_pitch - 0.2))
                cv.text(xl + (i + 0.5) * step, y, c, color="#b9b9b9" if t is None else "white" if t in ("private", "post")
                        else INK, fontweight="bold" if t else "normal", **font)
            for p, t in ins[name]:
                triangle(xl + (p - lo + 1) * step, y - b_pitch / 2 - 0.1, HUE.get(t, MID), size=0.4)
        note("B", f"copy {j + 1} (row {r0 + j + 1} of A)", e, "variants.tsv")
    for t, b in boxes.items():
        rects(b, HUE.get(t, MID), zorder=1)
    text(4.5, yb + 4.4 + k * (2 * b_pitch + b_gap) / 2, f"{k} of the {n} copies" if k < n else f"all {n} copies",
         rotation=90, ha="center")
    note("B", "stretch drawn (consensus positions)", f"{lo}-{hi}", "variants.tsv")
    for t in ("inherited", "private", "post"):
        note("B", f"{WORD[t]}: SNPs in the stretch, found / expected from the family's mean density",
             f"{fam['zoom'][t]} / {fam['zoom']['expected'][TIMINGS.index(t)]}", "variants.tsv")
    note("B", "bases of the stretch touched by an indel or an untimed change", fam["zoom"]["other"], "variants.tsv")

    # ---- C: the two spectra, every family --------------------------------- #
    letter("C", 0, yc - 3.5)
    xc, wc = x5, 91.0                                      # on the left edge of A and B
    u = wc / (24 + 3 * 1.0 + 8 * 0.3)                      # one column; gaps between sites and between kinds
    left = [s * (6 + 1.0) * u + j * (2 + 0.3) * u for s in range(4) for j in range(3)]
    a = axes(xc, yc + 2, wc, 22)
    spec, T = tab[small], tab[small]["total"]
    tops = [0.0]
    for b, color in ((0, BORN), (1, AFTER)):
        with np.errstate(invalid="ignore", divide="ignore"):
            r = 1000 * rate(spec["pooled"], T, b)
            ci = 1000 * interval(np, rate(*spec["boot"], b)) if spec["boot"] else None
        for i, (change, site) in enumerate(KINDS):
            x = left[i] + (b + 0.5) * u
            if not np.isfinite(r[i]):
                continue
            a.bar(x, r[i], width=0.86 * u, color=color, zorder=2)
            if b == 0:                                     # the part of the born-with SNPs expected from double hits
                twice = min(r[i], 1000 * run["spectrum"][(small, change + site)]["double_hits_expected"] / T[SITES.index(site)])
                a.bar(x, twice, bottom=r[i] - twice, width=0.86 * u, color="white", ec=color, lw=0.4, hatch="/////////",
                      zorder=3)
            if site in ("CG", "CHG"):                      # the rate this C would have if it mutated like a C at CHH
                a.plot([x - 0.5 * u, x + 0.5 * u], [r[KIND[change + "CHH"]]] * 2, color=INK, lw=1.1, zorder=5,
                       solid_capstyle="butt")
            if ci is not None:
                whisker(a, x, ci[0][i], ci[1][i], half=0.16 * u)
                tops.append(ci[1][i])
            tops.append(r[i])
            name = f"families of {small} copies, {change} at {'T' if site == '.' else site}, {WORD[BLOCKS[b]]}"
            note("C", f"{name}: SNPs per 1,000 sites" + (" [95% interval over families]" if ci is not None else ""),
                 f"{r[i]:.3f}" + (f" [{ci[0][i]:.3f}-{ci[1][i]:.3f}]" if ci is not None else ""), "spectrum.tsv")
    a.set(xlim=(0, wc), xticks=[], ylim=(0, 1.08 * max(tops) or 1))
    a.set_ylabel("SNPs per 1,000 sites", labelpad=2)
    if n_small:
        a.plot([0.62, 0.66], [0.93] * 2, color=INK, lw=1.1, transform=a.transAxes)
        text(0.675, 0.93, "rate at CHH sites", a=a, transform=a.transAxes, fontsize=6.5)
        a.add_patch(Rectangle((0.625, 0.76), 0.03, 0.09, fc="white", ec=BORN, lw=0.4, hatch="/////////",
                              transform=a.transAxes))
        text(0.675, 0.805, "double hits expected", a=a, transform=a.transAxes, fontsize=6.5)
    yh = yc + 2 + 22 + 1.5
    cmap = mpl.colors.LinearSegmentedColormap.from_list("share", ["#ffffff", "#d9cdea", "#a284c8", "#6a3d9a", "#35105e",
                                                                  "#14041f"]).with_extremes(bad="#dcdcdc")
    c, images = spec["counts"], []
    rank = np.argsort(-(c[:, :24].sum(1)), kind="stable")
    with np.errstate(invalid="ignore", divide="ignore"):
        share = [100 * c[rank, 12 * b:12 * b + 12] / c[rank, 12 * b:12 * b + 12].sum(1, keepdims=True) for b in (0, 1)]
    pixels = int(heat_h / 25.4 * 300)                      # pixel rows the PNG gives the heatmap

    def thin(m):
        """Adjacent rows averaged, so that every family shows where rows are thinner than a pixel."""
        if len(m) <= pixels:
            return m
        edges, ok = np.linspace(0, len(m), pixels + 1).astype(int)[:-1], ~np.isnan(m)
        count = np.add.reduceat(ok.astype(float), edges)
        return np.where(count > 0, np.add.reduceat(np.where(ok, m, 0), edges) / np.maximum(count, 1), np.nan)

    for i, (change, site) in enumerate(KINDS):
        if n_small:
            h = axes(xc + left[i], yh, 2 * u, heat_h)
            pair = np.column_stack([share[0][:, i], share[1][:, i]])
            images.append((h.imshow(np.ma.masked_invalid(thin(pair)), aspect="auto", cmap=cmap, vmin=0, vmax=SHARE_MAX,
                                    interpolation="none"), np.ma.masked_invalid(pair)))
            h.set(xticks=[], yticks=[])
            for s in h.spines.values():
                s.set(visible=True, linewidth=0.4, color="#9a9a9a")
        text(xc + left[i] + u, yh + heat_h + 2.2, ">" + change[-1], ha="center", fontsize=6.5)
        if i % 3 == 1:
            text(xc + left[i] + u, yh + heat_h + 5.4, {"CG": "C at CG", "CHG": "C at CHG", "CHH": "C at CHH", ".": "T"}[site],
                 ha="center")
    if n_small:
        text(4.5, yh + heat_h / 2, f"{n_small:,} families", rotation=90, ha="center")
        text(8.3, yh + heat_h / 2, f"of {words[small]} copies", rotation=90, ha="center", color=GRAY, fontsize=6.5)
        text(xc + wc + 1.6, yh + 1.2, "share of SNPs", fontsize=6.5)
        cax = fig.add_axes([(xc + wc + 2.2) / W, 1 - (yh + 13.5) / H, 1.6 / W, 10 / H])
        cb = fig.colorbar(mpl.cm.ScalarMappable(mpl.colors.Normalize(0, SHARE_MAX), cmap), cax=cax, ticks=[0, SHARE_MAX])
        cb.outline.set_linewidth(0.4)
        cb.ax.set_yticklabels(["0", f"{SHARE_MAX}%+"], fontsize=6.5)
        cb.ax.tick_params(length=1.2, pad=1)
    else:
        text(xc + wc / 2, yh + heat_h / 2, f"no family of {words[small]} copies", ha="center", color=GRAY)
    note("C", f"families of {small} copies (rows)", n_small, "groups.tsv")
    for b in (0, 1):
        note("C", f"families of {small} copies without a counted SNP, {WORD[BLOCKS[b]]}",
             int((c[:, 12 * b:12 * b + 12].sum(1) == 0).sum()), "variants.tsv")

    # ---- D: small and large families -------------------------------------- #
    xd, wd = 141.0, 38.0
    letter("D", xd - 20, yc - 3.5)
    a = axes(xd, yc + 2, wd, d_h)
    a.axhline(1, color=GRAY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    seen, ratios, whiskers = [1.0], {}, []
    for g, site in enumerate(("CG", "CHG")):
        i, j = KIND["C>T" + site], KIND["C>TCHH"]
        x = g * 6.6
        for size in (small, large):
            t = tab[size]
            bars = [("born with the copy", 0, None, BORN, BORN), ("after insertion", 1, None, AFTER, AFTER)]
            if size == large:
                bars.insert(1, ("born with the copy or inherited with no near relative sharing it", 0, 2, OLD, BORN))
            if not len(t["fam"]):
                x += len(bars)
                continue
            for label, b, extra, face, edge in bars:
                with np.errstate(invalid="ignore", divide="ignore"):
                    r = rate(t["pooled"], t["total"], b, extra)
                    v = r[i] / r[j]
                    ci = None
                    if t["boot"]:
                        rb = rate(*t["boot"], b, extra)
                        ci = interval(np, np.where(rb[:, j] > 0, rb[:, i] / rb[:, j], np.nan))
                ratios[(size, site, b, extra)] = (v, ci)
                if np.isfinite(v) and v > 0:
                    a.bar(x, v - 1, bottom=1, width=0.8, color=face, ec=edge, lw=0.6, zorder=2)
                    seen.append(v)
                    if ci is not None and np.all(np.isfinite(ci)):
                        whiskers.append((x, ci[0], ci[1]))
                        seen += [e for e in ci if e > 0]
                note("D", f"families of {size} copies, {label}: C>T per {site} site over C>T per CHH site"
                     + (" [95% interval over families]" if ci is not None else ""),
                     f"{v:.3f}" + (f" [{ci[0]:.3f}-{ci[1]:.3f}]" if ci is not None else ""), "spectrum.tsv")
                x += 1
            x += 0.5
        x = g * 6.6
        a.text(x + 2.5, 1.0, f"at {site}", ha="center", va="bottom", transform=a.get_xaxis_transform())
        a.text(x + 0.5, -0.06, words[small], ha="center", va="top", fontsize=6.5, transform=a.get_xaxis_transform())
        a.text(x + 3.5, -0.06, words[large], ha="center", va="top", fontsize=6.5, transform=a.get_xaxis_transform(),
               color=INK if len(tab[large]["fam"]) else MID)
    a.set_yscale("log", base=2)
    powers = range(math.floor(math.log2(min(seen) / 1.1)), math.ceil(math.log2(max(seen) * 1.1)) + 1)
    a.set(xlim=(-0.7, 12.3), xticks=[], ylim=(2.0 ** min(powers[0], -1), 2.0 ** max(powers[-1], 2)),
          yticks=[2.0 ** p for p in powers])
    a.set_yticklabels([f"{2 ** p}×" if p >= 0 else {-1: "½×", -2: "¼×"}.get(p, f"1/{2 ** -p}×") for p in powers])
    for x, low, high in whiskers:                          # an interval that reaches 0 runs off the log axis
        whisker(a, x, max(low, a.get_ylim()[0]), high, half=0.16)
    a.minorticks_off()
    a.spines["bottom"].set_visible(False)
    a.set_ylabel("C>T rate relative\nto CHH sites", labelpad=2, linespacing=1.1)
    text(xd + wd / 2, yc + 2 + d_h + 5.6, "copies per family", ha="center")
    if len(tab[large]["fam"]):
        cv.add_patch(Rectangle((xd, yc + 2 + d_h + 8.1), 2.2, 2.2, fc=OLD, ec=BORN, lw=0.6))
        text(xd + 3.4, yc + 2 + d_h + 9.2, "plus distant inherited", fontsize=6.5)
    note("D", f"families of {large} copies", len(tab[large]["fam"]), "groups.tsv")

    # ---- E: what was called ------------------------------------------------ #
    ye = yc + 2 + d_h + 16.0
    letter("E", xd - 20, ye - 3.5)
    xe, we = xd, wd
    calls = collections.Counter()
    for r in run["summary"]:
        calls[(r["group_size"], "SNPs" if r["type"] == "snp" else "indels", r["timing"], r["note"] != ".")] += int(r["n"])
        note("E", f"families of {r['group_size']} copies, {r['timing']}, note {r['note']}, {r['type']}", r["n"], "summary.tsv")
    y = ye
    for size in (small, large):
        text(xe, y, f"families of {words[size]} copies", fontsize=6.5, color=GRAY)
        for kind in ("SNPs", "indels"):
            y += 3.9
            total = sum(v for key, v in calls.items() if key[:2] == (size, kind))
            text(xe - 1.5, y, kind, ha="right", fontsize=6.5)
            text(xe - 9.5, y, f"{total:,}", ha="right", fontsize=6.5, color=GRAY)
            at = xe
            for t in TIMINGS:
                for noted in (False, True):
                    w = we * calls[(size, kind, t, noted)] / total if total else 0
                    cv.add_patch(Rectangle((at, y - 1.5), w, 3.0, fc=HUE[t], ec="white" if noted else "none", lw=0,
                                           hatch="//////" if noted else None))
                    at += w
            if not total:
                cv.add_patch(Rectangle((xe, y - 1.5), we, 3.0, fc="none", ec=MID, lw=0.4))
        y += 5.2
    cv.add_patch(Rectangle((xe, y - 2.2), 3.2, 2.2, fc=GRAY, ec="white", lw=0, hatch="//////"))
    text(xe + 4.4, y - 1.1, "call with a note", fontsize=6.5)

    return fig, plt, ratios, images


# --------------------------------------------------------------------------- #
# The legend page.
# --------------------------------------------------------------------------- #
def legend_text(run, fam, tab, ratios, script):
    small, large = run["sizes"]
    sm, n, k = small.replace("-", "–"), len(fam["order"]), fam["rows"][1] - fam["rows"][0]
    group = run["groups"][fam["id"]]
    spec = run["spectrum"]

    def ratio(block, site, less_twice=False):
        """C>T per site over C>T per CHH site, small families, from spectrum.tsv."""
        r = []
        for s in (site, "CHH"):
            v = spec[(small, "C>T" + s)]
            r.append((v[block] - (v["double_hits_expected"] if less_twice else 0)) / v["sites"] if v["sites"] else math.nan)
        return r[0] / r[1] if r[1] else math.nan

    after, born, left = ratio("post", "CG"), ratio("private", "CG"), ratio("private", "CG", True)
    cg = spec[(small, "C>TCG")]
    for name, v in (("after insertion", after), ("born with the copy", born),
                    ("born with the copy, double hits expected taken off", left)):
        note("legend", f"families of {small} copies, {name}: C>T per CG site over C>T per CHH site", f"{v:.3f}", "spectrum.tsv")
    for name, v in (("after insertion", ratio("post", "CHG")), ("born with the copy", ratio("private", "CHG"))):
        note("legend", f"families of {small} copies, {name}: C>T per CHG site over C>T per CHH site", f"{v:.3f}", "spectrum.tsv")
    note("legend", f"families of {small} copies, born-with C>T at CG expected from double hits",
         f"{cg['double_hits_expected']:.0f} of {cg['private']:.0f}", "spectrum.tsv")

    def span(block, words="95% interval "):
        ci = ratios.get((small, "CG", block, None), (0, None))[1]
        return f" ({words}{ci[0]:.2f}–{ci[1]:.2f})" if ci is not None and all(map(math.isfinite, ci)) else ""

    if math.isfinite(after) and math.isfinite(born):
        head = (f"**In families of {sm} copies, C>T is {after:.2f} times{span(1)} as frequent at CG sites as at CHH sites "
                f"among changes that arose after insertion, and {born:.2f} times{span(0, '')} among changes the copies were "
                "born with.** A change in one "
                "LTR of a copy arose after it inserted, and a change in both LTRs was already there. CG and CHG are the sites "
                "plants methylate most, and a methylated C decays to T.")
    else:
        head = (f"**This run has too few changes in families of {sm} copies to compare the two spectra.** A change in one LTR "
                "of a copy arose after it inserted, and a change in both LTRs was already there.")
    hidden = sum(fam["hidden"].values())
    kinds = {m["type"] for m in fam["marks"]} - {"snp"}
    label = group["classification"] if group["classification"] not in (".", "") else "unclassified"
    a = (f"**A** One family ({fam['id']}, {label}), {n} copies, one row each, with the 5′ and 3′ LTR side by side on the "
         "family's consensus. Every change is a mark in the color of its timing. A change the copy was born with sits at the "
         "same place in both LTRs, a change after insertion sits in one, and inherited changes line up across copies. Tall "
         "ticks are C>T at CG or CHG" + (" and triangles are indels" if kinds else "")
         + (", and gray marks could not be timed" if any(m["timing"] == "ambiguous" for m in fam["marks"]) else "")
         + ". Rows are sorted by the number of changes after insertion, counted in the bars."
         + (" Open rows are copies whose LTRs cover only part of the consensus." if fam["short"] else "")
         + (f" Not drawn: {hidden:,} change{'s' * (hidden != 1)} whose LTR or position on the consensus is not known."
            if hidden else ""))
    lo, hi = fam["window"]
    block = [m for m in fam["marks"] if m["element"] in fam["order"][fam["rows"][0]:fam["rows"][1]]
             and lo - m["n"] < m["pos"] <= hi]
    zoomed = {m["type"] for m in block} - {"snp"}
    b = (f"**B** The boxed stretch of A base by base, for {'all' if k == n else k} {'copies' if k > 1 else 'copy'}, the 5′ LTR "
         "above the 3′ LTR. The letters are the consensus with the changes of that copy written in, so a pair of blue letters "
         "is a change the copy was born with and a single orange letter a change after insertion."
         + (" A dash is a deleted base and a triangle an insertion." if zoomed else "")
         + (" Gray boxes mark a difference between the two LTRs for which it is not known which one changed."
            if any(m["ltr"] == "." for m in block) else ""))
    twice = cg["double_hits_expected"] / cg["private"] if cg["private"] else math.nan
    c = (f"**C** Top, SNPs per 1,000 sites for each kind of change in the {len(tab[small]['fam']):,} families of {sm} copies. "
         "A black line is the rate a C at CG or CHG would have if it mutated like a C at CHH. The hatched top of a blue bar is "
         "the part expected from the same mutation hitting both LTRs, judged from each copy's changes in one LTR"
         + (f" ({100 * twice:.0f}% of the born-with C>T at CG, which leaves {left:.2f} times the CHH rate)" if math.isfinite(left) else "")
         + ". Below, every family is a row, with the share of its born-with (left) and after-insertion (right) SNPs in each "
         "kind. A gray cell is a family with no SNP of that timing. The direction of a change rests on the state most copies "
         "have, so some changes are read backward, T>C most often.")
    if len(tab[large]["fam"]):
        lower, upper = (ratios.get((large, "CG", 0, e), (math.nan, None))[0] for e in (None, 2))
        d = (f"**D** C>T per CG or CHG site relative to CHH sites (dashed line, no difference), by family size. In the "
             f"{len(tab[large]['fam']):,} families of more than {run['small'][1]} copies, a born-with change at a site that "
             "mutates often is usually found in another copy too and is then called inherited, which biases the blue bar "
             f"({lower:.2f} at CG). The pale bar also counts the inherited changes that no near relative shares, the most "
             f"that could be such miscalled changes ({upper:.2f}). Compare the two timings in the small families only.")
    else:
        d = (f"**D** C>T per CG or CHG site relative to CHH sites (dashed line, no difference). This run has no family of "
             f"more than {run['small'][1]} copies, in which the born-with class would be biased.")
    untimed = any(r["timing"] == "ambiguous" and int(r["n"]) for r in run["summary"])
    e = ("**E** All calls of the run by timing, as shares of the SNPs and of the indels."
         + (" Gray calls could not be timed." if untimed else "") + " Hatched parts carry a note, for "
         "example that the direction of the change is not known."
         + (" Whiskers in C and D are 95% intervals from resampling families." if tab[small]["boot"] else ""))
    last = f"Analysis: {socket.gethostname()}:{run['dir']} · Script: {script} · {date.today().isoformat()}"
    return [head, a, b, c, d, e, last]


def legend_page(plt, paragraphs, sans):
    """A page as wide as the figure: 10 pt, ragged right, height fitted to the text."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextPath
    size, width, lead = 10, (W - 16) / 25.4 * 72, 13.2
    props = {k: FontProperties(family=sans, size=size, **v)
             for k, v in (("", {}), ("*", {"style": "italic"}), ("**", {"weight": "bold"}))}
    cache = {}

    def measure(s, style):
        if (s, style) not in cache:                        # a trailing bar keeps the spaces in the measure
            f = lambda x: TextPath((0, 0), x, prop=props[style]).get_extents().x1   # noqa: E731
            cache[(s, style)] = f(s + "|") - f("|")
        return cache[(s, style)]

    placed, y = [], 0
    for par in paragraphs:
        words, style = [], ""
        for piece in re.split(r"(\*\*|\*)", par):
            if piece in ("*", "**"):
                style = "" if style else piece
            else:
                words += [(w, style) for w in re.findall(r"\S+\s*|\s+", piece)]
        x, runs = 0, []
        for w, s in words:
            if x and x + measure(w.rstrip(), s) > width:
                y, x = y + lead, 0
                w = w.lstrip()
            if runs and runs[-1][3] == s and runs[-1][1] == y:
                runs[-1][2] += w
            else:
                runs.append([x, y, w, s])
            x += measure(w, s)
        placed += runs
        y += lead + 5
    height = y + 34
    page = plt.figure(figsize=(W / 25.4, height / 72))
    for x, yy, s, style in placed:
        page.text((x + 8 / 25.4 * 72) / (W / 25.4 * 72), 1 - (yy + 28) / height, s.rstrip(), fontproperties=props[style],
                  color=INK)
    return page


# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="ltrvar_plot.py", description="Draw the figure of an ltrvar run: one family with every change timed, a "
        "stretch of it at base pairs, and the spectra of the changes copies are born with and gain after insertion.")
    ap.add_argument("outdir", metavar="OUTDIR", help="output directory of ltrvar.py (variants.tsv, elements.tsv, "
                    "groups.tsv, consensus.fa, summary.tsv, spectrum.tsv)")
    ap.add_argument("-o", "--prefix", metavar="PREFIX", help="write PREFIX.pdf (figure, then legend page), PREFIX.png "
                    "(300 dpi) and PREFIX_numbers.tsv [OUTDIR/ltrvar_figure]")
    ap.add_argument("--family", metavar="ID", help="family (`group` of groups.tsv) to draw in panels A and B "
                    "[chosen by rule: a typical tight family of 12-20 copies]")
    ap.add_argument("-v", "--verbose", action="store_true", help="report progress and how the family was chosen")
    args = ap.parse_args(argv)
    t0 = time.time()
    say = (lambda s: print(f"ltrvar_plot: {s} ({time.time() - t0:.0f} s)", file=sys.stderr)) if args.verbose else (lambda s: None)
    try:
        import matplotlib as mpl
        mpl.use("Agg")
        import numpy as np
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError as err:
        die(f"matplotlib and numpy are needed ({err}); install them, e.g. `mamba install matplotlib`")
    prefix = args.prefix or os.path.join(args.outdir, "ltrvar_figure")
    if not os.path.isdir(os.path.dirname(os.path.abspath(prefix))):
        die(f"no such directory for the output: {os.path.dirname(os.path.abspath(prefix))}")
    print(f"ltrvar_plot: reading {args.outdir}", file=sys.stderr)
    del NUMBERS[:]
    run = load(args.outdir)
    family, screen = choose_family(run, args.family)
    for label, value in screen:
        say(f"family screen: {label}: {value}")
        note("A", f"screen: {label}", value, "groups.tsv, elements.tsv, consensus.fa")
    group = run["groups"][family]
    note("A", "family drawn", f"{family}, level {group['level']}, {group['classification']}, {group['copies']} copies, "
         f"consensus {group['consensus_length']} bp, classification votes {group.get('classification_votes', '.')}, "
         f"strand votes {group.get('strand_votes', '.')}", "groups.tsv")
    say(f"family {family}: {group['copies']} copies, consensus {group['consensus_length']} bp")
    counts, rows = stream(run, family, say)
    tab = tabulate(run, counts, np)
    for (size, kind), v in run["spectrum"].items():
        for column, x in v.items():
            note("spectrum", f"families of {size} copies, {kind[:3]} at {'T' if kind[3:] == '.' else kind[3:]}: {column}",
                 f"{x:g}" if column != "double_hits_expected" else f"{x:.3f}", "spectrum.tsv")
    fam = family_data(run, family, rows, np)
    say(f"panel B: rows {fam['rows'][0] + 1}-{fam['rows'][1]}, positions {fam['window'][0]}-{fam['window'][1]}")
    sans, mono = setup(mpl)
    fig, plt, ratios, images = draw(run, fam, tab, mono)
    paragraphs = legend_text(run, fam, tab, ratios, os.path.basename(__file__))
    with open(prefix + "_numbers.tsv", "w") as fh:
        fh.write("panel\titem\tvalue\tsource\n")
        for r in NUMBERS:
            fh.write("\t".join(map(str, r)) + "\n")
    fig.savefig(prefix + ".png", dpi=300)                  # heatmap rows thinner than a pixel are averaged (see thin)
    for image, every_row in images:
        image.set_data(every_row)                          # in the PDF every family keeps its own row
    with PdfPages(prefix + ".pdf", metadata={"Title": os.path.basename(prefix), "Creator": "ltrvar_plot.py"}) as pdf:
        pdf.savefig(fig, dpi=300)
        pdf.savefig(legend_page(plt, paragraphs, sans))
    plt.close("all")
    print(f"ltrvar_plot: wrote {prefix}.pdf, .png and _numbers.tsv in {time.time() - t0:.0f} s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
