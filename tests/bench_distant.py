#!/usr/bin/env python3
"""What does the note `distant` buy, and what does it cost? (simulated families, see simfam.py)

usage: bench_distant.py <workdir>
`distant` marks an `inherited` change that none of the copy's 19 nearest relatives has in both LTRs. Counting
such changes as `private` is compared with leaving them `inherited`:
  hotspot  families without sublineages; changes a copy is born with have, or lack, a 10x excess of C>T at CG.
           Prints C>T per CG site over C>T per other C site.
  timing   recall / precision of `private` SNPs, in families with sublineages
  mosaic   the same where 10% or 30% of copies are recombinants of two sublineages
"""
import collections
import contextlib
import csv
import io
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ltrvar   # noqa: E402
import simfam   # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")
RULES = ("as called", "distant counted as private")


def call(d, rec, coords):
    paths = simfam.write(d, rec, coords)
    with contextlib.redirect_stderr(io.StringIO()):
        ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", os.path.join(d, "out")])
    with open(os.path.join(d, "out", "variants.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows, open(os.path.join(d, "out", "consensus.fa")).read().split("\n")[1]


def timing(row, rule):
    return "private" if rule == RULES[1] and row["note"] == "distant" else row["timing"]


def private_score(rows, truth, rule):
    """(true private SNP bases, recall, precision) of the SNPs called `private`."""
    want = {k for k, v in truth.items() if v == "private"}
    called = [[(r["element"], int(r[c])) for c in ("pos_5p", "pos_3p") if r[c] != "."]
              for r in rows if r["type"] == "snp" and timing(r, rule) == "private"]
    found = {k for keys in called for k in keys} & want
    return len(want), len(found) / max(len(want), 1), sum(any(k in want for k in keys) for keys in called) / max(len(called), 1)


def poisson(rng, mean):
    n, p, limit = 0, rng.random(), 2.718281828 ** -mean
    while p > limit:
        n += 1
        p *= rng.random()
    return n


def simulate_mosaic(seed, copies, length, sublineages, lineage_snp, share):
    """SNPs only. A `share` of copies are born from the left part of one sublineage's LTR and the right part of
    another's; what they took from either stays `inherited` in the truth."""
    rng = random.Random(seed)
    root = simfam.founder(rng, length)
    lineages = [simfam.mutate(rng, root, lineage_snp, 0, ("inherited", k), []) for k in range(sublineages)]
    records, coords, truth = {}, {}, {}
    for c in range(copies):
        name = f"chr1:{1000 * c + 1}-{1000 * c + 900}#LTR/sim"
        k = rng.randrange(sublineages)
        src = lineages[k]
        if rng.random() < share:
            cut = rng.randrange(length // 4, 3 * length // 4)
            src = src[:cut] + lineages[rng.choice([j for j in range(sublineages) if j != k])][cut:]
        born = simfam.mutate(rng, src, poisson(rng, 1.0), 0, ("private", c), [])
        pair = [simfam.mutate(rng, born, poisson(rng, 2.0), 0, ("post", c, side), []) for side in ("5p", "3p")]
        tagged = pair[0] + [[b, None] for b in simfam._random_seq(rng, 200)] + pair[1]
        records[name] = "".join(b for b, _ in tagged)
        coords[name] = (1, len(pair[0]), len(tagged) - len(pair[1]) + 1, len(tagged))
        for i, (_, tag) in enumerate(tagged, start=1):
            if tag is not None and tag[-2] == "snp":
                truth[(name, i)] = tag[0]
    return records, coords, truth


def main():
    work = sys.argv[1]
    print("test\tscenario\tclass\tSNPs\tvalue")
    total = 1200                                           # copies simulated for every family size
    for size in (20, 60, 200):
        for tag, kw in (("born with a 10x excess", dict(hot_before=10)), ("born without excess", dict(hot_before=1))):
            sites, counts = collections.Counter(), collections.defaultdict(collections.Counter)
            for seed in range(total // size):
                rec, coords, _, _, _ = simfam.simulate(seed=seed, copies=size, length=1000, post_snp=10, private_snp=3,
                                                       sublineages=0, post_indel=0.5, private_indel=0.1, hot_after=10, **kw)
                rows, cons = call(os.path.join(work, f"hot_{size}_{kw['hot_before']}", str(seed)), rec, coords)
                for s in (cons, cons.translate(COMP)[::-1]):
                    for i in range(len(s) - 1):
                        if s[i] == "C":
                            sites["cg" if s[i + 1] == "G" else "other"] += 1
                for r in rows:
                    if r["change"] == "C>T" and r["site"] != "NA":
                        where = "cg" if r["site"] == "CG" else "other"
                        counts[r["timing"]][where] += 1
                        if r["timing"] == "private" or r["note"] == "distant":
                            counts["private + distant"][where] += 1
            for cls in ("post", "private", "private + distant"):
                c = counts[cls]
                value = (c["cg"] / sites["cg"]) / max(c["other"] / sites["other"], 1e-12)
                print(f"hotspot: C>T at CG over other C\t{tag}, {size} copies\t{cls}\t{c['cg'] + c['other']}\t{value:.2f}")
            sys.stdout.flush()
    scenarios = {"4 sublineages, 400 copies": dict(seed=2, copies=400, length=1200),
                 "old copies (4% LTR divergence), 80 copies": dict(seed=5, copies=80, length=1000, post_snp=40, post_indel=8),
                 "20 sublineages of 20 copies": dict(seed=11, copies=420, length=1000, sublineages=20, lineage_snp=2, lineage_indel=0),
                 "100 sublineages of 4 copies, one marker each": dict(seed=12, copies=404, length=1000, sublineages=100,
                                                                      lineage_snp=1, lineage_indel=0)}
    for n, (tag, kw) in enumerate(scenarios.items()):
        rec, coords, truth, _, _ = simfam.simulate(**kw)
        rows, _ = call(os.path.join(work, f"timing_{n}"), rec, coords)
        for rule in RULES:
            want, recall, precision = private_score(rows, truth, rule)
            print(f"timing: private recall / precision\t{tag}\t{rule}\t{want}\t{recall:.3f} / {precision:.3f}")
    for share in (0.0, 0.1, 0.3):
        rec, coords, truth = simulate_mosaic(seed=31, copies=400, length=1000, sublineages=8, lineage_snp=8, share=share)
        rows, _ = call(os.path.join(work, f"mosaic_{share}"), rec, coords)
        for rule in RULES:
            want, recall, precision = private_score(rows, truth, rule)
            print(f"mosaic: private recall / precision\t8 sublineages, 400 copies, {share:.0%} recombinant\t{rule}\t{want}\t"
                  f"{recall:.3f} / {precision:.3f}")


if __name__ == "__main__":
    main()
