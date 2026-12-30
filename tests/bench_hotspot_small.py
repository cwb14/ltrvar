#!/usr/bin/env python3
"""As bench_hotspot.py, but many small families (so a change is rarely seen twice by chance).

usage: bench_hotspot_small.py <workdir> [copies per family] [families]
"""
import collections
import contextlib
import csv
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ltrvar   # noqa: E402
import simfam   # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")


def main():
    work = sys.argv[1]
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    families = int(sys.argv[3]) if len(sys.argv) > 3 else 150
    print("scenario\tclass\tSNPs\tC>T at CG\tC>T elsewhere\tCG_enrichment")
    for tag, kw in (("hot before and after", dict(hot_before=10, hot_after=10)),
                    ("hot after only", dict(hot_before=1, hot_after=10))):
        counts, sites, total = collections.defaultdict(collections.Counter), collections.Counter(), collections.Counter()
        for seed in range(families):
            rec, coords, _, _, strands = simfam.simulate(seed=seed, copies=size, length=1000, post_snp=10, private_snp=3,
                                                         sublineages=0, post_indel=0.5, private_indel=0.1, **kw)
            d = os.path.join(work, f"{tag.replace(' ', '_')}_{size}", str(seed))
            paths = simfam.write(d, rec, coords, strands)
            with contextlib.redirect_stderr(io.StringIO()):
                ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", os.path.join(d, "out")])
            cons = open(os.path.join(d, "out", "consensus.fa")).read().split("\n")[1]
            for s in (cons, cons.translate(COMP)[::-1]):
                for i in range(len(s) - 1):
                    if s[i] == "C":
                        sites["cg" if s[i + 1] == "G" else "other"] += 1
            for r in csv.DictReader(open(os.path.join(d, "out", "variants.tsv")), delimiter="\t"):
                if r["type"] != "snp" or r["note"] not in (".", "recurrent", "maybe_backward"):
                    continue
                total[r["timing"]] += 1
                ctx, old, new = r["context"], r["old"], r["new"]
                if old in "AG":
                    ctx, old, new = ctx.translate(COMP)[::-1], old.translate(COMP), new.translate(COMP)
                if old == "C" and new == "T":
                    counts[r["timing"]]["cg" if ctx[3] == "G" else "other"] += 1
        for cls in ("post", "private", "inherited"):
            c = counts[cls]
            enrich = (c["cg"] / sites["cg"]) / max(c["other"] / sites["other"], 1e-12)
            print(f"{tag} ({size} copies)\t{cls}\t{total[cls]}\t{c['cg']}\t{c['other']}\t{enrich:.2f}")


if __name__ == "__main__":
    main()
