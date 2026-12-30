#!/usr/bin/env python3
"""Does the caller keep or distort a methylation signature in each timing?

usage: bench_hotspot.py <workdir>
Families are simulated with CG sites mutating (C>T) `hot` times as fast as other
sites, either both before and after insertion, or after insertion only. Prints
the C>T rate at CG sites relative to other C sites, in the truth and in the calls.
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


def ratio(counts, sites):
    """C>T per CG site over C>T per other C site."""
    return (counts["cg"] / max(sites["cg"], 1)) / max(counts["other"] / max(sites["other"], 1), 1e-12)


def main():
    work = sys.argv[1]
    print("scenario\tseed\tclass\tSNPs\tCG_enrichment")
    for tag, kw in (("hot before and after", dict(hot_before=10, hot_after=10)),
                    ("hot after only", dict(hot_before=1, hot_after=10))):
        for seed in (1, 2, 3):
            rec, coords, tsnp, tindel, strands = simfam.simulate(seed=seed, copies=300, length=1000, post_snp=20,
                                                                 private_snp=2, lineage_snp=8, **kw)
            d = os.path.join(work, f"{tag.replace(' ', '_')}_{seed}")
            paths = simfam.write(d, rec, coords, strands)
            with contextlib.redirect_stderr(io.StringIO()):
                ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", os.path.join(d, "out")])
            cons = open(os.path.join(d, "out", "consensus.fa")).read().split("\n")[1]
            sites = collections.Counter()
            for s in (cons, cons.translate(COMP)[::-1]):
                for i in range(len(s) - 1):
                    if s[i] == "C":
                        sites["cg" if s[i + 1] == "G" else "other"] += 1
            counts = collections.defaultdict(collections.Counter)
            for r in csv.DictReader(open(os.path.join(d, "out", "variants.tsv")), delimiter="\t"):
                if r["type"] != "snp" or r["timing"] not in ("private", "post") or r["note"] not in (".", "recurrent", "maybe_backward"):
                    continue
                ctx, old, new = r["context"], r["old"], r["new"]
                if old in "AG":
                    ctx, old, new = ctx.translate(COMP)[::-1], old.translate(COMP), new.translate(COMP)
                if old == "C" and new == "T":
                    where = "cg" if ctx[3] == "G" else "other"
                    counts[r["timing"] + " all"][where] += 1
                    if r["note"] == ".":
                        counts[r["timing"] + " without a note"][where] += 1
            for cls in ("post all", "post without a note", "private all", "private without a note"):
                c = counts[cls]
                print(f"{tag}\t{seed}\t{cls}\t{c['cg'] + c['other']}\t{ratio(c, sites):.2f}")


if __name__ == "__main__":
    main()
