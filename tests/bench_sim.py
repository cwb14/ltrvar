#!/usr/bin/env python3
"""Recall and precision of each timing on simulated families (see simfam.py).

usage: bench_sim.py <workdir>
"""
import contextlib
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ltrvar   # noqa: E402
import simfam   # noqa: E402

SCENARIOS = {
    "60 copies": dict(seed=1, copies=60, length=800),
    "400 copies": dict(seed=2, copies=400, length=1200),
    "3 copies": dict(seed=3, copies=3, length=800, sublineages=0),
    "5 copies": dict(seed=4, copies=5, length=800, sublineages=1),
    "old (4% LTR divergence)": dict(seed=5, copies=80, length=1000, post_snp=40, post_indel=8),
    "diverged sublineages (5%)": dict(seed=6, copies=80, length=1000, lineage_snp=50, lineage_indel=8,
                                      post_snp=10, post_indel=2),
    "young burst": dict(seed=7, copies=80, length=1000, post_snp=0.3, post_indel=0.1, private_snp=0.3,
                        private_indel=0.05),
}


def main():
    work = sys.argv[1]
    print("scenario\tkind\ttiming\ttruth\trecall\tprecision")
    for tag, kw in SCENARIOS.items():
        rec, coords, tsnp, tindel, strands = simfam.simulate(**kw)
        d = os.path.join(work, tag.split()[0] + str(kw["seed"]))
        paths = simfam.write(d, rec, coords, strands)
        with contextlib.redirect_stderr(io.StringIO()):
            ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", os.path.join(d, "out")])
        for (kind, timing), (n, recall, precision) in simfam.score(os.path.join(d, "out", "variants.tsv"),
                                                                   tsnp, tindel).items():
            print(f"{tag}\t{kind}\t{timing}\t{n}\t{recall:.3f}\t{precision:.3f}")


if __name__ == "__main__":
    main()
