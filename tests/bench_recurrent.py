#!/usr/bin/env python3
"""Is the note `recurrent` given to hot sites, and only to them? (simulated families)

usage: bench_recurrent.py <workdir>
Every copy's two LTRs mutate after insertion (15 SNPs per copy and kb). At 20 planted sites one base change is
`fold` times as frequent as the other changes. Prints, per family size, the planted changes called `recurrent`
(with the share a Poisson calculation predicts) and the other changes called, per family. Then families with
no hot site: how many get any call (the rule aims at no more than 5%), also where every CG is ten times as
mutable (C>T), because a kind of change that is fast as a whole is not recurrent. Takes about five minutes.
"""
import contextlib
import csv
import io
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ltrvar   # noqa: E402
import simfam   # noqa: E402

LENGTH, PER_COPY, PLANTED = 1000, 15.0, 20


def poisson(rng, mean):
    n, p, limit = 0, rng.random(), math.exp(-mean)
    while p > limit:
        n += 1
        p *= rng.random()
    return n


def simulate(seed, copies, fold):
    rng = random.Random(seed)
    ltr = "".join(b for b, _ in simfam.founder(rng, LENGTH))
    changes = [(i, b) for i in range(LENGTH) for b in "ACGT" if b != ltr[i]]
    planted = set(rng.sample(changes, PLANTED)) if fold > 1 else set()
    weights = [fold if c in planted else 1.0 for c in changes]
    records, coords = {}, {}
    for c in range(copies):
        pair = []
        for _ in range(2):
            seq = list(ltr)
            for i, b in rng.choices(changes, weights, k=poisson(rng, PER_COPY * LENGTH / 1000 / 2)):
                seq[i] = b
            pair.append("".join(seq))
        name = f"chr1:{10000 * c + 1}-{10000 * c + 2200}#LTR/sim"
        records[name] = pair[0] + "".join(rng.choice("ACGT") for _ in range(200)) + pair[1]
        coords[name] = (1, LENGTH, LENGTH + 201, 2 * LENGTH + 200)
    return records, coords, {(i + 1, ltr[i], b) for i, b in planted}


def called(d, records, coords):
    paths = simfam.write(d, records, coords)
    with contextlib.redirect_stderr(io.StringIO()):
        ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", os.path.join(d, "out")])
    with open(os.path.join(d, "out", "variants.tsv")) as fh:
        return {(int(r["cons_pos"]), r["old"], r["new"]) for r in csv.DictReader(fh, delimiter="\t")
                if r["note"] == "recurrent" and r["type"] == "snp"}


def predicted(copies, fold):
    mean = PER_COPY / 1000 / 3 * copies                    # hits expected at an ordinary change
    need = next(k for k in range(2, 10 ** 6) if ltrvar.poisson_tail(k, mean) < ltrvar.RECURRENT_LEVEL / (5 * LENGTH))
    return ltrvar.poisson_tail(need, fold * mean)


def main():
    work = sys.argv[1]
    print("copies\tfold\tfamilies\tplanted\tplanted_called\tpredicted\tother_changes_called_per_family")
    for copies, families in ((60, 12), (200, 8), (1000, 3)):
        for fold in (4, 10):
            planted = hit = other = 0
            for seed in range(families):
                records, coords, truth = simulate(1000 * copies + 10 * fold + seed, copies, fold)
                got = called(os.path.join(work, f"{copies}_{fold}_{seed}"), records, coords)
                planted += len(truth)
                hit += len(got & truth)
                other += len(got - truth)
            print(f"{copies}\t{fold}\t{families}\t{planted}\t{hit / planted:.2f}\t{predicted(copies, fold):.2f}\t"
                  f"{other / families:.2f}")
            sys.stdout.flush()
    print("copies\thot_sites\tfamilies\tfamilies_with_a_call\tchanges_called")
    for copies, families in ((60, 300), (200, 100), (600, 30)):
        with_call = calls = 0
        for seed in range(families):
            records, coords, _ = simulate(77000 + 1000 * copies + seed, copies, 1)
            got = called(os.path.join(work, f"none_{copies}_{seed}"), records, coords)
            with_call += bool(got)
            calls += len(got)
        print(f"{copies}\tnone\t{families}\t{with_call}\t{calls}")
        sys.stdout.flush()
    for copies, families in ((200, 20), (1000, 4)):
        with_call = calls = 0
        for seed in range(families):
            rec, coords, *_ = simfam.simulate(seed=seed, copies=copies, length=LENGTH, sublineages=0, private_snp=0,
                                              private_indel=0, post_snp=PER_COPY, post_indel=0, hot_after=10)
            got = called(os.path.join(work, f"cg_{copies}_{seed}"), rec, coords)
            with_call += bool(got)
            calls += len(got)
        print(f"{copies}\tnone, every CG 10x\t{families}\t{with_call}\t{calls}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
