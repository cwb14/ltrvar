"""Simulated LTR retrotransposon family with mutations of known timing.

A founder LTR gives rise to sublineages (mutations shared by their copies:
inherited). Each copy is made from its sublineage's LTR with a few errors of
its own (in both LTRs: private), then each of its two LTRs mutates on its own
(post). Every base carries a tag saying which event last changed it, so the
truth is read off the final sequences.
"""
from __future__ import annotations

import random

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _random_seq(rng, n):
    return [rng.choice("ACGT") for _ in range(n)]


def founder(rng, length):
    """Random LTR with a few homopolymers and short tandem repeats in it."""
    seq = []
    while len(seq) < length:
        r = rng.random()
        if r < 0.03:
            seq.extend(rng.choice("ACGT") * rng.randint(4, 9))
        elif r < 0.05:
            seq.extend("".join(_random_seq(rng, rng.randint(2, 4))) * rng.randint(3, 5))
        else:
            seq.append(rng.choice("ACGT"))
    return [[b, None] for b in seq[:length]]


def _hot_snp(rng, seq, hot):
    """One SNP where C of a CG (either strand) is `hot` times as likely to be hit, and then turns to T."""
    weights = []
    for i, (b, _) in enumerate(seq):
        cg = (b == "C" and i + 1 < len(seq) and seq[i + 1][0] == "G") or (b == "G" and i > 0 and seq[i - 1][0] == "C")
        weights.append(hot if cg else 1.0)
    i = rng.choices(range(len(seq)), weights)[0]
    if weights[i] > 1 and rng.random() < (hot - 1) / hot:
        return i, "T" if seq[i][0] == "C" else "A"
    return i, rng.choice([b for b in "ACGT" if b != seq[i][0]])


def mutate(rng, seq, n_snp, n_indel, label, log, hot=1.0):
    """Apply SNPs and indels to a tagged sequence (list of [base, tag]).

    `label` is (timing, who); each event gets a tag (timing, who, serial).
    Indels are logged as (tag, kind, length). With `hot` > 1, SNPs follow a
    methylation-like process (see `_hot_snp`)."""
    seq = [list(x) for x in seq]
    for _ in range(n_snp):
        if hot > 1:
            i, new = _hot_snp(rng, seq, hot)
            seq[i][0] = new
        else:
            i = rng.randrange(len(seq))
            seq[i][0] = rng.choice([b for b in "ACGT" if b != seq[i][0]])
        seq[i][1] = (*label, "snp", rng.random())
    for _ in range(n_indel):
        n = 1
        while rng.random() < 0.6 and n < 30:
            n += 1
        i = rng.randrange(5, len(seq) - n - 5)
        tag = (*label, rng.random())
        if rng.random() < 0.6:
            del seq[i:i + n]
            log.append((tag, "del", n))
        else:
            if rng.random() < 0.5:                       # tandem duplication
                new = [seq[i + k][0] for k in range(n)]
            else:
                new = _random_seq(rng, n)
            seq[i:i] = [[b, (*label, "ins", tag[-1])] for b in new]
            log.append((tag, "ins", n))
    return seq


def _rc(seq):
    return [[COMP[b], tag] for b, tag in reversed(seq)]


def simulate(seed=1, copies=40, length=600, sublineages=4, lineage_snp=4, lineage_indel=1,
             private_snp=1.0, private_indel=0.3, post_snp=4.0, post_indel=1.0, internal=200, flip=0.5,
             hot_before=1.0, hot_after=1.0):
    """Returns (records, coords, truth_snp, truth_indel, strands).

    records     {name: sequence}; LTR + internal + LTR, on either strand
    coords      {name: (ltr5_start, ltr5_end, ltr3_start, ltr3_end)}, 1-based inclusive
    truth_snp   {(name, record position): timing}
    truth_indel {name: [(timing, kind, length), ...]}
    strands     {name: '+' or '-'}

    hot_before / hot_after: how many times more often the C of a CG mutates
    (to T) before and after insertion; 1 = no preference.
    """
    rng = random.Random(seed)
    root = founder(rng, length)
    lineages = [root]                                    # the founder's own copies carry nothing inherited
    lineage_log = [[]]
    for k in range(sublineages):
        log = []
        lineages.append(mutate(rng, root, lineage_snp, lineage_indel, ("inherited", k), log, hot_before))
        lineage_log.append(log)

    def poisson(mean):
        n, p, limit = 0, rng.random(), 2.718281828 ** -mean
        while p > limit:
            n += 1
            p *= rng.random()
        return n

    records, coords, truth_snp, truth_indel, strands = {}, {}, {}, {}, {}
    for c in range(copies):
        name = f"chr1:{1000 * c + 1}-{1000 * c + 900}#LTR/sim"
        k = c % len(lineages)
        log = list(lineage_log[k])
        born = mutate(rng, lineages[k], poisson(private_snp), poisson(private_indel), ("private", c), log, hot_before)
        pair = []
        for side in ("5p", "3p"):
            pair.append(mutate(rng, born, poisson(post_snp / 2), poisson(post_indel / 2), ("post", c, side), log, hot_after))
        tagged = pair[0] + [[b, None] for b in _random_seq(rng, internal)] + pair[1]
        n5, n3 = len(pair[0]), len(pair[1])
        strand = "+"
        if rng.random() < flip:
            tagged, strand = _rc(tagged), "-"
            n5, n3 = n3, n5
        records[name] = "".join(b for b, _ in tagged)
        coords[name] = (1, n5, len(tagged) - n3 + 1, len(tagged))
        strands[name] = strand
        for i, (_, tag) in enumerate(tagged, start=1):
            if tag is not None and tag[-2] == "snp":
                truth_snp[(name, i)] = tag[0]
        truth_indel[name] = [(tag[0], kind, n) for tag, kind, n in log]
    return records, coords, truth_snp, truth_indel, strands


def write(outdir, records, coords, strands=None, groups=None):
    """Write the FASTA, the Kmer2LTR-style table and one family table."""
    import os
    os.makedirs(outdir, exist_ok=True)
    paths = {k: os.path.join(outdir, v) for k, v in
             (("fasta", "elements.fa"), ("table", "elements.tsv"), ("clusters", "clusters.tsv"), ("strand", "strand.tsv"))}
    with open(paths["fasta"], "w") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n{seq}\n")
    with open(paths["table"], "w") as fh:
        fh.write("seq_id\tseq_len\tstatus\tltr5_start\tltr5_end\tltr3_start\tltr3_end\n")
        for name, c in coords.items():
            fh.write(f"{name}\t{len(records[name])}\tpass\t" + "\t".join(map(str, c)) + "\n")
    names = list(records)
    with open(paths["clusters"], "w") as fh:
        for group in (groups or [names]):
            for name in group:
                fh.write(f"{group[0]}\t{name}\n")
    with open(paths["strand"], "w") as fh:
        for name, s in (strands or {}).items():
            fh.write(f"{name}\t{s}\n")
    return paths


def score(variants_path, truth_snp, truth_indel):
    """Recall and precision of each timing, for SNPs and for indels.

    A called SNP is matched to the truth through its record position(s): it is
    right when a base it points to carries that timing in the truth. Indels are
    matched per element on (timing, kind, length)."""
    import collections
    called_snp, called_indel = collections.defaultdict(list), collections.defaultdict(list)
    with open(variants_path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(head, line.rstrip("\n").split("\t")))
            if row["type"] == "snp":
                called_snp[row["timing"]].append([(row["element"], int(row[c])) for c in ("pos_5p", "pos_3p")
                                                  if row[c] != "."])
            else:
                called_indel[row["element"]].append((row["timing"], row["type"], int(row["length"])))
    out = {}
    for timing in ("inherited", "private", "post"):
        truth = {k for k, v in truth_snp.items() if v == timing}
        right = [any(k in truth for k in keys) for keys in called_snp[timing]]
        found = {k for keys in called_snp[timing] for k in keys} & truth
        out[("snp", timing)] = (len(truth), len(found) / max(len(truth), 1), sum(right) / max(len(right), 1))
        n_truth = n_called = n_hit = 0
        for name in set(truth_indel) | set(called_indel):
            t = collections.Counter(x for x in truth_indel.get(name, []) if x[0] == timing)
            c = collections.Counter(x for x in called_indel.get(name, []) if x[0] == timing)
            n_truth += sum(t.values())
            n_called += sum(c.values())
            n_hit += sum((t & c).values())
        out[("indel", timing)] = (n_truth, n_hit / max(n_truth, 1), n_hit / max(n_called, 1))
    return out
