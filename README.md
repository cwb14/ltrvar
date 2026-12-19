# ltrvar

Finds every SNP and indel in the LTRs of LTR retrotransposon (LTR-RT) copies and says when each one arose:
before the copy inserted, or after.

The two LTRs of a copy are identical at insertion, and its relatives show what came before. So a change in
**one LTR** arose after insertion, and a change in **both LTRs** was already there when the copy inserted.

| `timing` | where the change is | meaning |
|---|---|---|
| `inherited` | both LTRs of this copy and of another copy | older than the copy |
| `private` | both LTRs of this copy, of no other copy | born with the copy, not shared with any relative |
| `post` | one LTR only | arose after insertion |
| `ambiguous` | cannot be timed | too few relatives there, or the other LTR is missing |

## Install

```bash
git clone https://github.com/cwb14/ltrvar.git
cd ltrvar
mamba env create -f environment.yml
mamba activate ltrvar
```

## Try it

32 *Arabidopsis thaliana* copies from five families, in about a second:

```bash
python ltrvar.py example/elements.fa example/elements.tsv \
    -c example/elements.consensus_id0.90_cluster.tsv \
    -c example/elements.consensus_id0.75_cluster.tsv \
    -s example/strand.tsv -o out
```

It finds 598 changes: 132 inherited, 127 private, 337 post and 2 ambiguous.

## Run it on your genome

You need a FASTA of intact LTR-RTs. [Kmer2LTR](https://github.com/cwb14/Kmer2LTR) (1.1.0 or later) finds their LTRs and
families, and `ltrvar` does the rest:

```bash
Kmer2LTR elements.fa -o elements.tsv --ltr-cluster -t 16
python ltrvar.py elements.fa elements.tsv \
    -c elements.consensus_id0.90_cluster.tsv \
    -c elements.consensus_id0.75_cluster.tsv -o out -t 16
```

- `-c`: family tables, tightest first. Each copy is compared with the tightest family that holds at least three
  copies. Copies without two relatives are listed but not called.
- `-s` (optional): a table of element name and `+` or `-`, the coding strand of each FASTA record. It makes `5p`
  and `3p` the true 5' and 3' LTR. If you used [LTR_peel](https://github.com/cwb14/LTR_peel), elements of known strand are
  already written on their coding strand, so give those `+`, whatever the strand in the GFF3.

Maize (127,165 elements) takes 3–7 minutes and 2.3 GB with 32–48 processes.

## Output

| file | one row per | holds |
|---|---|---|
| `variants.tsv` | change per copy | which LTR, old and new state, timing, note, how many other copies have it, sequence context, position in the element |
| `elements.tsv` | copy | its family, sites compared, number of changes of each timing |
| `groups.tsv` | family | size, consensus length, strand agreement |
| `consensus.fa` | family | consensus LTR |

In `variants.tsv`, `old` and `new` are the states before and after the change, and `pos_5p` and `pos_3p` say where it is
in the element. A `note` of `.` is a plain call.

All positions are 1-based. `context` is the five bases around a SNP, or for an indel the number of bases it can
slide (repeat slippage or microhomology).

| `note` | meaning |
|---|---|
| `recurrent` | another copy has the same change, but not in a way that looks inherited: usually a repeated mutation |
| `nested` | the change sits on top of an older, inherited one |
| `overwritten` | an inherited change now seen in one LTR only, because the other LTR changed again |
| `tied` | at least half the copies have the change, so which state is the old one is not known |
| `unpolarized` | the LTRs differ, but the relatives do not say which state is old |
| `outside` | in an end of the LTR that no relative reaches |
| `unpaired`, `few_relatives` | why an `ambiguous` change could not be timed |

## How well it works

**Same insertion in two maize lines.** 51,202 B73 copies were compared with the same insertion in B97.

| B73 call | SNPs | in B97 |
|---|---|---|
| inherited | 3,037,106 | 99.7% in both LTRs |
| private | 86,503 | 99.4% in both LTRs |
| post | 159,687 | 91.3% in the same LTR; 8.1% absent, with B97 showing the old state; 0.2% show the direction was backward |

This shows the calls are real changes and tests their direction. It cannot prove that a `private` change was there
at insertion, because most `post` changes are also older than the split of the two lines.

**Positions.** Every reported position (27 million, three genomes) lies in its element and holds the reported base.

**Against Kmer2LTR's own count of LTR-to-LTR SNPs** (maize): 97% of the total, the same number in 88% of copies.

**Simulated families** (`tests/bench_sim.py`), recall / precision for SNPs:

| family | inherited | private | post |
|---|---|---|---|
| 60 copies | .99 / .98 | .96 / .97 | 1.00 / 1.00 |
| 400 copies | 1.00 / .98 | .93 / .99 | .99 / 1.00 |
| old copies, 4% LTR divergence | .95 / .96 | .94 / .84 | .96 / .98 |
| sublineages 5% apart | .95 / .97 | .94 / .88 | .98 / .98 |

Indels do about as well, except `private` indels in old copies (.68 / .85).

## Where it goes wrong

- **Old copies.** The same mutation hitting both LTRs looks `private`.
- **Large families.** A change at a mutation hotspot is nearly always in some other copy too, so it is called
  `inherited`. Compare mutation types between timings only in families of up to about 20 copies.
- **Direction.** The state most copies of the family have is taken as the old one. Where at least half have the
  change, the call is noted `tied` and the direction is unknown. A common C>T read
  backward looks like the rarer T>C: of the B73-only `post` calls B97 can judge, 4% of CG C>T are backward but 31%
  of T>C.
- **Diverged LTR pairs** (below about 93% identity). Some SNPs are placed as indels instead, so SNP counts run low.

## Next step
Variation of internal regions - we wont have the power thats offered from the two repetitive LTRs, but we can still compare them to the family consensus to classify internal indels and SNPs.

## Tests

```bash
pytest tests
```

## Citation

`ltrvar` has no paper of its own yet, so please cite this repository. It runs on Kmer2LTR's output, so please also cite
the paper Kmer2LTR was published in:

> Benson CW, Chen TH, Thomson SJ, Deng CH, Ou S. PrinTE: a forward simulation framework for studying the role of
> transposable elements in genome expansion and contraction. *Nature Communications* 17, 11126 (2026).
> https://doi.org/10.1038/s41467-026-78884-0

## License

GNU General Public License v3. See `LICENSE`.

Copyright (c) 2026 Chris Benson.
