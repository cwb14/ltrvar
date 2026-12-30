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
- `-g` (optional): the genome FASTA the elements came from, not gzipped. It adds `variants.bed`, every change at
  its place in the genome, colored by timing for a genome browser. Element names must be `chrom:start-end` (1-based,
  both ends included), with or without a `#label` after it, as LTR_peel writes them. An element is placed by finding
  both of its LTRs in the genome at that interval, on either strand, so no strand table is needed. Elements whose
  LTRs are not there as written are left out.

Maize (127,165 elements) takes 7 to 8 minutes with 24 processes, and 2.5 GB (4.3 GB with `-g`).

## Output

| file | one row per | holds |
|---|---|---|
| `variants.tsv` | change per copy | which LTR, old and new state, kind of change, timing, note, how common it is in the family, position in the element |
| `elements.tsv` | copy | its family, sites compared, changes of each timing as counts and per site, its strand in the genome |
| `groups.tsv` | family | its Kmer2LTR representative and classification, size, consensus length, strand agreement |
| `summary.tsv` | timing, note and type | how many changes |
| `spectrum.tsv` | kind of SNP | how many a copy was born with and how many it gained after insertion |
| `consensus.fa` | family | consensus LTR |
| `variants.bed` | change per LTR | its place in the genome (with `-g`), sorted |

The columns of `variants.tsv` that need a word:

| column | meaning |
|---|---|
| `group`, `group_size` | the family the copy was compared in, and how many copies it has |
| `ltr` | `5p`, `3p` or `both`; `.` where it is not known which LTR changed |
| `cons_pos` | position in the consensus LTR of the family; `.` beyond its ends |
| `old`, `new` | state before and after the change, on the strand of the consensus |
| `change`, `site` | a SNP named on the pyrimidine strand (`C>T` includes G>A) and, for a C, its methylation context (`CG`, `CHG`, `CHH`; `NA` at the last bases of an LTR). `.` for indels and where the direction is not known |
| `pair_carriers` | other copies with the change in both LTRs |
| `single_carriers` | other copies with the change in one LTR |
| `other_copies` | other copies of the family that reach the site, with or without the change |
| `context` | the five bases around a SNP, the old state in the middle |
| `slide` | how many bases an indel can slide (repeat slippage or microhomology) |
| `pos_5p`, `pos_3p` | position in the element, in each LTR: a SNP's base, the first base of an insertion, the base before a deletion |

Positions in the tables are 1-based. A `note` of `.` is a plain call. The carrier columns are `NA` where a change
has no place on the consensus (`nested`, `unpolarized`, `outside`).

`spectrum.tsv` compares the SNPs a copy is born with (`private`) with those it gains after insertion (`post`), for
each kind of SNP. `sites` is how many positions of that kind one LTR offers, summed over copies, so a count divided
by `sites` is a rate per site. Calls noted `maybe_backward` are counted apart, in `post_maybe_backward`.
`double_hits_expected` is the part of `private` that chance alone explains (see below). Families of 3 to 20 copies
are kept apart from larger ones, in which `private` loses changes to `inherited`: there the born-with count lies
between `private` and `private` + `inherited_distant`.

<details>
<summary>The other columns</summary>

`elements.tsv`: `level` is the family table the copy's family came from (1 = the first `-c`). `orientation` is `-`
if the record is the reverse complement of the family consensus. `paired_sites` are the positions where the two
LTRs and the consensus can be compared, `outside_sites` those where only the two LTRs can. `identity` is that of
the longer LTR to the consensus. Then the changes of each timing as counts, and the SNPs per site (`post` over
paired and outside sites, the others over paired sites). `genome_strand` is the strand of the genome the copy's
changes are written on, `.` if it is not in `variants.bed`.

`groups.tsv`: `representative` and `classification` are those of Kmer2LTR and of the element names (with the
share of copies that agree), `copies_reported` the copies called in this family (the others were called in a
tighter one), `strand_votes` the copies of known strand that agree with the consensus.

`summary.tsv` and `spectrum.tsv`: `group_size` is the size class of the family, `3-20` or `21+`. The spectrum
counts SNPs of known direction only. A change shared by descent would be counted once for every copy that has it,
so of the `inherited` SNPs only those noted `distant` are in it (`inherited_distant`).

`variants.bed`: BED, so the start is 0-based and the end is not included. One line per LTR that has the change,
named `timing:old>new` (or `ins` or `del` and its length) and `:note`. Bases are written on the strand in column 6,
the strand of the family consensus. An insertion spans its bases, a deletion the two bases beside the gap.
Sorted by chromosome, in the order of the genome file, and start.

</details>

| `note` | meaning |
|---|---|
| `recurrent` | the same change is in one LTR of more copies than chance predicts from the family's own mutation rates: a site that mutates often. Below about 200 copies only very hot sites can be recognized |
| `maybe_backward` | a change in one LTR whose new state is in both LTRs of at least 5% of the other copies. The copy may have inserted with that state and changed back in the other LTR |
| `nested` | the change sits on top of an older, inherited one |
| `overwritten` | an inherited change now seen in one LTR only, because the other LTR changed again |
| `tied` | at least half the copies have the change, so which state is the old one is not known |
| `distant` | an `inherited` change, in a family of more than 20 copies, that none of the copy's 19 nearest relatives has (of those whose LTR reaches the site): a repeated mutation, or descent through a rare or recombinant lineage |
| `unpolarized` | the LTRs differ, but the relatives do not say which state is old |
| `outside` | in an end of the LTR that no relative reaches |
| `unpaired`, `few_relatives` | why an `ambiguous` change could not be timed |

## Figure

```bash
python ltrvar_plot.py out
```

draws `out/ltrvar_figure.pdf` (the figure and its legend) and `.png` from the tables: one typical family with
every change at its place in both LTRs, a stretch of it base by base, and the SNPs a copy is born with beside
those it gains after insertion, per site and for every family. `--family` chooses the family. Maize takes half a
minute.

## How well it works

**Same insertion in two maize lines.** 51,202 B73 copies were compared with the same insertion in B97.

| B73 call | SNPs | in B97 |
|---|---|---|
| inherited | 3,037,106 | 99.7% in both LTRs |
| private | 128,038 | 98.8% in both LTRs |
| post | 1,180,744 | 89.9% in the same LTR; 9.1% absent, with B97 showing the old state; 0.6% show the direction was backward |

This shows the calls are real changes and tests their direction. It cannot prove that a `private` change was there
at insertion, because most `post` changes are also older than the split of the two lines.

**Positions.** Every reported position (27 million, three genomes) lies in its element and holds the reported base.
An insertion's bases are at its position in 99.99% of 1.5 million cases in maize; the rest were changed again
later, or sit in a repeat one or more bases along. With `-g`, 119,802 of 127,165 maize elements were placed on the
genome (1,150 of 1,204 in *A. thaliana*), and the genome holds the reported base at all 17.9 million SNP positions
of known direction.

**Against Kmer2LTR's own count of LTR-to-LTR SNPs** (maize): 97% of the total, the same number in 88% of copies.

**Simulated families** (`tests/bench_sim.py`), recall / precision for SNPs:

| family | inherited | private | post |
|---|---|---|---|
| 60 copies | .99 / .98 | .96 / .97 | 1.00 / 1.00 |
| 400 copies | 1.00 / .98 | .93 / .99 | .99 / 1.00 |
| old copies, 4% LTR divergence | .95 / .96 | .94 / .84 | .96 / .98 |
| sublineages 5% apart | .95 / .97 | .94 / .88 | .98 / .98 |

Indels do about as well, except `private` indels in old copies (.68 / .85).

**The note `recurrent`** (`tests/bench_recurrent.py`). Of 20 planted changes that were 10 times as frequent as
others of their kind, 65% were found in families of 200 copies and all in families of 1,000, as chance
calculations predict; 5 of 430 simulated families without a hot site got a call. In maize, sites called from one
half of a family's copies were hit 2.5 to 9 times as often as others of their kind in the other half.

**The note `distant`** (`tests/bench_distant.py`). In simulated families of 200 copies whose born-with changes
have a 10-fold excess of C>T at CG sites, `private` showed 1.5-fold, and `private` with `distant` 21.5-fold
(21.2 in families of 20 copies). Without an excess both showed none (1.3 and 1.5). In maize the same excess is
1.45 in families of up to 20 copies, 1.22 in larger ones and 1.41 with `distant`; in *Arabidopsis* 1.35, 0.97 and
1.28. It is a note and not a timing: counting `distant` changes as born-with made 12–27% of the born-with calls
wrong where a tenth or more of the copies were recombinants, or where lineages differed by a single change.

## Where it goes wrong

- **Old copies.** The same mutation hitting both LTRs looks `private`. `double_hits_expected` (per copy in
  `elements.tsv`, per kind of SNP in `spectrum.tsv`) is how many such SNPs a copy's own one-LTR changes predict.
  In four simulations of old copies it predicted 181, and 169 were there. In maize families of 3 to 20 copies
  it comes to a fifth of the born-with C>T at CG sites (2,895 of 14,164). Hotspots make the true number higher.
- **Large families.** A change at a mutation hotspot is nearly always in some other copy too, so it is called
  `inherited`. Compare mutation types between timings in families of up to 20 copies, the `3-20` rows of
  `spectrum.tsv`. In larger ones the note `distant` marks the `inherited` calls that may be such changes.
- **Direction.** The state most copies of the family have is taken as the old one. Where at least half have the
  change, the call is noted `tied` and the direction is unknown. A common C>T read
  backward looks like the rarer T>C: of the B73-only `post` calls B97 can judge, 4% of CG C>T are backward but 31%
  of T>C. Most of these carry the note `maybe_backward`: 74% of the T>C with that note are backward, 10% of the
  T>C without it. In a small family the copy that kept the old state can be the odd one out, and its state then
  reads as a `private` change: sister families suggest this for up to one in ten `private` SNPs in maize families
  of 3 to 20 copies.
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
