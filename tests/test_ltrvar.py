"""Tests on small synthetic families with planted variants."""
import collections
import csv
import os
import math
import random
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import ltrvar   # noqa: E402
import simfam   # noqa: E402


def rand_seq(seed, n):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def snp(seq, i):
    """Change base i (0-based) to the next base in ACGT order."""
    return seq[:i] + "ACGT"[("ACGT".index(seq[i]) + 1) % 4] + seq[i + 1:]


LTR = rand_seq(11, 300)
INTERNAL = rand_seq(12, 120)


def record(ltr5, ltr3, flip=False):
    seq = ltr5 + INTERNAL + ltr3
    coords = (1, len(ltr5), len(ltr5) + len(INTERNAL) + 1, len(seq))
    if flip:
        seq = ltrvar.revcomp(seq)
        coords = (1, len(ltr3), len(ltr3) + len(INTERNAL) + 1, len(seq))
    return seq, coords


def run(tmp_path, family, strands=None, groups=None, extra=()):
    """family: {name: (sequence, coords)} -> (variant rows, element rows by name, group rows)"""
    records = {k: v[0] for k, v in family.items()}
    coords = {k: v[1] for k, v in family.items()}
    paths = simfam.write(str(tmp_path / "in"), records, coords, strands, groups)
    out = str(tmp_path / "out")
    args = [paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", out, *extra]
    if strands:
        args += ["-s", paths["strand"]]
    assert ltrvar.main(args) == 0

    def table(name):
        with open(os.path.join(out, name)) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    return table("variants.tsv"), {r["element"]: r for r in table("elements.tsv")}, table("groups.tsv")


def rows_of(variants, element):
    return [r for r in variants if r["element"] == element]


# --------------------------------------------------------------------------- #
# pieces
# --------------------------------------------------------------------------- #
def test_free_end_gaps_are_not_indels():
    ref = rand_seq(1, 200)
    aln = ltrvar.align(ref[30:170], ref)
    assert (aln.rs, aln.re, aln.qs, aln.qe) == (30, 170, 0, 140)
    assert ltrvar.events(aln, ref[30:170], ref) == ([], [])


def test_an_indel_in_a_repeat_gets_one_name_wherever_it_was_aligned():
    left, right = rand_seq(2, 80), rand_seq(3, 80)
    ref = left + "C" + "A" * 6 + "G" + right
    shorter = left + "C" + "A" * 5 + "G" + right
    longer = left + "C" + "A" * 7 + "G" + right
    var, _ = ltrvar.events(ltrvar.align(shorter, ref), shorter, ref)
    assert [(p, r, a) for p, r, a, _ in var] == [(81, "A", "")]
    var, _ = ltrvar.events(ltrvar.align(longer, ref), longer, ref)
    assert [(p, r, a) for p, r, a, _ in var] == [(81, "", "A")]


def test_homology_counts_how_far_an_indel_can_slide():
    ref = "GATTACA" + "CAG" * 4 + "TTGACC"
    assert ltrvar.homology(ref, 7, "CAG", "") == 9          # one unit of a 4-unit repeat
    assert ltrvar.homology("ACGTACGGTTCA", 4, "ACG", "") == 0
    assert ltrvar.homology("ACGTTTTGCA", 3, "", "T") == 4   # one more T in a run of four


def test_context_is_padded_at_the_ends_of_an_ltr():
    assert ltrvar._around("ACGTACGT", 0, "T") == "NNTCG"
    assert ltrvar._around("ACGTACGT", 7, "A") == "CGANN"
    assert ltrvar._around("ACGTACGT", 3, "C") == "CGCAC"


def test_an_n_is_not_a_variant():
    ref = rand_seq(4, 120)
    query = ref[:60] + "N" + ref[61:]
    var, masked = ltrvar.events(ltrvar.align(query, ref), query, ref)
    assert var == [] and masked == [60]


def test_consensus_takes_the_majority_and_spans_what_most_copies_span():
    base = rand_seq(5, 200)
    seqs = [base] * 5 + [snp(base, 50)] * 2 + [base[:100] + base[103:]] + ["TTTT" + base]
    assert ltrvar.polish(snp(base, 50), seqs) == base
    assert ltrvar.polish(base[10:], seqs) == base           # most copies start earlier: extended


def test_each_copy_goes_to_the_tightest_group_of_three():
    tight = [["a", "b", "c"], ["d", "e"], ["f"]]
    loose = [["a", "b", "c", "d", "e"], ["f"]]
    tasks, alone = ltrvar.plan([tight, loose], set("abcdef"))
    assert [(uid, set(targets)) for uid, _, _, targets, _ in tasks] == [("L1.1", set("abc")), ("L2.1", set("de"))]
    assert tasks[1][2] == ["a", "b", "c", "d", "e"]          # the whole looser group is the comparison
    assert alone == {"f"}


# --------------------------------------------------------------------------- #
# timing of planted variants
# --------------------------------------------------------------------------- #
def family():
    fam = {f"clean{i}": record(LTR, LTR) for i in range(3)}
    fam["post"] = record(snp(LTR, 50), LTR[:200] + LTR[203:])              # SNP in 5' LTR, 3 bp lost in 3' LTR
    fam["private"] = record(snp(LTR, 100), snp(LTR, 100))
    fam["sib1"] = record(snp(LTR, 150), snp(LTR, 150))
    fam["sib2"] = record(snp(LTR, 150), snp(LTR, 150))
    return fam


def test_one_ltr_is_post_both_ltrs_is_private_or_inherited(tmp_path):
    variants, elements, groups = run(tmp_path, family())
    post = rows_of(variants, "post")
    assert [(r["ltr"], r["type"], r["timing"], r["note"]) for r in post] == [("5p", "snp", "post", "."),
                                                                            ("3p", "del", "post", ".")]
    assert (post[0]["cons_pos"], post[0]["old"], post[0]["pos_5p"], post[0]["pos_3p"]) == ("51", LTR[50], "51", ".")
    assert post[0]["context"] == LTR[48:53]                # the five bases around it, old base in the middle
    assert (post[1]["old"], post[1]["new"], post[1]["length"]) == (LTR[200:203], "-", "3")
    assert post[1]["pos_3p"] == str(300 + 120 + 200)       # the base just below the gap
    private = rows_of(variants, "private")
    assert [(r["ltr"], r["timing"], r["pos_5p"], r["pos_3p"]) for r in private] == [("both", "private", "101", "521")]
    for name in ("sib1", "sib2"):
        assert [(r["ltr"], r["timing"], r["pair_carriers"]) for r in rows_of(variants, name)] == [("both", "inherited", "1")]
    assert rows_of(variants, "clean0") == []
    assert elements["post"]["post_5p_snp"] == "1" and elements["post"]["post_3p_indel"] == "1"
    assert elements["private"]["private_snp"] == "1" and elements["sib1"]["inherited_snp"] == "1"
    assert elements["clean0"]["paired_sites"] == "300"
    assert groups[0]["copies"] == "7" and groups[0]["consensus_length"] == "300"


def test_a_copy_on_the_other_strand_gets_the_same_calls_at_its_own_coordinates(tmp_path):
    fam = family()
    fam["post"] = record(snp(LTR, 50), LTR[:200] + LTR[203:], flip=True)
    variants, elements, _ = run(tmp_path, fam)
    post = rows_of(variants, "post")
    assert elements["post"]["orientation"] == "-"
    assert [(r["ltr"], r["type"], r["timing"]) for r in post] == [("5p", "snp", "post"), ("3p", "del", "post")]
    total = 300 + 120 + 297
    assert post[0]["pos_5p"] == str(total - 50)            # base 51 of the element, counted from the other end
    seq = fam["post"][0]
    assert seq[int(post[0]["pos_5p"]) - 1] == ltrvar.revcomp(snp(LTR, 50)[50])
    assert post[1]["pos_3p"] == str(97)                    # 3' LTR is stored first; the gap follows its base 97


def test_strands_put_the_consensus_on_the_coding_strand(tmp_path):
    fam = family()
    strands = {name: "-" for name in fam}                  # every record is stored antisense
    variants, elements, groups = run(tmp_path, fam, strands=strands)
    assert groups[0]["strand_votes"] == "7/7"
    assert elements["post"]["orientation"] == "-"
    post = rows_of(variants, "post")
    # the LTR stored first is now the 3' LTR
    assert sorted((r["ltr"], r["type"]) for r in post) == [("3p", "snp"), ("5p", "del")]
    assert [r["pos_3p"] for r in post if r["type"] == "snp"] == ["51"]


def scattered(copies, seed=3, each=2):
    """Copies with `each` one-LTR SNPs of their own, at random places."""
    rng = random.Random(seed)
    fam = {}
    for i in range(copies):
        ltrs = [LTR, LTR]
        for _ in range(each):
            side = rng.randrange(2)
            ltrs[side] = snp(ltrs[side], rng.choice([j for j in range(5, 295) if not 40 <= j <= 60]))
        fam[f"c{i}"] = ltrs
    return fam


def test_a_change_seen_in_more_copies_than_chance_predicts_is_recurrent(tmp_path):
    fam = scattered(30)
    for i in range(6):                                     # the same change in one LTR of six copies
        fam[f"c{i}"][i % 2] = snp(fam[f"c{i}"][i % 2], 50)
    variants, _, _ = run(tmp_path, {k: record(*v) for k, v in fam.items()})
    at_site = [r for r in variants if r["cons_pos"] == "51"]
    assert [(r["timing"], r["note"], r["single_carriers"]) for r in at_site] == [("post", "recurrent", "5")] * 6
    assert {r["note"] for r in variants if r["cons_pos"] != "51"} == {"."}


def test_a_change_seen_twice_is_no_more_than_chance_allows(tmp_path):
    fam = scattered(30)
    for i in range(2):
        fam[f"c{i}"][i] = snp(fam[f"c{i}"][i], 50)
    variants, _, _ = run(tmp_path, {k: record(*v) for k, v in fam.items()})
    at_site = [r for r in variants if r["cons_pos"] == "51"]
    assert [(r["timing"], r["note"], r["single_carriers"]) for r in at_site] == [("post", ".", "1")] * 2


def test_a_born_with_change_at_a_recurrent_site_is_flagged(tmp_path):
    fam = scattered(30)
    for i in range(6):
        fam[f"c{i}"][i % 2] = snp(fam[f"c{i}"][i % 2], 50)
    fam["c9"] = [snp(x, 50) for x in fam["c9"]]            # and one copy has it in both LTRs
    variants, _, _ = run(tmp_path, {k: record(*v) for k, v in fam.items()})
    (r,) = [r for r in rows_of(variants, "c9") if r["cons_pos"] == "51"]
    assert (r["timing"], r["note"], r["single_carriers"]) == ("private", "recurrent", "6")


def test_an_indel_at_a_slippery_site_is_recurrent(tmp_path):
    run_a = LTR[:120] + "A" * 9 + LTR[120:]
    fam = scattered(30)
    fam = {k: [x[:120] + "A" * 9 + x[120:] for x in v] for k, v in fam.items()}
    for i in range(5):                                     # five copies lost one A of the run, in one LTR
        fam[f"c{i}"][i % 2] = fam[f"c{i}"][i % 2][:120] + fam[f"c{i}"][i % 2][121:]
    fam["c20"][0] = fam["c20"][0][:200] + fam["c20"][0][203:]            # a deletion seen once
    assert run_a[120:129] == "A" * 9
    variants, _, _ = run(tmp_path, {k: record(*v) for k, v in fam.items()})
    dels = [r for r in variants if r["type"] == "del"]
    assert sorted((r["note"], r["length"]) for r in dels) == [(".", "3")] + [("recurrent", "1")] * 5


def test_the_chance_of_as_many_hits_is_the_poisson_upper_tail():
    assert ltrvar.poisson_tail(0, 2.0) == 1.0
    assert ltrvar.poisson_tail(1, 2.0) == pytest.approx(1 - 2.718281828459045 ** -2)
    assert ltrvar.poisson_tail(3, 0.5) == pytest.approx(0.014387677966970687)       # 1 - e^-0.5 (1 + 0.5 + 0.125)
    assert ltrvar.poisson_tail(60, 5.0) < 1e-40
    assert ltrvar.poisson_tail(2, 0.0) == 0.0


def test_a_change_on_top_of_an_inherited_insertion_is_post_and_nested(tmp_path):
    ins = "GATTACAGGC"
    with_ins = LTR[:120] + ins + LTR[120:]
    fam = {f"clean{i}": record(LTR, LTR) for i in range(4)}
    fam["sib1"] = record(with_ins, with_ins)
    fam["sib2"] = record(with_ins, with_ins)
    fam["sib3"] = record(with_ins, snp(with_ins, 124))     # SNP inside the insertion, 3' LTR
    variants, elements, _ = run(tmp_path, fam)
    rows = rows_of(variants, "sib3")
    got = {(r["ltr"], r["type"], r["timing"], r["note"]) for r in rows}
    assert got == {("5p", "ins", "inherited", "overwritten"), ("3p", "snp", "post", "nested")}
    nested = [r for r in rows if r["note"] == "nested"][0]
    assert (nested["old"], nested["new"]) == (with_ins[124], snp(with_ins, 124)[124])
    assert nested["pos_3p"] == str(len(with_ins) + 120 + 125)
    assert elements["sib3"]["post_3p_snp"] == "1" and elements["sib3"]["inherited_indel"] == "1"


def test_two_private_states_at_one_site_are_post_but_unpolarized(tmp_path):
    fam = {f"clean{i}": record(LTR, LTR) for i in range(4)}
    a = LTR[:120] + "GATTACAGGC" + LTR[120:]
    fam["odd"] = record(a, snp(a, 124))                    # private insertion, then a SNP in one LTR
    variants, elements, _ = run(tmp_path, fam)
    rows = rows_of(variants, "odd")
    assert [(r["ltr"], r["type"], r["timing"], r["note"]) for r in rows] == [(".", "snp", "post", "unpolarized")]
    assert (rows[0]["pos_5p"], rows[0]["pos_3p"]) == ("125", str(len(a) + 120 + 125))
    assert elements["odd"]["post_unpolarized_snp"] == "1"


def test_a_site_the_other_ltr_does_not_reach_is_unpaired(tmp_path):
    fam = family()
    fam["short"] = record(snp(LTR, 30), LTR[80:])
    variants, elements, _ = run(tmp_path, fam)
    rows = rows_of(variants, "short")
    assert [(r["ltr"], r["timing"], r["note"]) for r in rows] == [("5p", "ambiguous", "unpaired")]
    assert elements["short"]["paired_sites"] == "220"


def test_ends_beyond_the_consensus_are_compared_with_each_other(tmp_path):
    tail = rand_seq(21, 60)
    fam = family()
    fam["long"] = record(LTR + tail, LTR + snp(tail, 20))
    variants, elements, _ = run(tmp_path, fam)
    rows = rows_of(variants, "long")
    assert [(r["ltr"], r["type"], r["timing"], r["note"], r["cons_pos"]) for r in rows] == [(".", "snp", "post", "outside", ".")]
    assert elements["long"]["outside_sites"] == "60" and elements["long"]["paired_sites"] == "300"


def test_with_fewer_than_two_relatives_at_a_site_nothing_is_timed(tmp_path):
    head = rand_seq(22, 50)
    fam = {f"clean{i}": record(LTR, LTR) for i in range(2)}
    fam["a"] = record(head + LTR, head + LTR)
    fam["b"] = record(head + LTR, snp(head, 10) + LTR)
    fam["c"] = record(head + LTR, head + LTR)              # three of five copies carry the head: in the consensus
    variants, _, groups = run(tmp_path, fam)
    assert groups[0]["consensus_length"] == "350"
    assert [(r["timing"], r["note"]) for r in rows_of(variants, "b")] == [("post", ".")]
    fam.pop("c")
    fam["clean2"] = record(LTR, LTR)
    variants, _, groups = run(tmp_path / "two", fam)       # now only a and b carry it: outside the consensus
    assert groups[0]["consensus_length"] == "300"
    assert [(r["timing"], r["note"]) for r in rows_of(variants, "b")] == [("post", "outside")]


def test_copies_without_two_relatives_are_listed_but_not_called(tmp_path):
    fam = family()
    fam["loner"] = record(rand_seq(31, 300), rand_seq(31, 300))
    names = list(fam)
    variants, elements, _ = run(tmp_path, fam, groups=[names[:-1], ["loner"]])
    assert elements["loner"]["group"] == "." and elements["loner"]["post_5p_snp"] == "NA"
    assert rows_of(variants, "loner") == []


def test_several_workers_give_the_same_tables(tmp_path):
    rec, coords, _, _, _ = simfam.simulate(seed=3, copies=24, length=300)
    names = list(rec)
    fam = {k: (rec[k], coords[k]) for k in names}
    groups = [names[:8], names[8:16], names[16:]]
    one = run(tmp_path / "one", fam, groups=groups)
    four = run(tmp_path / "four", fam, groups=groups, extra=["-t", "4"])
    assert one == four


# --------------------------------------------------------------------------- #
# simulated families: recall and precision against the planted truth
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("kw,floor", [
    (dict(seed=1, copies=60, length=800), 0.9),
    (dict(seed=4, copies=5, length=800, sublineages=1), 0.9),
    (dict(seed=5, copies=80, length=1000, post_snp=40, post_indel=8), 0.85),
])
def test_simulated_families(tmp_path, kw, floor):
    rec, coords, truth_snp, truth_indel, _ = simfam.simulate(**kw)
    paths = simfam.write(str(tmp_path / "in"), rec, coords)
    out = str(tmp_path / "out")
    ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", out])
    result = simfam.score(os.path.join(out, "variants.tsv"), truth_snp, truth_indel)
    for timing in ("inherited", "private", "post"):
        n, recall, precision = result[("snp", timing)]
        if n >= 10:
            # in old copies the two LTRs now and then take the same change independently,
            # which no method can tell from a change the copy was born with
            least = 0.8 if timing == "private" and kw.get("post_snp", 0) > 10 else floor
            assert recall >= floor and precision >= least, (timing, n, recall, precision)
    n, recall, precision = result[("indel", "post")]
    if n >= 10:
        assert recall >= floor and precision >= floor


# --------------------------------------------------------------------------- #
# input errors
# --------------------------------------------------------------------------- #
def test_a_missing_file_stops_the_run(tmp_path):
    with pytest.raises(SystemExit) as err:
        ltrvar.main([str(tmp_path / "none.fa"), str(tmp_path / "none.tsv"), "-c", str(tmp_path / "c.tsv"),
                     "-o", str(tmp_path / "out")])
    assert "no such file" in str(err.value)


def test_a_table_without_ltr_coordinates_stops_the_run(tmp_path):
    fam = family()
    paths = simfam.write(str(tmp_path / "in"), {k: v[0] for k, v in fam.items()}, {k: v[1] for k, v in fam.items()})
    with open(paths["table"], "w") as fh:
        fh.write("seq_id\tseq_len\n")
    with pytest.raises(SystemExit) as err:
        ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", str(tmp_path / "out")])
    assert "lacks column" in str(err.value)


def test_coordinates_that_do_not_fit_the_sequence_stop_the_run(tmp_path):
    fam = family()
    coords = {k: v[1] for k, v in fam.items()}
    coords["post"] = (1, 300, 421, 9999)
    paths = simfam.write(str(tmp_path / "in"), {k: v[0] for k, v in fam.items()}, coords)
    with pytest.raises(SystemExit) as err:
        ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", str(tmp_path / "out")])
    assert "do not fit" in str(err.value)


def test_an_even_split_is_flagged_and_its_direction_does_not_depend_on_the_bases(tmp_path):
    calls = []
    for flip in (False, True):
        for i in range(40, 50):
            changed = snp(LTR, i)
            fam = {f"c{k}": record(*([changed] * 2 if k < 2 else [LTR] * 2), flip=flip) for k in range(4)}
            variants, _, _ = run(tmp_path, fam)
            assert {(r["timing"], r["note"]) for r in variants} == {("inherited", "tied")}
            calls.append({r["element"] for r in variants})
    assert all(c == calls[0] for c in calls)             # the same copies whatever the two bases are


def test_every_reported_base_is_in_the_record_where_it_is_said_to_be(tmp_path):
    """Also where the LTRs differ at their very ends, beyond the last base shared with the consensus."""
    rng = random.Random(5)
    comp = str.maketrans("ACGT", "TGCA")
    for trial in range(25):
        fam = {}
        for k in range(6):
            up, down = list(LTR), list(LTR)
            for seq in (up, down):
                for _ in range(8):
                    seq[rng.choice([rng.randrange(12), rng.randrange(288, 300), rng.randrange(300)])] = rng.choice("ACGT")
            shift = rng.choice(["", "", rand_seq(trial * 10 + k, 3)])
            fam[f"c{k}"] = record(shift + "".join(up), "".join(down) + shift, flip=bool(rng.getrandbits(1)))
        variants, elements, _ = run(tmp_path, fam)
        for r in variants:
            seq = fam[r["element"]][0]
            for c in ("pos_5p", "pos_3p"):
                if r[c] == ".":
                    continue
                assert 1 <= int(r[c]) <= len(seq)
                if r["type"] == "snp" and r["note"] not in ("unpolarized", "outside"):
                    new = r["new"].translate(comp) if elements[r["element"]]["orientation"] == "-" else r["new"]
                    assert seq[int(r[c]) - 1] == new


def test_a_name_used_twice_stops_the_run(tmp_path):
    seq, coords = record(LTR, LTR)
    fa, tab, clu = tmp_path / "a.fa", tmp_path / "a.tsv", tmp_path / "c.tsv"
    fa.write_text(f">x\n{seq}\n>x\n{seq}\n")
    tab.write_text("seq_id\tltr5_start\tltr5_end\tltr3_start\tltr3_end\nx\t" + "\t".join(map(str, coords)) + "\n")
    clu.write_text("x\tx\n")
    with pytest.raises(SystemExit, match="occurs twice"):
        ltrvar.main([str(fa), str(tab), "-c", str(clu), "-o", str(tmp_path / "o")])


def test_a_copy_listed_twice_in_a_family_is_one_copy(tmp_path):
    clu = tmp_path / "c.tsv"
    clu.write_text("x\tx\nx\tx\nx\ty\n")
    assert ltrvar.read_groups(str(clu)) == {"x": ["x", "y"]}


def test_the_example_gives_the_numbers_in_the_readme(tmp_path):
    ex = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "example")
    ltrvar.main([f"{ex}/elements.fa", f"{ex}/elements.tsv", "-c", f"{ex}/elements.consensus_id0.90_cluster.tsv",
                 "-c", f"{ex}/elements.consensus_id0.75_cluster.tsv", "-s", f"{ex}/strand.tsv", "-o", str(tmp_path)])
    with open(tmp_path / "variants.tsv") as fh:
        timings = [row["timing"] for row in csv.DictReader(fh, delimiter="\t")]
    assert {t: timings.count(t) for t in set(timings)} == {"inherited": 132, "private": 127, "post": 337, "ambiguous": 2}


# --------------------------------------------------------------------------- #
# what the tables say about each call, copy and family
# --------------------------------------------------------------------------- #
def out_table(tmp_path, name):
    with open(tmp_path / "out" / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_a_one_ltr_change_common_among_relatives_may_be_backward(tmp_path):
    fam = family()                                         # sib1 and sib2 have the change at 150 in both LTRs
    fam["one"] = record(snp(LTR, 150), LTR)                # this copy may have inserted with it and lost it from one LTR
    variants, _, _ = run(tmp_path, fam)
    (r,) = rows_of(variants, "one")
    assert (r["timing"], r["note"], r["pair_carriers"], r["other_copies"]) == ("post", "maybe_backward", "2", "7")


def test_a_one_ltr_change_rare_among_relatives_is_not_flagged(tmp_path):
    fam = {f"clean{i}": record(LTR, LTR) for i in range(24)}
    fam["carrier"] = record(snp(LTR, 150), snp(LTR, 150))
    fam["one"] = record(snp(LTR, 150), LTR)
    variants, _, _ = run(tmp_path, fam)
    (r,) = rows_of(variants, "one")                        # 1 of 25 relatives is under 5%
    assert (r["timing"], r["note"], r["pair_carriers"], r["other_copies"]) == ("post", ".", "1", "25")


@pytest.mark.parametrize("context,old,new,expected", [
    ("AACGT", "C", "T", ("C>T", "CG")),
    ("AACAG", "C", "T", ("C>T", "CHG")),
    ("AACAA", "C", "A", ("C>A", "CHH")),
    ("ACGTT", "G", "A", ("C>T", "CG")),                    # a G is a C on the other strand: AACGT
    ("CTGAA", "G", "A", ("C>T", "CHG")),                   # other strand: TTCAG
    ("TTTAA", "T", "C", ("T>C", ".")),
    ("TTAAA", "A", "C", ("T>G", ".")),
    ("AACAN", "C", "T", ("C>T", "NA")),                    # the base that tells CHG from CHH is unknown
    ("AACGN", "C", "T", ("C>T", "CG")),
])
def test_a_snp_is_classed_on_the_pyrimidine_strand_with_its_methylation_context(context, old, new, expected):
    assert ltrvar.snp_class(context, old, new) == expected


def test_variant_rows_carry_change_class_context_slide_and_family_size(tmp_path):
    variants, _, _ = run(tmp_path, family())
    snp_row, del_row = rows_of(variants, "post")
    assert (snp_row["change"], snp_row["site"]) == ltrvar.snp_class(LTR[48:53], LTR[50], snp(LTR, 50)[50])
    assert (snp_row["context"], snp_row["slide"]) == (LTR[48:53], ".")
    assert (del_row["change"], del_row["site"], del_row["context"]) == (".", ".", ".")
    assert del_row["slide"] == str(ltrvar.homology(LTR, 200, LTR[200:203], ""))
    assert {r["group_size"] for r in variants} == {"7"}


def test_an_unpolarized_call_has_no_change_class(tmp_path):
    fam = {f"clean{i}": record(LTR, LTR) for i in range(4)}
    a = LTR[:120] + "GATTACAGGC" + LTR[120:]
    fam["odd"] = record(a, snp(a, 124))
    variants, _, _ = run(tmp_path, fam)
    (r,) = rows_of(variants, "odd")
    assert (r["note"], r["change"], r["site"], len(r["context"])) == ("unpolarized", ".", ".", 5)


def test_a_tied_call_has_no_change_class(tmp_path):
    changed = snp(LTR, 44)
    fam = {f"c{k}": record(*([changed] * 2 if k < 2 else [LTR] * 2)) for k in range(4)}
    variants, _, _ = run(tmp_path, fam)
    assert {(r["note"], r["change"], r["site"]) for r in variants} == {("tied", ".", ".")}


def test_the_rows_of_a_copy_run_along_the_consensus(tmp_path):
    fam = family()
    born = snp(snp(LTR, 30), 250)                          # two changes the copy was born with
    fam["mixed"] = record(snp(born, 120), snp(born, 200))  # and one in each LTR since
    variants, _, _ = run(tmp_path, fam)
    assert [(r["cons_pos"], r["timing"]) for r in rows_of(variants, "mixed")] == \
        [("31", "private"), ("121", "post"), ("201", "post"), ("251", "private")]


def test_a_group_names_its_representative_and_classification(tmp_path):
    fam = family()
    named = {f"{k}#LTR/Copia/Ale" if i else f"{k}#LTR/unknown": v for i, (k, v) in enumerate(fam.items())}
    _, _, groups = run(tmp_path / "named", named)
    assert groups[0]["representative"] == "clean0#LTR/unknown"           # first column of the family table
    assert (groups[0]["classification"], groups[0]["classification_votes"]) == ("LTR/Copia/Ale", "6/7")
    _, _, groups = run(tmp_path / "plain", fam)                          # names without a #classification
    assert (groups[0]["representative"], groups[0]["classification"], groups[0]["classification_votes"]) == \
        ("clean0", ".", ".")


def test_elements_give_snps_per_site_for_each_timing(tmp_path):
    _, elements, _ = run(tmp_path, family())
    post = elements["post"]
    assert post["paired_sites"] == "297"                                 # 3 bp are missing from one LTR
    assert post["post_snp_per_site"] == f"{1 / 297:.5f}"
    assert elements["private"]["private_snp_per_site"] == f"{1 / 300:.5f}"
    assert elements["sib1"]["inherited_snp_per_site"] == f"{1 / 300:.5f}"
    assert elements["clean0"]["post_snp_per_site"] == "0.00000"


def test_sites_are_counted_on_both_strands():
    assert ltrvar.site_counts("AACGTT") == {"CG": 2, ".": 4}             # its own reverse complement
    assert ltrvar.site_counts("CAGTT") == {"CHG": 2, ".": 3}             # other strand AACTG: again C, one base, G
    assert ltrvar.site_counts("CAATT") == {"CHH": 1, ".": 4}
    assert ltrvar.site_counts("AAC") == {".": 2}                         # a C at the end has no known context


def test_double_hits_expected_from_a_copy_s_own_one_ltr_changes():
    # 4 one-LTR C>T changes at 10 CG sites per LTR: 4/20 per LTR site, so 10 * 0.2 * 0.2 sites are hit in both
    assert ltrvar.double_hits({("C>T", "CG"): 4}, {"CG": 10.0}) == {("C>T", "CG"): pytest.approx(0.4)}
    both = ltrvar.double_hits({("C>T", "CG"): 4, ("T>C", "."): 2}, {"CG": 10.0, ".": 50.0})
    assert sum(both.values()) == pytest.approx(0.42)


def test_expected_double_hits_match_the_coincidences_in_simulated_old_copies(tmp_path):
    rec, coords, truth, _, _ = simfam.simulate(seed=8, copies=400, length=1000, post_snp=40, post_indel=0,
                                               private_indel=0, lineage_indel=0, flip=0)
    paths = simfam.write(str(tmp_path / "in"), rec, coords)
    ltrvar.main([paths["fasta"], paths["table"], "-c", paths["clusters"], "-o", str(tmp_path / "out")])
    expected = sum(float(r["double_hits_expected"]) for r in out_table(tmp_path, "elements.tsv"))
    seen = sum(1 for r in out_table(tmp_path, "variants.tsv")
               if r["type"] == "snp" and r["ltr"] == "both" and "." not in (r["pos_5p"], r["pos_3p"])
               and {truth.get((r["element"], int(r[c]))) for c in ("pos_5p", "pos_3p")} == {"post"})
    assert expected > 30                                                 # enough for the comparison to mean something
    assert 0.6 * expected <= seen <= 1.4 * expected, (seen, expected)


def test_summary_counts_the_calls_by_family_size_timing_note_and_type(tmp_path):
    run(tmp_path, family())
    got = {(r["group_size"], r["timing"], r["note"], r["type"]): int(r["n"]) for r in out_table(tmp_path, "summary.tsv")}
    assert got == {("3-20", "inherited", ".", "snp"): 2, ("3-20", "private", ".", "snp"): 1,
                   ("3-20", "post", ".", "snp"): 1, ("3-20", "post", ".", "del"): 1}


def test_spectrum_is_the_born_with_and_after_insertion_snps_per_class_and_site(tmp_path):
    fam = family()
    fam["one"] = record(snp(LTR, 150), LTR)                              # a `maybe_backward` call: its own column
    variants, elements, _ = run(tmp_path, fam)
    spectrum = out_table(tmp_path, "spectrum.tsv")
    assert [r["group_size"] for r in spectrum] == ["3-20"] * 12 + ["21+"] * 12
    assert all(float(r[c]) == 0 for r in spectrum[12:] for c in ("sites", "private", "post", "post_maybe_backward",
                                                                      "double_hits_expected"))
    want = {c: collections.Counter() for c in ("private", "post", "post_maybe_backward")}
    for r in variants:
        if r["type"] == "snp" and r["timing"] in ("private", "post"):
            want["post_maybe_backward" if r["note"] == "maybe_backward" else r["timing"]][(r["change"], r["site"])] += 1
    assert sum(sum(c.values()) for c in want.values()) == 3
    per_ltr = ltrvar.site_counts(LTR)
    share = sum(int(e["paired_sites"]) for e in elements.values()) / 300  # copies, counting the shortened one as 297/300
    for r in spectrum[:12]:
        key = (r["change"], r["site"])
        assert [int(r[c]) for c in want] == [want[c][key] for c in want]
        assert int(r["sites"]) == round(per_ltr[r["site"]] * share)
    hit = [r for r in spectrum[:12] if r["post"] == "1"][0]              # one change in a copy with 297 sites compared
    assert float(hit["double_hits_expected"]) == pytest.approx(1 / (4 * per_ltr[hit["site"]] * 297 / 300), abs=5e-4)


# --------------------------------------------------------------------------- #
# positions on the genome
# --------------------------------------------------------------------------- #
COMP = str.maketrans("ACGT", "TGCA")


def on_a_genome(tmp_path, fam, how, fai=False):
    """Write a genome whose chr1 holds each record of `fam`, 100 bp apart, and name each record by its interval.

    how[name]: 'reverse' (the genome holds the reverse complement of the record), 'nested' (the genome has 50 bp
    in the internal region that the record lacks), 'changed' (the genome differs from the record in an LTR).
    Returns ({chrom:start-end#LTR/test: (sequence, coords)}, genome path, chr1, {name: (start, end)})."""
    chrom, named, where = "", {}, {}
    for i, (k, (seq, coords)) in enumerate(fam.items()):
        chrom += rand_seq(100 + i, 100)
        mode = how.get(k, "forward")
        placed = {"forward": seq, "reverse": ltrvar.revcomp(seq), "nested": seq[:360] + rand_seq(200 + i, 50) + seq[360:],
                  "changed": snp(seq, 10)}[mode]
        where[k] = (len(chrom) + 1, len(chrom) + len(placed))            # 1-based, inclusive
        chrom += placed
        named[f"chr1:{where[k][0]}-{where[k][1]}#LTR/test"] = (seq, coords)
    path = tmp_path / "genome.fa"
    text, index = "", []
    for name, seq in (("chr0", rand_seq(99, 130)), ("chr1", chrom)):
        text += f">{name} some description\n"
        index.append(f"{name}\t{len(seq)}\t{len(text)}\t60\t61\n")
        text += "".join(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
    path.write_text(text)
    if fai:
        (tmp_path / "genome.fa.fai").write_text("".join(index))
    return named, str(path), chrom, where


def bed_rows(tmp_path):
    with open(tmp_path / "out" / "variants.bed") as fh:
        return [line.rstrip("\n").split("\t") for line in fh if not line.startswith("track")]


HOW = {"private": "reverse", "sib1": "nested", "sib2": "changed"}


def test_calls_are_placed_on_the_genome_whatever_the_strand_of_the_record(tmp_path):
    named, genome, chrom, where = on_a_genome(tmp_path, family(), HOW)
    run(tmp_path, named, extra=["-g", genome])
    rows = bed_rows(tmp_path)
    assert all(len(r) == 9 and r[0] == "chr1" for r in rows)
    spans = {k: [r for r in rows if where[k][0] <= int(r[2]) <= where[k][1]] for k in where}
    s, e = where["post"]                                                 # record as in the genome
    old, new = LTR[50], snp(LTR, 50)[50]
    assert [r[1:6] for r in spans["post"]] == [
        [str(s + 50 - 1), str(s + 50), f"post:{old}>{new}", "0", "+"],   # BED: 0-based start, end exclusive
        [str(s + 619 - 1), str(s + 620), "post:del3", "0", "+"]]         # the two bases beside the gap
    assert chrom[s + 50 - 1] == new
    s, e = where["private"]                                              # record is the reverse complement
    new = snp(LTR, 100)[100]
    assert [r[1:6] for r in spans["private"]] == [
        [str(s + 199 - 1), str(s + 199), f"private:{LTR[100]}>{new}", "0", "-"],     # the 3' LTR comes first here
        [str(e - 100 - 1), str(e - 100), f"private:{LTR[100]}>{new}", "0", "-"]] or \
        [r[1:6] for r in spans["private"]][::-1] == [
        [str(s + 199 - 1), str(s + 199), f"private:{LTR[100]}>{new}", "0", "-"],
        [str(e - 100 - 1), str(e - 100), f"private:{LTR[100]}>{new}", "0", "-"]]
    assert chrom[e - 100 - 1] == new.translate(COMP) and chrom[s + 199 - 1] == new.translate(COMP)
    s, e = where["sib1"]                                                 # 50 bp in the genome that the record lacks
    assert sorted(int(r[2]) for r in spans["sib1"]) == [s + 150, e - 149]            # each LTR counted from its own end
    assert spans["sib2"] == []                                           # an LTR that is not in the genome as written


def test_every_snp_on_the_genome_holds_its_new_base_there(tmp_path):
    rec, coords, _, _, strands = simfam.simulate(seed=9, copies=12, length=300)
    fam = {k: (rec[k], coords[k]) for k in rec}
    how = {k: "reverse" for i, k in enumerate(fam) if i % 2}
    named, genome, chrom, _ = on_a_genome(tmp_path, fam, how, fai=True)
    run(tmp_path, named, extra=["-g", genome])
    checked = 0
    for _, start, end, name, _, strand, *_ in bed_rows(tmp_path):
        timing, change, *note = name.split(":")
        if ">" in change and note not in (["unpolarized"], ["outside"]):
            assert int(end) - int(start) == 1
            base = chrom[int(start)]
            assert (base if strand == "+" else base.translate(COMP)) == change[-1]
            checked += 1
    assert checked > 50


def test_a_genome_that_holds_none_of_the_elements_stops_the_run(tmp_path):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    renamed = {k.replace("chr1:", "chrX:"): v for k, v in named.items()}
    with pytest.raises(SystemExit, match="placed"):
        run(tmp_path, renamed, extra=["-g", genome])


# --------------------------------------------------------------------------- #
# large groups: is the other carrier a close relative?
# --------------------------------------------------------------------------- #
def two_lineages(per_lineage):
    """Two sublineages, each marked by three changes of its own in both LTRs."""
    a = snp(snp(snp(LTR, 20), 40), 60)
    b = snp(snp(snp(LTR, 220), 240), 260)
    fam = {f"a{i}": record(a, a) for i in range(per_lineage)}
    fam.update({f"b{i}": record(b, b) for i in range(per_lineage)})
    fam["a_far"] = record(snp(a, 100), snp(a, 100))        # the same change in one copy of each sublineage
    fam["b_far"] = record(snp(b, 100), snp(b, 100))
    fam["a_sis1"] = record(snp(a, 150), snp(a, 150))       # and a change shared by two copies of one sublineage
    fam["a_sis2"] = record(snp(a, 150), snp(a, 150))
    return fam


def test_a_change_shared_only_with_a_distant_copy_is_flagged_in_a_large_group(tmp_path):
    variants, _, _ = run(tmp_path, two_lineages(24))       # 52 copies
    for name in ("a_far", "b_far"):
        (r,) = [r for r in rows_of(variants, name) if r["cons_pos"] == "101"]
        assert (r["timing"], r["note"], r["pair_carriers"]) == ("inherited", "distant", "1")
    for name in ("a_sis1", "a_sis2"):                      # the other carrier is one of its nearest relatives
        (r,) = [r for r in rows_of(variants, name) if r["cons_pos"] == "151"]
        assert (r["timing"], r["note"]) == ("inherited", ".")
    markers = [r for r in rows_of(variants, "b_far") if r["cons_pos"] != "101"]   # shared with its own sublineage
    assert [(r["timing"], r["note"]) for r in markers] == [("inherited", ".")] * 6


def test_nothing_is_distant_in_a_group_of_up_to_20_copies(tmp_path):
    variants, _, _ = run(tmp_path, two_lineages(8))        # 20 copies: every copy is among the 19 nearest
    assert {r["note"] for r in variants} == {"."}
    assert {r["timing"] for r in variants if r["cons_pos"] == "101"} == {"inherited"}


def test_spectrum_counts_distant_snps_in_a_column_of_their_own(tmp_path):
    variants, _, _ = run(tmp_path, two_lineages(24))
    spectrum = out_table(tmp_path, "spectrum.tsv")
    assert sum(int(r["inherited_distant"]) for r in spectrum[:12]) == 0          # rows of the small groups
    far = [r for r in variants if r["note"] == "distant"]
    assert len(far) == 2 and len({(r["change"], r["site"]) for r in far}) == 1
    (row,) = [r for r in spectrum[12:] if (r["change"], r["site"]) == (far[0]["change"], far[0]["site"])]
    assert row["inherited_distant"] == "2"
    assert sum(int(r["inherited_distant"]) for r in spectrum) == 2


def test_large_groups_give_the_same_tables_with_several_workers(tmp_path):
    fam = two_lineages(24)
    more = {k + "x": v for k, v in two_lineages(12).items()}
    names, extra = list(fam), list(more)
    fam.update(more)
    one = run(tmp_path / "one", fam, groups=[names, extra])
    four = run(tmp_path / "four", fam, groups=[names, extra], extra=["-t", "4"])
    assert one == four
    assert any(r["note"] == "distant" for r in one[0])


# --------------------------------------------------------------------------- #
# indels: where they are in the record and on the genome
# --------------------------------------------------------------------------- #
def in_record(fam, elements, r, column):
    """The bases of an insertion row at its reported place, in the orientation of the consensus."""
    seq = fam[r["element"]][0]
    got = seq[int(r[column]) - 1:int(r[column]) - 1 + len(r["new"])]
    return ltrvar.revcomp(got) if elements[r["element"]]["orientation"] == "-" else got


@pytest.mark.parametrize("flip", [False, True])
def test_an_insertion_is_reported_where_the_ltr_has_its_bases(tmp_path, flip):
    """A repeat unit gained by the lineage; one LTR then lost a base of the first unit. Placed as far left as the
    consensus allows, the insertion would be said to sit on the broken unit."""
    unit = "TAGTGCATT"
    base = LTR[:150] + "A" + unit + "AACC" + LTR[150:]          # most copies have the unit once
    dup = base[:151] + unit + base[151:]                         # some have it twice, in both LTRs
    five = dup[:153] + dup[154:]                                 # one 5' LTR then lost the G of the first unit
    three = dup[:166] + "G" + dup[167:]                          # and its 3' LTR changed a base of the second
    fam = {f"clean{i}": record(base, base) for i in range(8)}
    fam.update({f"dup{i}": record(dup, dup) for i in range(3)})
    fam["x"] = record(five, three, flip=flip)
    variants, elements, _ = run(tmp_path, fam)
    found = [(r, c) for r in rows_of(variants, "x") if r["type"] == "ins" for c in ("pos_5p", "pos_3p") if r[c] != "."]
    assert found
    for r, c in found:
        assert in_record(fam, elements, r, c) == r["new"]


def test_insertions_of_simulated_families_are_reported_where_their_bases_are(tmp_path):
    checked = 0
    for seed in (3, 4, 6):
        rec, coords, _, _, strands = simfam.simulate(seed=seed, copies=40, length=400, post_indel=3, private_indel=1,
                                                     lineage_indel=4)
        fam = {k: (rec[k], coords[k]) for k in rec}
        variants, elements, _ = run(tmp_path / str(seed), fam)
        for r in variants:
            if r["type"] == "ins" and r["note"] not in ("unpolarized", "outside"):
                for c in ("pos_5p", "pos_3p"):
                    if r[c] != ".":
                        assert in_record(fam, elements, r, c) == r["new"]
                        checked += 1
    assert checked > 200


def test_indels_of_a_reverse_strand_record_are_placed_on_the_genome(tmp_path):
    gained, lost = "GATTACACC", LTR[200:204]
    assert LTR[199] != LTR[203] and LTR[79] != gained[-1]                      # neither indel can slide
    fam = {f"c{i}": record(LTR, LTR) for i in range(5)}
    fam["x"] = record(LTR[:80] + gained + LTR[80:], LTR[:200] + LTR[204:])     # 5' LTR gained 9 bases, 3' LTR lost 4
    named, genome, chrom, where = on_a_genome(tmp_path, fam, {"x": "reverse"})
    variants, _, _ = run(tmp_path, named, extra=["-g", genome])
    s, e = where["x"]
    rows = {r[3]: r for r in bed_rows(tmp_path) if s <= int(r[2]) <= e}
    assert set(rows) == {"post:ins9", "post:del4"} and {r[5] for r in rows.values()} == {"-"}
    (ins,) = [r for r in variants if r["type"] == "ins"]
    (dele,) = [r for r in variants if r["type"] == "del"]
    start, end = int(rows["post:ins9"][1]), int(rows["post:ins9"][2])
    assert ltrvar.revcomp(chrom[start:end]) == ins["new"]                      # the inserted bases, on the - strand
    start, end = int(rows["post:del4"][1]), int(rows["post:del4"][2])
    record_seq = fam["x"][0]
    beside = record_seq[int(dele["pos_3p"]) - 1:int(dele["pos_3p"]) + 1]       # the two bases beside the gap
    assert end - start == 2 and ltrvar.revcomp(chrom[start:end]) == beside
    assert dele["old"] == lost


def test_records_with_flanking_sequence_are_placed_on_the_genome(tmp_path):
    flank5, flank3 = rand_seq(70, 37), rand_seq(71, 23)
    fam = {}
    for k, (seq, (a, b, c, d)) in family().items():
        fam[k] = (flank5 + seq + flank3, (a + 37, b + 37, c + 37, d + 37))
    named, genome, chrom, where = on_a_genome(tmp_path, fam, {"private": "reverse"})
    run(tmp_path, named, extra=["-g", genome])
    snps = [r for r in bed_rows(tmp_path) if ">" in r[3] and r[3].count(":") == 1]
    assert len(snps) > 5
    for _, start, end, name, _, strand, *_ in snps:
        base = chrom[int(start)]
        assert (base if strand == "+" else base.translate(COMP)) == name[-1]


def test_the_bed_file_is_sorted_by_chromosome_and_start(tmp_path):
    rec, coords, _, _, _ = simfam.simulate(seed=9, copies=12, length=300)
    fam = {k: (rec[k], coords[k]) for k in rec}
    named, genome, _, _ = on_a_genome(tmp_path, fam, {k: "reverse" for i, k in enumerate(fam) if i % 2})
    run(tmp_path, named, extra=["-g", genome])
    keys = [(r[0], int(r[1]), int(r[2])) for r in bed_rows(tmp_path)]
    assert len(keys) > 50 and keys == sorted(keys)


def test_a_bed_file_of_an_earlier_run_is_not_left_beside_new_tables(tmp_path):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    run(tmp_path, named, extra=["-g", genome])
    assert os.path.exists(tmp_path / "out" / "variants.bed")
    run(tmp_path, named)
    assert not os.path.exists(tmp_path / "out" / "variants.bed")


def test_a_blank_line_inside_a_genome_sequence_stops_the_run(tmp_path):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    lines = open(genome).read().split("\n")
    lines.insert(8, "")
    open(genome, "w").write("\n".join(lines))
    with pytest.raises(SystemExit, match="blank line"):
        run(tmp_path, named, extra=["-g", genome])


@pytest.mark.parametrize("fai, message", [("chr1\t500\n", "not a FASTA index"),
                                          ("chr0\t130\t6\t60\t61\nchr1\t999999\t170\t60\t61\n", "does not fit")])
def test_an_index_that_is_broken_or_of_another_genome_stops_the_run(tmp_path, fai, message):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    open(genome + ".fai", "w").write(fai)
    with pytest.raises(SystemExit, match=message):
        run(tmp_path, named, extra=["-g", genome])


def test_a_genome_sequence_without_a_name_stops_the_run(tmp_path):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    open(genome, "a").write(">\nACGT\n")
    with pytest.raises(SystemExit, match="without a name"):
        run(tmp_path, named, extra=["-g", genome])


def test_elements_say_which_strand_of_the_genome_they_are_written_on(tmp_path):
    named, genome, _, where = on_a_genome(tmp_path, family(), HOW)
    _, elements, _ = run(tmp_path, named, extra=["-g", genome])
    strand = {k.split(":")[1].split("-")[0]: v["genome_strand"] for k, v in elements.items()}
    assert strand[str(where["post"][0])] == "+"
    assert strand[str(where["private"][0])] == "-"                       # the genome holds its reverse complement
    assert strand[str(where["sib2"][0])] == "."                          # not in the genome as written
    _, elements, _ = run(tmp_path / "plain", family())
    assert {v["genome_strand"] for v in elements.values()} == {"."}      # no genome given


def test_bed_lines_are_written_in_the_order_of_the_genome(tmp_path):
    index = {"chrB": (500, 6, 60, 61), "chrA": (300, 600, 60, 61)}       # chrB comes first in the genome
    texts = ["chrA\t10\t11\tx\nchrB\t400\t401\tx\n", "chrB\t7\t9\tx\nchrB\t7\t8\tx\nchrA\t2\t3\tx\n"]
    path = tmp_path / "v.bed"
    ltrvar.write_bed(str(path), texts, index)
    lines = path.read_text().split("\n")
    assert lines[0].startswith("track ")
    assert lines[1:] == ["chrB\t7\t8\tx", "chrB\t7\t9\tx", "chrB\t400\t401\tx", "chrA\t2\t3\tx", "chrA\t10\t11\tx", ""]
    assert os.listdir(tmp_path) == ["v.bed"]                              # nothing else is left behind


# --------------------------------------------------------------------------- #
# relatives that cannot show a change, ties, very large groups, ends of an LTR
# --------------------------------------------------------------------------- #
def test_relatives_that_do_not_reach_a_site_do_not_make_a_change_distant(tmp_path):
    a = LTR
    for i in (120, 150, 180, 210, 240):                    # five changes set this lineage apart
        a = snp(a, i)
    ax = snp(a, 30)                                        # and it has the change in question at base 31
    fam = {f"full{i}": record(snp(ax, 260 + 5 * i), snp(ax, 260 + 5 * i)) for i in range(3)}
    fam.update({f"cut{i}": record(ax[60:], ax[60:]) for i in range(22)})          # relatives that begin after the site
    fam.update({f"other{i}": record(LTR, LTR) for i in range(30)})
    variants, _, _ = run(tmp_path, fam)
    for name in ("full0", "full1", "full2"):               # every relative that reaches the site has the change
        (r,) = [r for r in rows_of(variants, name) if r["cons_pos"] == "31"]
        assert (r["timing"], r["note"], r["pair_carriers"]) == ("inherited", ".", "2")


@pytest.mark.parametrize("prefix", ["a", "copy", "x9", "zz"])
@pytest.mark.parametrize("others, note", [(40, "distant"), (36, ".")])
def test_copies_as_near_as_the_carrier_count_half_whatever_their_names(tmp_path, prefix, others, note):
    fam = {f"{prefix}{i}": record(LTR, LTR) for i in range(others)}
    fam[f"{prefix}_one"] = record(snp(LTR, 100), snp(LTR, 100))                   # nothing but the change itself tells
    fam[f"{prefix}_two"] = record(snp(LTR, 100), snp(LTR, 100))                   # the two carriers from the others
    variants, _, _ = run(tmp_path, fam)                    # half of 40 is 20 relatives ahead of the carrier, of 36 is 18
    assert [(r["timing"], r["note"]) for r in variants] == [("inherited", note)] * 2


def test_copies_as_near_as_the_carrier_count_only_if_they_reach_the_site(tmp_path):
    fam = {f"c{i}": record(LTR, LTR) for i in range(20)}
    fam.update({f"cut{i}": record(LTR[150:], LTR[150:]) for i in range(20)})      # these begin after the site
    fam["one"] = record(snp(LTR, 100), snp(LTR, 100))
    fam["two"] = record(snp(LTR, 100), snp(LTR, 100))
    variants, _, _ = run(tmp_path, fam)                    # 20 of the 40 others reach it: half of them is 10
    assert [(r["timing"], r["note"]) for r in variants] == [("inherited", ".")] * 2


def test_many_hits_expected_and_few_seen_is_no_surprise():
    def tail(k, mean):                                     # every term on its own, in logs
        return math.fsum(math.exp(j * math.log(mean) - mean - math.lgamma(j + 1)) for j in range(k, k + 6000))

    for k, mean in ((2, 800.0), (5, 1000.0), (100, 1100.0), (300, 1531.0)):
        assert ltrvar.poisson_tail(k, mean) == pytest.approx(1.0)
    for k, mean in ((20, 30.0), (800, 800.0), (850, 800.0), (1000, 800.0), (1700, 1531.0), (40000, 39000.0)):
        assert ltrvar.poisson_tail(k, mean) == pytest.approx(tail(k, mean), rel=1e-9)


def test_the_coldest_site_of_a_very_large_group_is_not_recurrent():
    cons = "ACG" * 100
    cover = ltrvar.np.full(300, 40000)
    single = {(p, "C", "T"): 1000 for p in range(1, 300, 3)}
    single.update({(p, "G", "A"): 1000 for p in range(2, 300, 3)})                # the same change on the other strand
    single[(4, "C", "T")] = 5                              # far fewer copies than chance predicts
    single[(7, "C", "T")] = 2000                           # twice as many
    assert ltrvar.recurrent_changes(cons, single, cover) == {(7, "C", "T")}


def g_run_family():
    """Six copies with a run of 12 G; one whose 3' LTR has 10 and whose 5' LTR begins at the first G of its run."""
    assert LTR[41] != "G" and LTR[42] != "G"
    full, short = LTR[:42] + "G" * 12 + LTR[42:], LTR[:42] + "G" * 10 + LTR[42:]
    fam = {f"c{i}": record(full, full) for i in range(6)}
    fam["begins_in_run"] = record(short[42:], short)
    return fam, short


def test_a_deletion_at_the_first_base_of_the_other_ltr_is_unpaired(tmp_path):
    fam, short = g_run_family()
    variants, _, _ = run(tmp_path, fam)
    (r,) = rows_of(variants, "begins_in_run")              # the 5' LTR has no base below the gap: it cannot show it
    assert (r["type"], r["old"], r["ltr"], r["timing"], r["note"]) == ("del", "GG", "3p", "ambiguous", "unpaired")
    assert (r["pos_5p"], r["pos_3p"]) == (".", str(len(short) - 42 + len(INTERNAL) + 42))   # the base below the gap


@pytest.mark.parametrize("how", ["forward", "reverse"])
def test_no_bed_line_leaves_its_element(tmp_path, how):
    fam, _ = g_run_family()
    named, genome, _, _ = on_a_genome(tmp_path, fam, {"begins_in_run": how})
    run(tmp_path, named, extra=["-g", genome])
    spans = {}
    for name in named:
        chrom, span = name.split("#")[0].rsplit(":", 1)
        spans[chrom] = spans.get(chrom, []) + [tuple(int(x) for x in span.split("-"))]
    lines = bed_rows(tmp_path)
    assert lines
    for f in lines:                                        # BED: 0-based, half-open; names: 1-based, inclusive
        assert any(a - 1 <= int(f[1]) < int(f[2]) <= b for a, b in spans[f[0]])


def test_an_index_with_an_empty_sequence_is_read(tmp_path):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {}, fai=True)
    size = os.path.getsize(genome)
    open(genome, "a").write(">empty_scaffold\n")
    open(genome + ".fai", "a").write(f"empty_scaffold\t0\t{size + 16}\t-1\t-1\n")     # as samtools faidx writes it
    _, elements, _ = run(tmp_path, named, extra=["-g", genome])
    assert {e["genome_strand"] for e in elements.values()} <= {"+", "-"}


@pytest.mark.parametrize("extra", [[], ["-g"]])
def test_something_else_named_variants_bed_does_not_break_the_run(tmp_path, extra):
    named, genome, _, _ = on_a_genome(tmp_path, family(), {})
    out = tmp_path / "out"
    out.mkdir()
    if extra:                                              # a directory where the BED file would go
        (out / "variants.bed").mkdir()
        with pytest.raises(SystemExit, match="variants.bed is a directory"):
            run(tmp_path, named, extra=["-g", genome])
        assert not os.path.exists(out / "variants.tsv")    # stopped before any table was written
    else:                                                  # a file that is not text, and not ours: left alone
        (out / "variants.bed").write_bytes(b"\xff\xfe\x00binary")
        run(tmp_path, named)
        assert (out / "variants.bed").read_bytes() == b"\xff\xfe\x00binary"


def test_a_deletion_is_not_slid_below_the_first_base_of_an_ltr():
    # the LTR begins inside the run: GG TT against AC GGGG TT, the gap first aligned after its two G
    assert ltrvar.normalize("ACGGGGTT", 4, "GG", "", 2, "GGTT") == (2, "GG", "", 1)
