"""Tests on small synthetic families with planted variants."""
import csv
import os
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
    assert [(uid, set(targets)) for uid, _, _, targets in tasks] == [("L1.1", set("abc")), ("L2.1", set("de"))]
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


def test_a_change_seen_in_another_copy_is_flagged_recurrent(tmp_path):
    fam = family()
    fam["again"] = record(LTR, snp(LTR, 50))               # the same change as in `post`, in one LTR
    variants, _, _ = run(tmp_path, fam)
    for name in ("post", "again"):
        r = [r for r in rows_of(variants, name) if r["type"] == "snp"][0]
        assert (r["timing"], r["note"], r["pair_carriers"], r["single_carriers"]) == ("post", "recurrent", "0", "1")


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
    assert ltrvar.read_groups(str(clu)) == [["x", "y"]]


def test_the_example_gives_the_numbers_in_the_readme(tmp_path):
    ex = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "example")
    ltrvar.main([f"{ex}/elements.fa", f"{ex}/elements.tsv", "-c", f"{ex}/elements.consensus_id0.90_cluster.tsv",
                 "-c", f"{ex}/elements.consensus_id0.75_cluster.tsv", "-s", f"{ex}/strand.tsv", "-o", str(tmp_path)])
    with open(tmp_path / "variants.tsv") as fh:
        timings = [row["timing"] for row in csv.DictReader(fh, delimiter="\t")]
    assert {t: timings.count(t) for t in set(timings)} == {"inherited": 132, "private": 127, "post": 337, "ambiguous": 2}
