"""pytest. The reader itself needs nothing but Python."""

import csv
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

from hbb import fasta
from hbb.__main__ import main
from hbb.call import call
from hbb.clinvar import ClinVar
from hbb.compare import macro_f1, score
from hbb.reference import LENGTH, load
from hbb.variants import Variant

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def reference():
    return load()


@pytest.fixture(scope="module")
def clinvar():
    return ClinVar.read(reference=load())


def rows_of(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


@pytest.fixture(scope="module")
def cohort():
    return rows_of(ROOT / "data" / "processed" / "hbb_three_class_genotypes.csv")


# Writing a change the one agreed way ------------------------------------------------

def test_an_added_letter_slides_as_far_left_as_it_goes(reference):
    # The gene has TTTTTT at 5,225,482. An extra T can be written at any of those places.
    assert reference.letters[5225482 - reference.start:5225488 - reference.start] == "TTTTTT"
    everywhere = [reference.normalised(5225482 + i, reference.at(5225482 + i), reference.at(5225482 + i) + "T") for i in range(6)]
    assert {str(one) for one in everywhere} == {f"5225481:{reference.at(5225481)}>{reference.at(5225481)}T"}


def test_letters_that_say_nothing_are_dropped(reference):
    assert str(reference.normalised(5225500, "GCATG", "GCCTG")) == "5225502:A>C"


def test_every_clinvar_variant_is_found_again(reference, clinvar):
    """Put one known change into the reference, read the sequence back, and it must come
    out written exactly as ClinVar writes it."""
    missed = []
    for known in clinvar.rows:
        sequence = reference.with_variants([known.variant])
        found = clinvar.look_up(reference, reference.variants_of(sequence))
        if [one.variant for one in found] != [known.variant]:
            missed.append(known.name)
    assert missed == []


def test_several_changes_at_once_still_describe_the_sequence(reference, clinvar):
    rng = random.Random(7)
    for _ in range(120):
        chosen: list[Variant] = []
        for known in rng.sample(clinvar.rows, 7):
            if all(known.variant.at + len(known.variant.was) + 25 < one.at or one.at + len(one.was) + 25 < known.variant.at for one in chosen):
                chosen.append(known.variant)
        sequence = reference.with_variants(chosen)
        assert reference.with_variants(reference.variants_of(sequence)) == sequence


def test_a_sequence_with_no_changes_has_none(reference):
    assert reference.variants_of(reference.letters) == []


def test_two_sequences_that_are_not_the_same_gene_are_refused(reference):
    with pytest.raises(ValueError, match="probably not the same gene"):
        reference.variants_of("ACGT" * 402)


# Counting the broken copies -----------------------------------------------------------

def test_the_whole_cohort(reference, clinvar, cohort):
    """What the page and the readme claim, measured again."""
    right = sum(call(reference, clinvar, row["allele1_sequence"], row["allele2_sequence"]).label == row["class_label"] for row in cohort)
    assert len(cohort) == 900
    assert right == 893
    held_out = [row for row in cohort if row["split"] == "test"]
    assert len(held_out) == 135
    assert all(call(reference, clinvar, row["allele1_sequence"], row["allele2_sequence"]).label == row["class_label"] for row in held_out)


def test_the_report_matches_what_was_measured(reference, clinvar, cohort):
    report = json.loads((ROOT / "results" / "report.json").read_text(encoding="utf-8"))
    assert report["lookup"]["test_rows"]["macro_f1"] == 1.0
    assert report["lookup"]["all_rows"]["right"] == 893
    assert max(row["test"]["macro_f1"] for row in report["models"].values()) < 0.8
    assert (ROOT / "web" / "results.json").read_text(encoding="utf-8") == (ROOT / "results" / "report.json").read_text(encoding="utf-8")


def test_one_broken_copy_is_a_carrier(reference, clinvar):
    broken = next(one for one in clinvar.pathogenic if len(one.variant.was) == len(one.variant.now) == 1)
    healthy = reference.letters
    carrier = reference.with_variants([broken.variant])
    assert call(reference, clinvar, healthy, healthy).label == "Normal"
    assert call(reference, clinvar, carrier, healthy).label == "Carrier"
    assert call(reference, clinvar, carrier, carrier).label == "Affected"
    assert broken.short_name in call(reference, clinvar, carrier, healthy).summary()


def test_a_harmless_change_does_not_count(reference, clinvar):
    harmless = next(one for one in clinvar.rows if one.verdict == "benign")
    sequence = reference.with_variants([harmless.variant])
    answer = call(reference, clinvar, sequence, sequence)
    assert answer.label == "Normal"
    assert [one.short_name for one in answer.alleles[0].known] == [harmless.short_name]


def test_a_change_nobody_has_a_verdict_on_is_said_to_be_unknown(reference, clinvar):
    at = 5226100
    made_up = Variant(at, reference.at(at), "A" if reference.at(at) != "A" else "C")
    sequence = reference.with_variants([made_up])
    answer = call(reference, clinvar, sequence, reference.letters)
    assert answer.label == "Normal"
    assert "no verdict on" in answer.note
    assert [str(one) for one in answer.alleles[0].unknown] == [str(made_up)]


# Reading files and the command line -----------------------------------------------------

def test_fasta():
    records = fasta.read(">one\nACGT\nAC GT\n\n>two\nacgt\n")
    assert records == [("one", "ACGTACGT"), ("two", "ACGT")]
    assert fasta.two_alleles(records) == ("ACGTACGT", "ACGT")
    assert fasta.two_alleles([("only", "ACGT")]) == ("ACGT", "ACGT")
    assert fasta.read("ACGT\n") == [("sequence 1", "ACGT")]


@pytest.mark.parametrize(("text", "says"), [(">one\nACGXT\n", "not DNA"), (">one\n\n", "no letters")])
def test_fasta_problems(text, says):
    with pytest.raises(ValueError, match=says):
        fasta.read(text)


def test_command_line(capsys):
    assert main([str(ROOT / "sample.fasta")]) == 0
    assert "Normal" in capsys.readouterr().out
    assert main(["--json", str(ROOT / "sample.fasta")]) == 0
    answer = json.loads(capsys.readouterr().out)
    assert answer["label"] == "Normal"
    assert len(answer["alleles"]) == 2


def test_command_line_explains_a_sequence_of_the_wrong_size(tmp_path, capsys):
    short = tmp_path / "short.fasta"
    short.write_text(">tiny\nACGT\n")
    with pytest.raises(SystemExit):
        main([str(short)])
    assert "5,225,464" in capsys.readouterr().err


def test_reading_from_the_keyboard():
    run = subprocess.run([sys.executable, "-m", "hbb"], input=f">a\n{load().letters}\n", capture_output=True, text=True, cwd=ROOT, check=True)
    assert "Normal" in run.stdout


# The numbers in the report ----------------------------------------------------------------

def test_macro_f1_of_a_perfect_answer_is_one():
    assert macro_f1([[3, 0, 0], [0, 3, 0], [0, 0, 3]]) == 1.0
    assert score(["Normal", "Carrier"], ["Normal", "Normal"])["accuracy"] == 0.5


def test_the_reference_is_the_piece_it_claims_to_be(reference):
    assert len(reference.letters) == LENGTH == 1608
    assert reference.start == 5225464
    assert reference.end == 5227071
    assert set(reference.letters) <= set("ACGT")


def test_a_reference_of_the_wrong_size_is_refused(tmp_path):
    wrong = tmp_path / "wrong.fasta"
    wrong.write_text(">short\nACGT\n")
    with pytest.raises(ValueError, match="1608 letters"):
        load(wrong)


def test_the_page_carries_the_same_reference_and_verdicts(reference, clinvar):
    assert (ROOT / "web" / "data" / "reference.txt").read_text(encoding="utf-8").strip() == reference.letters
    page = json.loads((ROOT / "web" / "data" / "clinvar.json").read_text(encoding="utf-8"))
    assert len(page["rows"]) == len(clinvar.rows)
    mine = {(one.variant.at, one.variant.was, one.variant.now, one.verdict == "pathogenic", one.short_name, one.variation_id, one.stars) for one in clinvar.rows}
    assert {tuple(row) for row in page["rows"]} == mine


def test_the_examples_on_the_page_are_rows_of_the_cohort(reference, clinvar, cohort):
    given = json.loads((ROOT / "web" / "data" / "examples.json").read_text(encoding="utf-8"))["examples"]
    wanted = {"A healthy pair": "Normal", "One broken copy": "Carrier", "Both copies broken": "Affected"}
    for name, label in wanted.items():
        first, second = fasta.two_alleles(fasta.read(given[name]))
        assert call(reference, clinvar, first, second).label == label, name
    assert fasta.read(given["Just the reference"])[0][1] == reference.letters


def test_the_readme_quotes_the_measured_numbers():
    """Every figure in the README's table has to come from results/report.json.

    The page is already checked against the report. The README was not, so a
    number typed in by hand would quietly survive the next re-run of the study.
    """
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    report = json.loads((root / "results" / "report.json").read_text(encoding="utf-8"))
    readme = (root / "README.md").read_text(encoding="utf-8")

    lookup_all = report["lookup"]["all_rows"]
    lookup_test = report["lookup"]["test_rows"]

    assert f"the lookup gets {lookup_all['right']} right" in readme
    assert f"Across all {lookup_all['rows']} rows" in readme
    assert f"the same {lookup_test['rows']} held-out rows" in readme
    assert f"**{lookup_test['macro_f1']:.2f}**" in readme, "the lookup's macro-F1 row is out of date"

    for name, scores in report["models"].items():
        row = f"| {name} | {scores['test']['macro_f1']:.2f} |"
        assert row in readme, f"the README no longer matches the report:\n  expected {row}"
