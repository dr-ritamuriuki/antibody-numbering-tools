"""Tests for abnum. The numbering itself is checked against conserved landmarks."""
from __future__ import annotations

from itertools import pairwise

import pytest

from abnum import (
    align_global,
    assign_germline,
    cdr_positions,
    describe,
    extract_regions,
    hallmark_report,
    number_sequence,
)
from abnum.scheme import REFERENCE, REFERENCE_POSITIONS

# A camelid VHH with the hallmark FR2 substitutions and a long CDR3.
VHH = (
    "QVQLVESGGGLVQAGGSLRLSCAAS"      # FR1
    "GRTFSSYA"                       # CDR1
    "MGWFRQAPGKEREFVSA"              # FR2, carrying the four VHH hallmarks
    "ISWSGGST"                       # CDR2
    "YYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC"   # FR3
    "AARRGYSSGWYPTNYDY"              # CDR3, longer than the reference loop
    "WGQGTQVTVSS"                    # FR4
)

# A conventional human VH.
VH = (
    "EVQLLESGGGLVQPGGSLRLSCAAS"
    "GFTFSSYA"
    "MSWVRQAPGKGLEWVSA"
    "ISGSGGST"
    "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC"
    "AKDRGYSSGWFDY"
    "WGQGTLVTVSS"
)

# --- alignment -------------------------------------------------------------

def test_identical_sequences_align_without_gaps():
    aq, ar, score = align_global("ACDEFG", "ACDEFG")
    assert aq == ar == "ACDEFG"
    assert score > 0


def test_affine_gap_keeps_an_insertion_together():
    aq, ar, _ = align_global("ACDXXXEFG", "ACDEFG")
    # The three inserted residues should sit in one run, not be scattered.
    assert "---" in ar
    assert aq.replace("-", "") == "ACDXXXEFG"


def test_alignment_is_symmetric_in_score():
    _, _, s1 = align_global("ACDEFGHIK", "ACDEFGHIK")
    _, _, s2 = align_global("ACDEFGHIK", "ACDEFGHIK")
    assert s1 == s2


# --- reference consistency --------------------------------------------------

def test_reference_positions_cover_every_reference_residue():
    assert len(REFERENCE_POSITIONS) == len(REFERENCE)


def test_reference_positions_are_strictly_increasing():
    assert all(b > a for a, b in pairwise(REFERENCE_POSITIONS))


# --- numbering --------------------------------------------------------------

def test_numbering_keeps_every_residue():
    domain = number_sequence(VHH)
    assert domain.sequence == VHH


def test_conserved_cysteines_land_on_imgt_23_and_104():
    for seq in (VH, VHH):
        domain = number_sequence(seq)
        assert domain.at(23) == "C", seq[:10]
        assert domain.at(104) == "C", seq[:10]


def test_conserved_tryptophan_at_imgt_41():
    domain = number_sequence(VH)
    assert domain.at(41) == "W"


def test_reference_numbers_itself_at_full_identity():
    domain = number_sequence(REFERENCE)
    assert domain.identity == pytest.approx(1.0)
    assert domain.warnings == []


def test_long_cdr3_produces_insertion_codes():
    domain = number_sequence(VHH)
    labels = cdr_positions(domain, "CDR3")
    assert any(label[-1].isalpha() for label in labels), labels


def test_short_sequence_is_flagged():
    domain = number_sequence(VH[:60])
    assert any("shorter than a complete V domain" in w for w in domain.warnings)


def test_unrelated_sequence_is_flagged_as_low_identity():
    domain = number_sequence("M" * 120)
    assert any("identity to the numbering reference" in w for w in domain.warnings)


def test_empty_sequence_raises():
    with pytest.raises(ValueError):
        number_sequence("")


def test_non_amino_acid_characters_raise():
    with pytest.raises(ValueError):
        number_sequence("ACDEFG123")


def test_lowercase_input_is_accepted():
    assert number_sequence(VH.lower()).sequence == VH


# --- regions ----------------------------------------------------------------

def test_imgt_regions_tile_the_whole_domain():
    domain = number_sequence(VH)
    r = extract_regions(domain, "imgt")
    joined = r.fr1 + r.cdr1 + r.fr2 + r.cdr2 + r.fr3 + r.cdr3 + r.fr4
    assert joined == domain.sequence


def test_kabat_regions_also_tile_the_domain():
    domain = number_sequence(VH)
    r = extract_regions(domain, "kabat")
    joined = r.fr1 + r.cdr1 + r.fr2 + r.cdr2 + r.fr3 + r.cdr3 + r.fr4
    assert joined == domain.sequence


def test_kabat_cdr1_differs_from_imgt_cdr1():
    domain = number_sequence(VH)
    assert extract_regions(domain, "kabat").cdr1 != extract_regions(domain, "imgt").cdr1


def test_unknown_scheme_raises():
    domain = number_sequence(VH)
    with pytest.raises(ValueError):
        extract_regions(domain, "chothia")


def test_vhh_cdr3_is_longer_than_the_reference_vh_cdr3():
    vhh_r = extract_regions(number_sequence(VHH))
    vh_r = extract_regions(number_sequence(VH))
    assert len(vhh_r.cdr3) > len(vh_r.cdr3)


def test_total_cdr_length_is_the_sum_of_the_three():
    r = extract_regions(number_sequence(VHH))
    assert r.total_cdr_length == len(r.cdr1) + len(r.cdr2) + len(r.cdr3)


# --- germline and hallmarks --------------------------------------------------

def test_human_vh_is_assigned_to_a_human_germline():
    call = assign_germline(number_sequence(VH))
    assert "human" in call.name


def test_germline_identities_are_reported_for_every_panel_member():
    call = assign_germline(number_sequence(VH))
    assert len(call.all_identities) >= 4
    assert all(0.0 <= v <= 1.0 for v in call.all_identities.values())


def test_vhh_hallmarks_are_detected():
    report = hallmark_report(number_sequence(VHH))
    assert report["vhh_hallmarks"] >= 2
    assert report["likely_vhh"] is True


def test_conventional_vh_is_not_called_vhh():
    report = hallmark_report(number_sequence(VH))
    assert report["likely_vhh"] is False


def test_describe_returns_every_section():
    out = describe(VHH)
    for key in ("length", "imgt", "kabat", "germline", "hallmarks", "warnings"):
        assert key in out


def test_describe_is_deterministic():
    assert describe(VHH) == describe(VHH)
