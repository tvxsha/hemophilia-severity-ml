"""Tests for the VariantValidator response handling (MA-6).

These pin interpret() to the shape VariantValidator actually returns, so a
change at their end shows up as a failing test rather than as a silently
empty check. No network: every payload here is a recorded shape.
"""
import math

import pytest

from src.check_variantvalidator import interpret, protein_agrees

ACCEPTED = {
    "flag": "gene_variant",
    "NM_000132.3:c.6046C>T": {
        "hgvs_transcript_variant": "NM_000132.3:c.6046C>T",
        "hgvs_predicted_protein_consequence": {
            "tlr": "NP_000123.1:p.(Arg2016Trp)",
            "slr": "NP_000123.1:p.(R2016W)",
        },
        "validation_warnings": [],
    },
    "metadata": {},
}

REJECTED = {
    "flag": "warning",
    "validation_warnings_only": {
        "validation_warnings": [
            "NM_000132.3:c.30105A>C: Variant position 30105 is beyond the transcript"
        ],
        "hgvs_transcript_variant": "",
        "hgvs_predicted_protein_consequence": {},
    },
    "metadata": {},
}

NO_ENTRY = {"flag": "error", "metadata": {}}
HTTP_ERROR = {"flag": "http_error", "_detail": "HTTP 500"}
REQUEST_FAILED = {"flag": "request_failed", "_detail": "timed out"}


def test_accepted_returns_both_descriptions():
    verdict, vv_c, vv_p, note = interpret(ACCEPTED)
    assert verdict == "accepted"
    assert vv_c == "NM_000132.3:c.6046C>T"
    assert vv_p == "NP_000123.1:p.(Arg2016Trp)"
    assert note == ""


def test_rejected_carries_the_warning():
    verdict, vv_c, _, note = interpret(REJECTED)
    assert verdict == "rejected"
    assert vv_c is None
    assert "beyond the transcript" in note


def test_response_with_no_variant_entry_is_rejected():
    assert interpret(NO_ENTRY)[0] == "rejected"


@pytest.mark.parametrize("payload", [HTTP_ERROR, REQUEST_FAILED])
def test_network_problems_are_not_counted_as_rejections(payload):
    verdict, vv_c, vv_p, note = interpret(payload)
    assert verdict == "not_checked"
    assert (vv_c, vv_p) == (None, None)
    assert note


def test_metadata_and_flag_are_not_mistaken_for_a_variant():
    # Both are dicts at the top level; only the variant key should be read.
    verdict, vv_c, _, _ = interpret(ACCEPTED)
    assert vv_c == "NM_000132.3:c.6046C>T"


@pytest.mark.parametrize(
    "ours,theirs,expected",
    [
        ("p.Arg2016Trp", "NP_000123.1:p.(Arg2016Trp)", True),
        ("p.R2016W", "NP_000123.1:p.(Arg2016Trp)", True),   # one- vs three-letter
        ("p.Arg2016Ter", "NP_000123.1:p.(Arg2016*)", True),  # Ter vs *
        ("p.Arg1970Trp", "NP_000123.1:p.(Arg2016Trp)", False),
        ("p.Thr218Pro", "NP_000124.1:p.(Thr264Pro)", False),  # F9 mature vs precursor, +46
    ],
)
def test_protein_comparison_ignores_notation_but_not_position(ours, theirs, expected):
    assert protein_agrees(ours, theirs) is expected


@pytest.mark.parametrize(
    "ours,theirs",
    [
        (None, "NP_000123.1:p.(Arg2016Trp)"),
        ("p.Arg2016Trp", None),
        ("p.?", "NP_000123.1:p.(Arg2016Trp)"),
        ("p.(Gln241Argfs*4)", "NP_000124.1:p.(Gln241ArgfsTer4)"),  # frameshift: unreadable
    ],
)
def test_uncomparable_pairs_return_none(ours, theirs):
    assert protein_agrees(ours, theirs) is None
