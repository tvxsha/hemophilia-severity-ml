"""Run with: pytest"""
import math

from src.utils import (infer_variant_type, parse_factor_level, parse_protein_change,
                       severity_from_level)


def test_protein_change():
    assert parse_protein_change("p.Arg2016Trp") == ("R", 2016, "W")
    assert parse_protein_change("p.(Arg2016Trp)") == ("R", 2016, "W")
    assert parse_protein_change("p.Arg2116*") == ("R", 2116, "*")
    assert parse_protein_change("p.Arg2116Ter") == ("R", 2116, "*")
    assert parse_protein_change(None) == (None, None, None)


def test_variant_type():
    assert infer_variant_type("c.6046C>T", "p.Arg2016Trp") == "missense"
    assert infer_variant_type("c.6496C>T", "p.Arg2166*") == "nonsense"
    assert infer_variant_type("c.1271+1G>A", None) == "splice"
    assert infer_variant_type("inv22", None) == "inversion"
    assert infer_variant_type("c.2945del", "p.Asn982fs") == "frameshift"


def test_severity():
    assert parse_factor_level("<1") == 0.5
    assert parse_factor_level("2-3") == 2.5
    assert math.isnan(parse_factor_level(""))
    assert severity_from_level(0.5) == "severe"
    assert severity_from_level(1) == "moderate"
    assert severity_from_level(5) == "moderate"
    assert severity_from_level(12) == "mild"
    # TODO (task T4.5): add 30+ real variants from the papers with their known type.