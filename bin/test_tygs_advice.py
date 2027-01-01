#!/usr/bin/env python3
"""TYGS advisory tests: clean confirmations stay silent; each trigger fires."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import reconcile_evidence  # noqa: E402
from tygs_advice import tygs_followup  # noqa: E402


THRESHOLDS = {
    "ani_species_pct": 95.0,
    "ani_borderline_low_pct": 94.0,
    "ani_min_aligned_fraction_pct": 50.0,
    "ani_multi_species_margin_pct": 0.5,
    "mash_species_distance": 0.05,
    "mash_borderline_distance": 0.07,
    "mash_max_distance_screen": 0.25,
    "rrna16s_species_pct": 98.7,
    "rrna16s_genus_pct": 94.5,
    "rrna16s_min_length_bp": 800,
    "ani_min_successful_comparisons": 1,
}


def hit(species: str, ani: float, af: float = 80.0, typed: bool = True, acc: str = "GCF_1") -> dict:
    genus = species.split()[0]
    return {
        "species": species,
        "genus": genus,
        "accession": acc,
        "ani_pct": ani,
        "max_align_fraction_pct": af,
        "align_fraction_ref_pct": af,
        "align_fraction_query_pct": af,
        "is_type_strain": typed,
    }


def ani_res(hits: list[dict], **extra) -> dict:
    data = {
        "hits": hits,
        "best_hit": hits[0] if hits else None,
        "download_failures": [],
        "query_failures": [],
        "comparison_failures": [],
        "comparisons_succeeded": max(1, len(hits)),
    }
    data.update(extra)
    return data


def mash_for(species: str, distance: float = 0.01) -> dict:
    genus = species.split()[0]
    best = {"species": species, "genus": genus, "accession": "GCF_M", "distance": distance}
    return {"best_hit": best, "species_summary": [best], "candidate_species": [species]}


def rrna_for(species: str) -> dict:
    genus = species.split()[0]
    best = {"species": species, "genus": genus, "pident": 99.5, "alignment_length": 1400}
    return {
        "primary_source": "reads",
        "primary_best_hit": best,
        "reads_vs_assembly_genus_agree": True,
        "from_reads": {"available": True},
        "from_assembly": {"available": True},
    }


def advice(mash, rrna, ani):
    rec = reconcile_evidence(mash, rrna, ani, THRESHOLDS)
    return rec, tygs_followup(rec, mash, rrna, ani)


def test_clean_confirmation_has_no_tygs_message() -> None:
    rec, tygs = advice(
        mash_for("Salmonella enterica"),
        rrna_for("Salmonella enterica"),
        ani_res([hit("Salmonella enterica", 98.68, 88.9)]),
    )
    assert rec["verdict"] == "confirmed Salmonella enterica", rec
    assert rec["confidence"] == "high", rec
    assert tygs["recommended"] is False, tygs
    assert tygs["reasons"] == [], tygs
    assert tygs["message"] == "", tygs
    print("clean confirmation has no TYGS message")


def test_borderline_ani() -> None:
    rec, tygs = advice(
        mash_for("Salmonella enterica", 0.055),
        rrna_for("Salmonella enterica"),
        ani_res([hit("Salmonella enterica", 94.5)]),
    )
    assert tygs["recommended"] is True, tygs
    assert any("ANI 94.5% is in the borderline zone" == r for r in tygs["reasons"]), tygs
    print("borderline ANI triggers TYGS")


def test_possible_novel() -> None:
    rec, tygs = advice(
        mash_for("Bacillus spizizenii", 0.062),
        rrna_for("Bacillus subtilis"),
        ani_res([hit("Bacillus inaquosorum", 92.95)]),
    )
    assert rec["verdict"] == "likely novel species", rec
    assert tygs["recommended"] is True, tygs
    assert any("possible novel species" in r for r in tygs["reasons"]), tygs
    print("possible novel species triggers TYGS")


def test_possible_synonyms() -> None:
    rec, tygs = advice(
        mash_for("Species alpha"),
        rrna_for("Species alpha"),
        ani_res([
            hit("Species alpha", 98.2, acc="GCF_A"),
            hit("Species beta", 97.9, acc="GCF_B"),
        ]),
    )
    assert tygs["recommended"] is True, tygs
    assert any("possible synonyms" in r for r in tygs["reasons"]), tygs
    print("close type-strain ANI triggers TYGS synonym follow-up")


def test_16s_genus_disagrees() -> None:
    rrna = rrna_for("Escherichia coli")
    rec, tygs = advice(
        mash_for("Salmonella enterica"),
        rrna,
        ani_res([hit("Salmonella enterica", 98.6)]),
    )
    assert tygs["recommended"] is True, tygs
    assert any(r == "16S genus disagrees with the ANI call" for r in tygs["reasons"]), tygs
    print("16S genus disagreement triggers TYGS")


def test_possible_mixed_culture() -> None:
    rrna = rrna_for("Salmonella enterica")
    rrna["reads_vs_assembly_genus_agree"] = False
    rec, tygs = advice(
        mash_for("Salmonella enterica"),
        rrna,
        ani_res([hit("Salmonella enterica", 98.6)]),
    )
    assert tygs["recommended"] is True, tygs
    assert any(r == "possible mixed culture" for r in tygs["reasons"]), tygs
    print("mixed-culture signal triggers TYGS")


def test_reference_retrieval_failed() -> None:
    rec, tygs = advice(
        mash_for("Salmonella enterica"),
        rrna_for("Salmonella enterica"),
        ani_res(
            [hit("Escherichia coli", 78.0)],
            download_failures=["GCF_000006945.2"],
            comparisons_succeeded=1,
        ),
    )
    assert rec["verdict"] != "likely novel species", rec
    assert tygs["recommended"] is True, tygs
    assert any("reference retrieval failed: rerun first, then TYGS if still unresolved" == r for r in tygs["reasons"]), tygs
    print("reference retrieval failure triggers rerun-then-TYGS advice")


def main() -> int:
    test_clean_confirmation_has_no_tygs_message()
    test_borderline_ani()
    test_possible_novel()
    test_possible_synonyms()
    test_16s_genus_disagrees()
    test_possible_mixed_culture()
    test_reference_retrieval_failed()
    print("TYGS advisory tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
