#!/usr/bin/env python3
"""Advisory TYGS follow-up messages.

This module does not change species verdicts, thresholds, or reconciliation.
It only decides whether a finished result should be sent to the Type Strain
Genome Server (https://tygs.dsmz.de/) and writes a short reason.
"""

from __future__ import annotations

from typing import Any, Optional


TYGS_URL = "https://tygs.dsmz.de/"


def _best_ani(ani_res: dict[str, Any]) -> Optional[dict[str, Any]]:
    return ani_res.get("best_hit")


def tygs_followup(
    rec: dict[str, Any],
    mash_res: dict[str, Any],
    rrna_res: dict[str, Any],
    ani_res: dict[str, Any],
) -> dict[str, Any]:
    """Return whether TYGS is recommended and the specific reasons.

    A clean, high-confidence confirmation gets no TYGS message. Every other
    outcome gets at least one short reason.
    """
    reasons: list[str] = []
    verdict = rec.get("verdict") or ""
    confidence = rec.get("confidence") or ""
    thresholds = rec.get("thresholds_used") or {}
    ani_low = float(thresholds.get("ani_borderline_low_pct", 94.0))
    ani_sp = float(thresholds.get("ani_species_pct", 95.0))
    ani_margin = float(thresholds.get("ani_multi_species_margin_pct", 0.5))
    ani_min_af = float(thresholds.get("ani_min_aligned_fraction_pct", 50.0))

    ani_best = _best_ani(ani_res)
    hits = ani_res.get("hits") or []
    r16s = rrna_res.get("primary_best_hit")
    disagreements = rec.get("disagreements") or []

    incomplete = bool(
        rec.get("incomplete_ani_evidence")
        or rec.get("reference_download_failures")
        or rec.get("reference_query_failures")
        or rec.get("reference_comparison_failures")
    )
    if incomplete:
        reasons.append("reference retrieval failed: rerun first, then TYGS if still unresolved")

    if ani_best and ani_low <= float(ani_best.get("ani_pct", 0)) < ani_sp:
        reasons.append(f"ANI {float(ani_best['ani_pct']):.1f}% is in the borderline zone")

    if verdict == "likely novel species" or (
        ani_best and float(ani_best.get("ani_pct", 0)) < ani_low and not incomplete
    ):
        reasons.append(f"no type strain reached {ani_low:.0f}% ANI: possible novel species")

    type_hits = [
        h for h in hits
        if h.get("is_type_strain") and float(h.get("max_align_fraction_pct", 0)) >= ani_min_af
    ]
    type_hits.sort(key=lambda h: float(h.get("ani_pct", 0)), reverse=True)
    if len(type_hits) >= 2:
        top, second = type_hits[0], type_hits[1]
        if (
            top.get("species", "").lower() != second.get("species", "").lower()
            and float(top.get("ani_pct", 0)) >= ani_sp
            and float(second.get("ani_pct", 0)) >= ani_sp
            and (float(top["ani_pct"]) - float(second["ani_pct"])) <= ani_margin
        ):
            reasons.append(
                "top two type strains are within "
                f"{ani_margin:.1f}% ANI of each other (possible synonyms)"
            )

    if r16s and ani_best and r16s.get("genus") and ani_best.get("genus"):
        if r16s["genus"].lower() != ani_best["genus"].lower():
            reasons.append("16S genus disagrees with the ANI call")

    mixed = False
    if rrna_res.get("reads_vs_assembly_genus_agree") is False:
        mixed = True
    if ani_best and float(ani_best.get("ani_pct", 0)) >= ani_sp and float(ani_best.get("max_align_fraction_pct", 100)) < ani_min_af:
        mixed = True
    if any("mixed" in d.lower() or "contamination" in d.lower() for d in disagreements):
        mixed = True
    if mixed:
        reasons.append("possible mixed culture")

    mash_best = mash_res.get("best_hit")
    if mash_best and ani_best and mash_best.get("genus") and ani_best.get("genus"):
        if mash_best["genus"].lower() != ani_best["genus"].lower():
            reasons.append("Mash genus disagrees with the ANI call")

    if verdict.startswith("confirmed ") and ani_best and not ani_best.get("is_type_strain"):
        reasons.append("top ANI hit is not an annotated type strain")

    if not r16s:
        reasons.append("16S rRNA was not recovered, so the genus cross-check is incomplete")

    clean_confirmation = (
        verdict.startswith("confirmed ")
        and confidence == "high"
        and not disagreements
        and not incomplete
        and not reasons
    )
    if clean_confirmation:
        return {
            "recommended": False,
            "url": TYGS_URL,
            "reasons": [],
            "message": "",
        }

    if not reasons:
        reasons.append("result is not a clean high-confidence confirmation")

    # Keep order stable and drop duplicates.
    uniq: list[str] = []
    for reason in reasons:
        if reason not in uniq:
            uniq.append(reason)

    message = (
        f"Follow up with TYGS ({TYGS_URL}): " + "; ".join(uniq)
    )
    return {
        "recommended": True,
        "url": TYGS_URL,
        "reasons": uniq,
        "message": message,
    }
