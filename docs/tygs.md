# When to follow up with TYGS

The pipeline is a local screen. The Type Strain Genome Server ([https://tygs.dsmz.de/](https://tygs.dsmz.de/)) is the follow-up for any result that is not a clean, high-confidence confirmation.

A clean confirmation is a `confirmed <species>` call with high confidence, a complete ANI reference set, recovered 16S that does not conflict at genus level, and no other disagreement. Those reports do not recommend TYGS.

TYGS is recommended, with a short reason, when any of the following is true:

| Trigger | Example reason |
|---|---|
| Borderline ANI | `ANI 94.5% is in the borderline zone` |
| No type strain reached 94% ANI | `no type strain reached 94% ANI: possible novel species` |
| Two type strains within 0.5% ANI | `top two type strains are within 0.5% ANI of each other (possible synonyms)` |
| 16S genus disagrees with ANI | `16S genus disagrees with the ANI call` |
| Mixed culture or contamination signal | `possible mixed culture` |
| Reference search, download, or comparison failed | `reference retrieval failed: rerun first, then TYGS if still unresolved` |
| Mash genus disagrees with ANI | `Mash genus disagrees with the ANI call` |
| Confirming hit is not a type strain | `top ANI hit is not an annotated type strain` |
| 16S was not recovered | `16S rRNA was not recovered, so the genus cross-check is incomplete` |

This advice does not change the verdict or the thresholds. For a failed reference retrieval, rerun first. Use TYGS if the result is still unresolved.

The recommendation is written to:

- the per-sample text report, under `TYGS FOLLOW-UP`
- the summary TSV columns `tygs_followup` and `tygs_reason`
- the per-sample JSON under `reconciliation.tygs_followup`

The pipeline does not currently emit a MultiQC or HTML report.
