#!/usr/bin/env python3
"""Query the PubMLST rMLST species-ID REST API.

Endpoint (Jolley et al.):
  POST https://rest.pubmlst.org/db/pubmlst_rmlst_seqdef_kiosk/schemes/1/sequence

This uploads the assembly to PubMLST. It is opt-in (--rmlst_use_api) because
unpublished genomes may not be allowed to leave the local environment.
Credentials, if required by a future protected route, are read from
--token / RMLST_API_TOKEN and are never hardcoded.

The script always exits 0 and writes a status JSON so a network or API failure
cannot fail the Nextflow run.
"""

from __future__ import annotations

import argparse
import base64
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json, extract_genus, normalize_species_name  # noqa: E402

DEFAULT_URL = "https://rest.pubmlst.org/db/pubmlst_rmlst_seqdef_kiosk/schemes/1/sequence"


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--assembly", required=True)
    p.add_argument("--url", default=DEFAULT_URL)
    p.add_argument("--token", default="")
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    out = Path(args.out_json)
    try:
        fasta = Path(args.assembly).read_bytes()
        payload = json.dumps({
            "base64": True,
            "details": True,
            "sequence": base64.b64encode(fasta).decode("ascii"),
        }).encode("utf-8")
        headers = {
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "species-id-nf/1.0",
        }
        token = args.token or os.environ.get("RMLST_API_TOKEN", "")
        if token:
            headers["Authorization"] = f"Bearer {token}"

        req = urllib.request.Request(args.url, data=payload, headers=headers, method="POST")
        with urllib.request.urlopen(req, timeout=180) as resp:
            data = json.loads(resp.read().decode("utf-8"))

        predictions = data.get("taxon_prediction") or []
        species_pred = None
        for pred in predictions:
            if str(pred.get("rank", "")).upper() == "SPECIES":
                species_pred = pred
                break
        if species_pred is None and predictions:
            species_pred = predictions[0]

        species = normalize_species_name(species_pred.get("taxon", "")) if species_pred else ""
        support = float(species_pred.get("support")) if species_pred and species_pred.get("support") is not None else None
        dump_json(out, {
            "status": "ok" if species else "no_match",
            "method": "pubmlst_rest_api",
            "message": "PubMLST rMLST species identification completed." if species else "PubMLST returned no species prediction.",
            "species": species or None,
            "genus": extract_genus(species) if species else None,
            "support_pct": support,
            "predictions": predictions,
            "n_exact_matches": len(data.get("exact_matches") or {}),
        })
        print(f"rMLST API: {species or 'no match'}")
        return 0
    except Exception as exc:
        dump_json(out, {
            "status": "error",
            "method": "pubmlst_rest_api",
            "message": str(exc),
            "species": None,
            "genus": None,
            "support_pct": None,
        })
        print(f"rMLST API failed (ignored): {exc}", file=sys.stderr)
        return 0


if __name__ == "__main__":
    sys.exit(main())
