#!/usr/bin/env python3
"""Write a clean skip record when optional rMLST is not configured."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from speciesid_lib import dump_json  # noqa: E402

SKIP_MESSAGE = (
    "rMLST was requested but is not configured. The rMLST allele database cannot be "
    "packaged or redistributed; each user must register at https://pubmlst.org/, accept "
    "the rMLST licence, and supply their own local copy with --rmlst_db. Alternatively "
    "opt in to the PubMLST species-ID REST API with --rmlst_use_api (this uploads the "
    "assembly to PubMLST). The rest of the identification continued without rMLST."
)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--out-json", required=True)
    p.add_argument("--reason", default="not_configured")
    p.add_argument("--message", default="")
    args = p.parse_args()
    if args.message:
        message = args.message
    elif args.reason == "not_run":
        message = "rMLST stage was not run (optional; off by default)."
    else:
        message = SKIP_MESSAGE
    dump_json(Path(args.out_json), {
        "status": "skipped",
        "reason": args.reason,
        "message": message,
        "species": None,
        "genus": None,
        "support_pct": None,
        "method": None,
    })
    print(message)
    return 0


if __name__ == "__main__":
    sys.exit(main())
