#!/usr/bin/env python3
"""Regression: a failed reference download must not yield likely novel species.

Reproduces the GCA_917063945.1 failure mode: NCBI rate-limited type-strain
downloads, the ANI stage continued with a reduced reference set, and the
pipeline called novelty. After the fix, incomplete reference evidence must
degrade to ambiguous / check manually.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from speciesid_lib import reconcile_evidence  # noqa: E402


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


def mash_far() -> dict:
    return {
        "best_hit": {
            "species": "Salmonella sp.",
            "genus": "Salmonella",
            "accession": "GCF_UNNAMED.1",
            "distance": 0.12,
        },
        "species_summary": [],
        "candidate_species": ["Salmonella enterica"],
    }


def rrna_none() -> dict:
    return {
        "primary_source": "none",
        "primary_best_hit": None,
        "candidate_species": [],
        "from_reads": {"available": False},
        "from_assembly": {"available": True, "best_hit": None, "recovered_sequences": []},
    }


def test_reconcile_blocks_novelty_on_download_failure() -> None:
    ani = {
        "hits": [
            {
                "species": "Escherichia coli",
                "genus": "Escherichia",
                "accession": "GCF_000005845.2",
                "ani_pct": 78.0,
                "max_align_fraction_pct": 40.0,
                "align_fraction_ref_pct": 40.0,
                "align_fraction_query_pct": 38.0,
                "is_type_strain": True,
            }
        ],
        "best_hit": {
            "species": "Escherichia coli",
            "genus": "Escherichia",
            "accession": "GCF_000005845.2",
            "ani_pct": 78.0,
            "max_align_fraction_pct": 40.0,
        },
        "download_failures": ["GCF_000006945.2"],
        "query_failures": [],
        "comparison_failures": [],
        "comparisons_succeeded": 1,
        "genomes_selected": 2,
        "reference_genomes_tested": 1,
    }
    rec = reconcile_evidence(mash_far(), rrna_none(), ani, THRESHOLDS)
    assert rec["verdict"] != "likely novel species", rec
    assert rec["verdict"] == "ambiguous / check manually", rec
    assert any("GCF_000006945.2" in d for d in rec["disagreements"]), rec
    print("reconcile blocks novelty when a type-strain download failed")


def test_complete_low_ani_can_still_be_novel() -> None:
    ani = {
        "hits": [
            {
                "species": "Escherichia coli",
                "genus": "Escherichia",
                "accession": "GCF_000005845.2",
                "ani_pct": 78.0,
                "max_align_fraction_pct": 60.0,
                "is_type_strain": True,
            }
        ],
        "best_hit": {
            "species": "Escherichia coli",
            "genus": "Escherichia",
            "accession": "GCF_000005845.2",
            "ani_pct": 78.0,
            "max_align_fraction_pct": 60.0,
        },
        "download_failures": [],
        "query_failures": [],
        "comparison_failures": [],
        "comparisons_succeeded": 1,
        "genomes_selected": 1,
    }
    rec = reconcile_evidence(mash_far(), rrna_none(), ani, THRESHOLDS)
    assert rec["verdict"] == "likely novel species", rec
    print("complete low-ANI evidence can still be called novel")


def test_query_failure_blocks_novelty() -> None:
    ani = {
        "hits": [
            {
                "species": "Escherichia coli",
                "genus": "Escherichia",
                "accession": "GCF_000005845.2",
                "ani_pct": 78.0,
                "max_align_fraction_pct": 60.0,
                "is_type_strain": True,
            }
        ],
        "best_hit": {
            "species": "Escherichia coli",
            "genus": "Escherichia",
            "accession": "GCF_000005845.2",
            "ani_pct": 78.0,
            "max_align_fraction_pct": 60.0,
        },
        "download_failures": [],
        "query_failures": ["Salmonella enterica type-strain query (HTTP 429 after 6 attempts)"],
        "comparison_failures": [],
        "comparisons_succeeded": 1,
        "genomes_selected": 1,
    }
    rec = reconcile_evidence(mash_far(), rrna_none(), ani, THRESHOLDS)
    assert rec["verdict"] != "likely novel species", rec
    assert rec["verdict"] == "ambiguous / check manually", rec
    assert any("Salmonella enterica" in d for d in rec["disagreements"]), rec
    print("reconcile blocks novelty when an NCBI candidate search failed")


def test_empty_search_is_not_a_query_failure() -> None:
    from fetch_ncbi_genomes import http_get_json
    import fetch_ncbi_genomes as fetch

    class FakeClient:
        def get_json(self, url: str):
            return {}

    fetch.CLIENT = FakeClient()
    data, err = http_get_json("https://example.invalid/empty")
    assert err is None, err
    assert data == {}, data
    print("successful empty NCBI search is not recorded as a query failure")


def test_http_error_is_a_query_failure() -> None:
    from ncbi_http import NcbiRequestError
    import fetch_ncbi_genomes as fetch

    class FakeClient:
        def get_json(self, url: str):
            raise NcbiRequestError(url, "HTTP 404", 404)

    fetch.CLIENT = FakeClient()
    data, err = fetch.http_get_json("https://example.invalid/missing")
    assert data is None
    assert err and "404" in err, err
    print("HTTP 404 candidate search is recorded as a query failure")


def test_skani_skip_is_a_comparison_failure() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        refs = {
            "genomes": [
                {"accession": "GCF_GOOD.1", "fasta_path": "GCF_GOOD.1.fna.gz", "species": "Escherichia coli"},
                {"accession": "GCF_BAD.1", "fasta_path": "GCF_BAD.1.fna.gz", "species": "Salmonella enterica"},
            ],
            "download_failures": [],
            "query_failures": [],
        }
        (tmp_path / "refs.json").write_text(json.dumps(refs))
        (tmp_path / "skani.tsv").write_text(
            "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n"
            "GCF_GOOD.1.fna.gz\tquery.fna\t78.0\t60.0\t60.0\n"
        )
        (tmp_path / "skani.log").write_text(
            "WARN   GCF_BAD.1.fna.gz is not a valid fasta/fastq file; skipping.\n"
        )
        out_json = tmp_path / "ani.json"
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "bin" / "parse_skani.py"),
                "--skani-tsv", str(tmp_path / "skani.tsv"),
                "--refs-json", str(tmp_path / "refs.json"),
                "--skani-log", str(tmp_path / "skani.log"),
                "--out-json", str(out_json),
            ],
            check=True,
        )
        ani = json.loads(out_json.read_text())
        assert "GCF_BAD.1" in ani["comparison_failures"], ani
        rec = reconcile_evidence(mash_far(), rrna_none(), ani, THRESHOLDS)
        assert rec["verdict"] != "likely novel species", rec
        assert rec["verdict"] == "ambiguous / check manually", rec
        print("skani skip of an unreadable reference blocks a novel-species verdict")


def test_fetch_records_simulated_failure() -> None:
    refs = ROOT / "assets" / "test" / "refs"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        mash = tmp_path / "mash.json"
        rrna = tmp_path / "rrna.json"
        mash.write_text(json.dumps({"candidate_species": [], "best_hit": None}))
        rrna.write_text(json.dumps({"candidate_species": [], "primary_best_hit": None}))
        out_json = tmp_path / "refs.json"
        out_list = tmp_path / "refs.list"
        cmd = [
            sys.executable,
            str(ROOT / "bin" / "fetch_ncbi_genomes.py"),
            "--mash-json", str(mash),
            "--rrna-json", str(rrna),
            "--outdir", str(tmp_path / "refs"),
            "--cache-dir", str(tmp_path / "cache"),
            "--local-refs", str(refs),
            "--simulate-download-failure", "GCF_900000001.1",
            "--out-json", str(out_json),
            "--out-list", str(out_list),
        ]
        subprocess.run(cmd, check=True)
        data = json.loads(out_json.read_text())
        assert "GCF_900000001.1" in data["download_failures"], data
        kept = {g["accession"] for g in data["genomes"]}
        assert "GCF_900000001.1" not in kept, data
        assert "GCF_900000002.1" in kept, data
        print("fetch records a simulated download failure instead of dropping it silently")


def main() -> int:
    test_reconcile_blocks_novelty_on_download_failure()
    test_complete_low_ani_can_still_be_novel()
    test_fetch_records_simulated_failure()
    test_query_failure_blocks_novelty()
    test_empty_search_is_not_a_query_failure()
    test_http_error_is_a_query_failure()
    test_skani_skip_is_a_comparison_failure()
    print("download-failure regression tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
