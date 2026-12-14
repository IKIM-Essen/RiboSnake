"""Offline provenance and real competitor-collision checks for the public pilot."""

from __future__ import annotations

import copy
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/build_species_pilot.py"
BUNDLE = ROOT / "resources/species/v3v4-pathogen-pilot-20261214"
SPEC = importlib.util.spec_from_file_location("species_pilot_builder", SCRIPT)
BUILDER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BUILDER)


class SpeciesPilotBuilderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.snapshot = BUILDER.load_snapshot(BUNDLE)
        cls.records = {row["accession"]: row for row in cls.snapshot["records"]}
        cls.source_sequences = BUILDER.read_fasta(cls.snapshot["fasta"])
        cls.sequences = BUILDER.read_fasta((BUNDLE / "references.fasta").read_bytes())
        with (BUNDLE / "taxonomy.tsv").open(encoding="utf-8", newline="") as handle:
            cls.taxonomy = {row["reference_id"]: row for row in csv.DictReader(handle, delimiter="\t")}

    def test_complete_source_archive_rebuilds_every_bundle_file_byte_for_byte(self):
        with tempfile.TemporaryDirectory(prefix="species pilot rebuild ") as temp:
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--source-bundle", str(BUNDLE), "--output-dir", temp],
                text=True, capture_output=True, check=True,
            )
            self.assertEqual(json.loads(result.stdout)["included_records"], 952)
            original = {str(path.relative_to(BUNDLE)): path.read_bytes() for path in BUNDLE.rglob("*") if path.is_file()}
            rebuilt = {str(path.relative_to(temp)): path.read_bytes() for path in Path(temp).rglob("*") if path.is_file()}
            self.assertEqual(set(original), set(rebuilt))
            for name in sorted(original):
                with self.subTest(file=name):
                    self.assertEqual(original[name], rebuilt[name])

    def test_panel_contract_and_exclusions_do_not_assert_validation(self):
        manifest = json.loads((BUNDLE / "manifest.json").read_bytes())
        coverage = json.loads((BUNDLE / "coverage.json").read_bytes())
        self.assertEqual(manifest["schema_version"], 1)
        self.assertEqual(manifest["assay"], BUILDER.ASSAY)
        self.assertEqual(manifest["coverage"]["status"], "bounded_panel")
        self.assertEqual(manifest["validations"], [])
        self.assertEqual(coverage["source_records"], 1050)
        self.assertEqual(coverage["included_records"], 952)
        self.assertEqual(coverage["excluded_by_reason"], {"ambiguous_insert_bases": 84, "no_eligible_primer_pair": 14})
        self.assertEqual(coverage["included_length_range"], [420, 460])
        self.assertEqual(set(self.sequences), set(self.taxonomy))
        self.assertEqual(len(self.source_sequences), 1050)
        self.assertEqual(len(self.sequences), 952)
        for sequence in self.sequences.values():
            self.assertTrue(set(sequence) <= set("ACGT"))
            self.assertTrue(400 <= len(sequence) <= 470)
        self.assertEqual(manifest["reference_fasta_sha256"], BUILDER.sha256((BUNDLE / "references.fasta").read_bytes()))
        self.assertEqual(manifest["reference_taxonomy_sha256"], BUILDER.sha256((BUNDLE / "taxonomy.tsv").read_bytes()))
        with (BUNDLE / "exclusions.tsv").open(encoding="utf-8", newline="") as handle:
            excluded = {row["reference_id"] for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(excluded | set(self.sequences), set(self.source_sequences))
        self.assertFalse(excluded & set(self.sequences))

    def test_real_cross_species_competitors_survive_without_synonym_collapse(self):
        pairs = (
            ("NR_117683.1", "Klebsiella pneumoniae", "NR_134062.1", "Klebsiella quasipneumoniae"),
            ("NR_114742.1", "Enterococcus faecium", "AY683836.2", "Enterococcus lactis"),
            ("NR_114471.1", "Pseudomonas aeruginosa", "KC522362.1", "Pseudomonas paraeruginosa"),
        )
        for left, left_name, right, right_name in pairs:
            with self.subTest(left=left, right=right):
                self.assertEqual(self.sequences[left], self.sequences[right])
                self.assertEqual(self.taxonomy[left]["species"], left_name)
                self.assertEqual(self.taxonomy[right]["species"], right_name)
        # A reviewed record's exact unreviewed competitor must still be present.
        self.assertEqual(self.taxonomy["NR_114742.1"]["record_status"], "reviewed")
        self.assertEqual(self.taxonomy["AY683836.2"]["record_status"], "unreviewed")
        self.assertEqual(self.records["KC522362.1"]["processed_species_harmonized"], "Pseudomonas aeruginosa")

    def test_flagged_source_label_conflicts_retain_sequences_and_original_labels(self):
        cases = (
            ("MN889306.1", "Acinetobacter baumannii", "NR_044454.1", "Acinetobacter soli"),
            ("MF144500.1", "Pseudomonas aeruginosa", "NR_042435.1", "Pseudomonas nitroreducens"),
        )
        for accession, species, witness, witness_species in cases:
            with self.subTest(accession=accession):
                self.assertEqual(self.taxonomy[accession]["species"], species)
                self.assertEqual(self.taxonomy[accession]["record_status"], "conflict")
                self.assertEqual(self.taxonomy[witness]["species"], witness_species)
                self.assertEqual(self.sequences[accession], self.sequences[witness])

    def test_unresolved_names_stay_eligible_as_unnamed_competitors(self):
        accession = "AB018210.1"
        record = copy.deepcopy(self.records[accession])
        for label in (
            "Acinetobacter sp. isolate 1", "uncultured bacterium",
            "Pseudomonas cf. aeruginosa", "Pseudomonas aff. aeruginosa",
            "Klebsiella pneumoniae complex", "Enterococcus faecium group",
        ):
            with self.subTest(label=label):
                record["original_organism"] = label
                evaluated = BUILDER.evaluate_record(record, self.source_sequences[accession])
                self.assertTrue(evaluated["included"])
                self.assertEqual(evaluated["species"], "")
                self.assertEqual(evaluated["sequence"], self.sequences[accession])
        self.assertEqual(
            BUILDER.original_organism({"original_organism": "Pseudomonas paraeruginosa", "organism": "Pseudomonas aeruginosa"}),
            ("Pseudomonas paraeruginosa", "metadata.original_organism"),
        )
        for comment in ("", "PROVISIONAL REFSEQ:", "UNREVIEWED REFSEQ:"):
            self.assertEqual(BUILDER.record_status({"accession": "NR_000001.1", "ncbi_comment": comment}), "unreviewed")

    def test_source_sequence_and_archived_extraction_disagreement_fail(self):
        accession = "AB018210.1"
        record = copy.deepcopy(self.records[accession])
        sequence = self.source_sequences[accession]
        altered = ("C" if sequence[0] != "C" else "G") + sequence[1:]
        with self.assertRaisesRegex(ValueError, "Source sequence checksum/length mismatch"):
            BUILDER.evaluate_record(record, altered)
        record["processed_clean_v3v4_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "differs from original analysis"):
            BUILDER.evaluate_record(record, sequence)

    def test_both_strands_produce_the_archived_primer_excluded_insert(self):
        accession = "AB018210.1"
        forward = BUILDER.extract_v3v4(self.source_sequences[accession])
        reverse = BUILDER.extract_v3v4(BUILDER.reverse_complement(self.source_sequences[accession]))
        self.assertEqual(forward["sequence"], self.sequences[accession])
        self.assertEqual(reverse["sequence"], self.sequences[accession])
        self.assertEqual(forward["orientation"], "+")
        self.assertEqual(reverse["orientation"], "-")
        self.assertEqual(len(forward["sequence"]), forward["primer_inclusive_length"] - len(BUILDER.FORWARD) - len(BUILDER.REVERSE))


if __name__ == "__main__":
    unittest.main()
