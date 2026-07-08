#!/usr/bin/env python3

from __future__ import annotations

import csv
import shutil
import tempfile
import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import random

import immune_pipeline
from immune_pipeline import (
    PipelineStats,
    SequenceRecord,
    dense_distance_matrix,
    deduplicate,
    dense_prim_mst,
    make_parser,
    run_pipeline,
    sequence_distance,
    translate_dna,
    vectorized_distance_matrix,
    vectorized_prim_mst,
)


class ImmunePipelineTests(unittest.TestCase):
    def test_translate_dna_standard_code(self) -> None:
        self.assertEqual(translate_dna("ATGGAAACCTAA", frame=0), "MET*")
        self.assertEqual(translate_dna("AATGGAAACCTAA", frame=1), "MET*")

    def test_sequence_distance_gap_policies(self) -> None:
        left = "ACGT--AA"
        right = "AC-TGGAT"
        self.assertEqual(sequence_distance(left, right, gap_policy="count", normalize=False), 4)
        self.assertEqual(
            sequence_distance(left, right, gap_policy="ignore-pairwise", normalize=False),
            1,
        )
        self.assertEqual(
            sequence_distance(left, right, gap_policy="ignore-double-gap", normalize=False),
            4,
        )

    def test_deduplicate_preserves_clean_id_and_counts_sources(self) -> None:
        stats = PipelineStats()
        records = [
            SequenceRecord("seq1", "ACGT", source_ids=["row1"]),
            SequenceRecord("seq2", "ACGT", source_ids=["row2"]),
            SequenceRecord("seq3", "ACGA", source_ids=["row3"]),
        ]
        deduped = deduplicate(records, stats)
        self.assertEqual(len(deduped), 2)
        self.assertEqual(deduped[0].record_id, "seq1")
        self.assertEqual(deduped[0].count, 2)
        self.assertEqual(deduped[0].source_ids, ["row1", "row2"])

    def test_dense_prim_mst(self) -> None:
        records = [
            SequenceRecord("A", "AAAA"),
            SequenceRecord("B", "AAAT"),
            SequenceRecord("C", "AATT"),
            SequenceRecord("D", "TTTT"),
        ]
        mst = dense_prim_mst(records, gap_policy="count", normalize_distances=False)
        self.assertEqual(len(mst), 3)
        self.assertEqual(sum(edge[2] for edge in mst), 4)

    @unittest.skipIf(immune_pipeline.np is None, "numpy not available")
    def test_vectorized_prim_mst_matches_dense(self) -> None:
        rng = random.Random(1234)
        alphabet = "ACGT-"
        records = [
            SequenceRecord(f"s{i}", "".join(rng.choice(alphabet) for _ in range(120)))
            for i in range(150)
        ]
        for gap_policy in ("count", "ignore-pairwise", "ignore-double-gap"):
            for normalize in (False, True):
                dense = dense_prim_mst(records, gap_policy, normalize)
                vectorized = vectorized_prim_mst(records, gap_policy, normalize)
                self.assertEqual(len(dense), len(vectorized))
                for (d_from, d_to, d_dist), (v_from, v_to, v_dist) in zip(dense, vectorized):
                    self.assertEqual((d_from, d_to), (v_from, v_to))
                    self.assertAlmostEqual(d_dist, v_dist, places=9)

    @unittest.skipIf(immune_pipeline.np is None, "numpy not available")
    def test_vectorized_distance_matrix_matches_dense(self) -> None:
        rng = random.Random(5678)
        alphabet = "ACGT-"
        records = [
            SequenceRecord(f"s{i}", "".join(rng.choice(alphabet) for _ in range(80)))
            for i in range(40)
        ]
        for gap_policy in ("count", "ignore-pairwise", "ignore-double-gap"):
            for normalize in (False, True):
                dense = dense_distance_matrix(records, gap_policy, normalize)
                vectorized = vectorized_distance_matrix(records, gap_policy, normalize)
                for row_dense, row_vectorized in zip(dense, vectorized):
                    for value_dense, value_vectorized in zip(row_dense, row_vectorized):
                        self.assertAlmostEqual(value_dense, value_vectorized, places=9)


    @unittest.skipIf(shutil.which("mafft") is None, "mafft not available on PATH")
    def test_reference_hits_use_pretranslation_alphabet(self) -> None:
        # Regression test: reference FASTAs (e.g. IMGT germline sets) are
        # nucleotide, so --translate must not run before reference-hit
        # annotation, or query/reference alphabets stop matching.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            query_fasta = tmp_path / "query.fasta"
            query_fasta.write_text(
                ">seq1\nATGAAACCCTTTGGCTAA\n"
                ">seq2\nATGAAACCCTTTGGATAA\n"
            )
            reference_fasta = tmp_path / "reference.fasta"
            reference_fasta.write_text(">ref1|ref1\nATGAAACCCTTTGGCTAA\n")

            output_dir = tmp_path / "out"
            args = make_parser().parse_args(
                [
                    "--input-fasta", str(query_fasta),
                    "--output-dir", str(output_dir),
                    "--prefix", "regress",
                    "--alphabet", "dna",
                    "--no-dedup",
                    "--translate",
                    "--frame", "0",
                    "--reference-fasta", str(reference_fasta),
                    "--reference-mode", "local",
                    "--mafft-mode", "fast",
                    "--conda-env", "",
                ]
            )
            report = run_pipeline(args)

            hits_path = Path(report["outputs"]["reference_hits_tsv"])
            with hits_path.open(newline="") as handle:
                rows = {row["record_id"]: row for row in csv.DictReader(handle, delimiter="\t")}

            self.assertEqual(rows["seq1"]["best_reference_id"], "ref1")
            self.assertAlmostEqual(float(rows["seq1"]["identity"]), 1.0, places=6)


if __name__ == "__main__":
    unittest.main()
