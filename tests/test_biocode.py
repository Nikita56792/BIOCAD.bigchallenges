"""Юнит-тесты BIOCODE core (без внешних бинарей — чистая логика на фикстурах).

Запуск:
    /opt/miniconda3/envs/bv2026_msa/bin/python -m unittest EDU.tests.test_biocode
или из каталога EDU:
    python -m unittest tests.test_biocode
"""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # EDU на путь

from biocode import annotate, ancestral, grouping, io, mutations, validate
from biocode import ranking
from biocode.clades import confident_clades
from biocode.config import RunConfig
from biocode.model import Group, Mutation, SequenceRecord, TreeResult
from biocode.trees import mrbayes, compare

_FIXTURES = Path(__file__).resolve().parent.parent / "biocode" / "_fixtures"


# синтетическая AIRR-строка: region-столбцы конкатенируются в sequence_alignment
def _airr_row():
    fwr1 = "GAGGTGCAGCTG"   # 12
    cdr1 = "GGATTC"          # 6
    fwr2 = "TGGGTC"          # 6
    cdr2 = "ATTAGT"          # 6
    fwr3 = "AGAGCC"          # 6
    cdr3 = "GCGAAAGAT"       # 9
    fwr4 = "TGGGGC"          # 6
    aln = fwr1 + cdr1 + fwr2 + cdr2 + fwr3 + cdr3 + fwr4
    return {"sequence_id": "s1", "fwr1": fwr1, "cdr1": cdr1, "fwr2": fwr2,
            "cdr2": cdr2, "fwr3": fwr3, "cdr3": cdr3, "fwr4": fwr4,
            "sequence_alignment": aln}


class TestAnnotate(unittest.TestCase):
    def test_regions_valid_and_spans(self):
        row = _airr_row()
        self.assertTrue(annotate.regions_valid(row))
        spans = annotate.regions_from_row(row)
        self.assertEqual(spans["FR1"], (0, 12))
        self.assertEqual(spans["CDR1"], (12, 18))
        self.assertEqual(spans["CDR3"], (36, 45))
        self.assertEqual(spans["FR4"], (45, 51))

    def test_labeled_residues_align_to_seq(self):
        row = _airr_row()
        seq, labels = annotate.labeled_residues(row)
        self.assertEqual(len(seq), len(labels))
        self.assertEqual(labels[0], "FR1")
        self.assertEqual(labels[12], "CDR1")
        self.assertEqual(labels[-1], "FR4")

    def test_project_onto_msa_travels_with_residues(self):
        # две последовательности; во второй вставлен гэп → метки должны «поехать» с остатками
        labeled = {"a": ["FR1", "FR1", "CDR1"], "b": ["FR1", "FR1", "CDR1"]}
        msa = {"a": "AC-G", "b": "ACTG"}
        track = annotate.project_onto_msa(labeled, msa)
        self.assertEqual([t["region"] for t in track], ["FR1", "FR1", "CDR1", "CDR1"])
        self.assertAlmostEqual(track[2]["purity"], 1.0)

    def test_germline_consensus_mode(self):
        self.assertEqual(annotate.germline_consensus(["ACGT", "ACGT", "TTTT"]), "ACGT")
        self.assertEqual(annotate.germline_consensus(["", None]), None)


class TestAncestral(unittest.TestCase):
    def test_parse_state_file(self):
        content = (
            "# comment line\n"
            "Node\tSite\tState\tp_A\tp_C\tp_G\tp_T\n"
            "Node1\t1\tA\t1\t0\t0\t0\n"
            "Node1\t3\tG\t0\t0\t1\t0\n"       # намеренно вне порядка
            "Node1\t2\tC\t0\t1\t0\t0\n"
            "Node2\t1\tT\t0\t0\t0\t1\n"
            "Node2\t2\tT\t0\t0\t0\t1\n"
        )
        with tempfile.NamedTemporaryFile("w", suffix=".state", delete=False) as f:
            f.write(content); p = f.name
        anc = ancestral.parse_state_file(p)
        self.assertEqual(anc["Node1"], "ACG")   # отсортировано по Site
        self.assertEqual(anc["Node2"], "TT")


class TestMutations(unittest.TestCase):
    def test_classify_synonymous_vs_replacement(self):
        # кодон CTG (Leu). child aligned = "CTG"+..., ref заменяет 3-ю позицию.
        child = "CTG"
        self.assertEqual(mutations._classify(child, 2, "A"), "synonymous")   # CTA=Leu == CTG=Leu
        self.assertEqual(mutations._classify(child, 0, "A"), "replacement")  # ATG=Met != CTG=Leu
        self.assertEqual(mutations._classify("CTN", 0, "A"), "unknown")      # N в кодоне


class TestValidate(unittest.TestCase):
    def _rec(self, sid, seq, **kw):
        return SequenceRecord(id=sid, seq=seq, locus=kw.get("locus", "IGH"))

    def test_single_sequence_and_dup(self):
        issues = validate.validate_records([self._rec("a", "ACGTACGT")])
        self.assertTrue(any(i.code == "single_sequence" for i in issues))
        recs = [self._rec("a", "ACGTACGT"), self._rec("a", "ACGTACGT"),
                self._rec("b", "ACGTACGT")]
        issues = validate.validate_records(recs)
        self.assertTrue(any(i.code == "duplicate_id" for i in issues))
        self.assertTrue(validate.has_errors(issues))

    def test_non_acgt_and_short(self):
        recs = [self._rec("a", "ACGTACGTACGTACGTACGT"),
                self._rec("b", "ACGTACGTACGTACGTACGT"),
                self._rec("c", "ACGXZ")]
        issues = validate.validate_records(recs)
        self.assertTrue(any(i.code == "non_acgt" for i in issues))
        self.assertTrue(any(i.code == "short_sequence" for i in issues))

    def test_alignment_length_mismatch(self):
        issues = validate.validate_alignment({"a": "ACGT", "b": "ACG"})
        self.assertTrue(any(i.code == "align_length_mismatch" for i in issues))
        self.assertEqual(validate.validate_alignment({"a": "ACGT", "b": "ACGT"}), [])


class TestGrouping(unittest.TestCase):
    def test_group_by_and_outgroup(self):
        cfg = RunConfig(group_by="v_j_gene", min_group_size=2)
        recs = [
            SequenceRecord(id="a", seq="ACGTACGT", v_gene="IGHV1-18", j_gene="IGHJ4",
                           germline="ACGTACGT"),
            SequenceRecord(id="b", seq="ACGTTCGT", v_gene="IGHV1-18", j_gene="IGHJ4",
                           germline="ACGTACGT"),
            SequenceRecord(id="c", seq="TTTTTTTT", v_gene="IGHV3-7", j_gene="IGHJ6",
                           germline="TTTTTTTT"),
        ]
        groups = grouping.group_records(recs, cfg)
        self.assertEqual(len(groups), 2)
        g = next(x for x in groups if x.key == "IGHV1-18_IGHJ4")
        self.assertEqual(g.size, 2)
        self.assertIsNotNone(g.outgroup)
        self.assertEqual(g.outgroup.seq, "ACGTACGT")
        self.assertTrue(g.outgroup.id.startswith("GERMLINE_"))

    def test_analyzable_split(self):
        cfg = RunConfig(min_group_size=3)
        big = Group(key="k1", v_gene="V", j_gene="J",
                    records=[SequenceRecord(id=str(i), seq="A") for i in range(5)])
        small = Group(key="k2", v_gene="V", j_gene="J",
                      records=[SequenceRecord(id="x", seq="A")])
        ok, skip = grouping.analyzable([big, small], cfg)
        self.assertEqual([g.key for g in ok], ["k1"])
        self.assertEqual([g.key for g in skip], ["k2"])


class TestRanking(unittest.TestCase):
    def test_aggregate_and_score_ordering(self):
        muts = [
            # одна и та же замена на двух независимых внутренних ветвях (recurrence=2) в CDR3
            Mutation("g", "ROOT→Node2", 100, "A", "G", "replacement", "CDR3",
                     {"ufboot": 100}, True),
            Mutation("g", "Node2→Node4", 100, "A", "G", "replacement", "CDR3",
                     {"ufboot": 98}, True),
            # молчащая замена в FR1 на терминальной ветви — должна быть внизу
            Mutation("g", "Node2→leaf", 50, "C", "T", "synonymous", "FR1",
                     {"ufboot": 20}, False),
        ]
        cands = ranking.rank_mutations(muts, RunConfig().weights)
        self.assertEqual((cands[0].position, cands[0].ref, cands[0].alt), (100, "A", "G"))
        self.assertEqual(cands[0].n_branches, 2)
        self.assertEqual(cands[0].n_internal, 2)
        self.assertEqual(cands[0].region, "CDR3")
        self.assertGreater(cands[0].score, cands[-1].score)
        # раскладка вкладов присутствует и суммируется в score
        self.assertAlmostEqual(sum(cands[0].contributions.values()), cands[0].score, places=3)


class TestClades(unittest.TestCase):
    def test_confident_clade_extraction(self):
        newick = "((a:1,b:1)Node2/99/100:1,(c:1,d:1)Node3/50/60:1,GERM:1);"
        tr = TreeResult(method="iqtree", newick=newick, outgroup="GERM")
        muts = [Mutation("g", "ROOT→Node2", 10, "A", "G", "replacement", "CDR3",
                         {"ufboot": 100}, True)]
        clds = confident_clades(tr, muts, {}, ufboot_min=95, alrt_min=80)
        self.assertEqual(len(clds), 1)                       # только Node2 проходит порог
        self.assertEqual(clds[0]["clade"], "Node2")
        self.assertEqual(set(clds[0]["leaves"]), {"a", "b"})
        self.assertEqual(clds[0]["defining_mutations"], 1)
        self.assertEqual(clds[0]["defining_cdr"], 1)


class TestMrBayes(unittest.TestCase):
    def test_build_nexus_structure(self):
        msa = {"s1": "ACGT", "s2": "ACGA", "s3": "TCGT"}
        fwd, rev = mrbayes.safe_names(list(msa))
        cfg = RunConfig(mb_ngen=50000, seed=7)
        nex = mrbayes.build_nexus(msa, fwd, fwd["s1"], cfg)
        self.assertIn("begin data;", nex)
        self.assertIn("nchar=4", nex)
        self.assertIn("lset nst=6 rates=invgamma", nex)   # GTR+I+G
        self.assertIn("outgroup T0000;", nex)
        self.assertIn("ngen=50000", nex)
        self.assertIn("seed=7", nex)

    def test_parse_con_tre_posterior(self):
        rev = {"T0000": "a", "T0001": "b", "T0002": "c", "T0003": "d"}
        newick, sup = mrbayes.parse_con_tre(_FIXTURES / "sample.con.tre", rev)
        self.assertTrue(newick)
        self.assertIn("b|c", sup)                          # клада (T0001,T0002)=(b,c)
        self.assertAlmostEqual(sup["b|c"]["posterior"], 0.97, places=2)

    def test_convergence(self):
        self.assertEqual(mrbayes.convergence("...\nAverage standard deviation of split frequencies: 0.008\n")[1], True)
        self.assertEqual(mrbayes.convergence("Average standard deviation of split frequencies: 0.05")[1], False)
        self.assertEqual(mrbayes.convergence("no info"), (None, False))


class TestCompare(unittest.TestCase):
    def _ml(self):
        return TreeResult(method="iqtree",
                          newick="((a:1,b:1)Node1/100/100:1,((c:1,d:1)Node2/95/95:1,e:1)Node3/90/90:1,GERM:1);",
                          supports={"a|b": {"ufboot": 100, "alrt": 100},
                                    "c|d": {"ufboot": 95, "alrt": 95}},
                          outgroup="GERM")

    def test_rf_identical(self):
        ml = self._ml()
        bayes = TreeResult(method="mrbayes",
                           newick="((a:1,b:1)0.99:1,((c:1,d:1)0.80:1,e:1)0.85:1,GERM:1);",
                           supports={"a|b": {"posterior": 0.99}, "c|d": {"posterior": 0.80}},
                           outgroup="GERM")
        rf = compare.robinson_foulds(ml, bayes)
        self.assertEqual(rf["rf"], 0)
        self.assertGreaterEqual(rf["shared_splits"], 1)

    def test_rf_different_and_agreement(self):
        ml = self._ml()
        bayes = TreeResult(method="mrbayes",
                           newick="((a:1,c:1)0.6:1,((b:1,d:1)0.7:1,e:1)0.7:1,GERM:1);",
                           supports={"a|c": {"posterior": 0.6}, "b|d": {"posterior": 0.7}},
                           outgroup="GERM")
        rf = compare.robinson_foulds(ml, bayes)
        self.assertGreater(rf["rf"], 0)
        # согласие клад: общий сигнатур нет (топологии разные)
        self.assertEqual(compare.clade_agreement(ml, bayes), [])
        # но с идентичным Bayes — есть
        bayes2 = TreeResult(method="mrbayes", newick=ml.newick,
                            supports={"a|b": {"posterior": 0.99}, "c|d": {"posterior": 0.80}},
                            outgroup="GERM")
        agree = compare.clade_agreement(ml, bayes2)
        self.assertEqual(len(agree), 2)
        self.assertEqual(agree[0]["posterior"], 0.99)


class TestViz(unittest.TestCase):
    def test_plot_tree_and_region_smoke(self):
        from biocode import viz
        tr = TreeResult(
            method="iqtree",
            newick="((a:0.1,b:0.1)Node1/100/100:0.1,(c:0.1,d:0.1)Node2/90/95:0.1,GERM:0.05);",
            model="K2P", supports={"a|b": {"ufboot": 100, "alrt": 100}}, outgroup="GERM")
        recs = {"a": SequenceRecord(id="a", seq="A", isotype="IGHM"),
                "b": SequenceRecord(id="b", seq="A", isotype="IGHG"),
                "c": SequenceRecord(id="c", seq="A", isotype="IGHG"),
                "d": SequenceRecord(id="d", seq="A", isotype="IGHA"),
                "GERM": SequenceRecord(id="GERM", seq="A")}
        muts = [Mutation("g", "ROOT→Node1", 1, "A", "G", "replacement", "CDR3",
                         {"ufboot": 100}, True)]
        clades = [{"clade": "Node1", "size": 2, "ufboot": 100, "posterior": None}]
        with tempfile.TemporaryDirectory() as d:
            p = viz.plot_tree(tr, recs, muts, clades, Path(d) / "t.png")
            self.assertTrue(p.is_file() and p.stat().st_size > 1000)
            p2 = viz.plot_region_track(
                [{"column": 0, "region": "FR1"}, {"column": 1, "region": "CDR3"}],
                Path(d) / "r.png")
            self.assertTrue(p2.is_file())


class TestIO(unittest.TestCase):
    def test_fasta_roundtrip(self):
        recs = [SequenceRecord(id="a", seq="ACGTACGT"),
                SequenceRecord(id="b", seq="TTTTGGGG")]
        with tempfile.TemporaryDirectory() as d:
            p = io.write_fasta(recs, Path(d) / "x.fasta", wrap=4)
            back = io.read_fasta(p)
        self.assertEqual(back, {"a": "ACGTACGT", "b": "TTTTGGGG"})


if __name__ == "__main__":
    unittest.main(verbosity=2)
