import unittest
import sys
import csv
from io import StringIO
sys.path.append("../")
sys.path.append("./")
sys.path.insert(0, './Scripts')
from grouping_report import chrom_sort_key, var_sort_key, generate_variant_report, generate_top_report, VariantReportOptions, TopReportOptions
from grouping_model import Grouping, LDMode, PeakLocus, PhenoData, PhenoInfo, SummstatColumns, Var
from data_access.db import Variant

def var(chrom, pos, pval, ref="A", alt="G", r2=None):
    return Var(Variant(chrom, pos, ref, alt), pval, 0.1, r2)

class TestReportOrder(unittest.TestCase):

    def test_chrom_sort_key(self):
        chroms = ["X", "10", "MT", "2", "chr3", "22", "Y", "1"]
        self.assertEqual(sorted(chroms, key=chrom_sort_key), ["1", "2", "chr3", "10", "22", "X", "Y", "MT"])

    def test_var_sort_key(self):
        vs = [var("2", 100, 1e-9), var("1", 200, 1e-10), var("1", 100, 1e-8), var("1", 100, 1e-12, alt="T")]
        expected = [vs[3], vs[2], vs[1], vs[0]]
        self.assertEqual(sorted(vs, key=lambda v: var_sort_key(v, False)), expected)
        #with mlog10p the larger value is more significant
        mlog = [v._replace(pval=-v.pval) for v in vs]
        self.assertEqual(sorted(mlog, key=lambda v: var_sort_key(v, True)), [v._replace(pval=-v.pval) for v in expected])

    def test_report_row_order(self):
        """Top report rows by lead chromosome, position, significance; variant report keeps loci together, in the same order, with the variants of a locus by position, then significance"""
        loci = [
            PeakLocus(var("10", 500, 1e-20), [var("10", 400, 1e-9, r2=0.9), var("10", 600, 1e-11, r2=0.8)], Grouping.LD),
            PeakLocus(var("2", 300, 1e-9), [], Grouping.LD),
            PeakLocus(var("2", 100, 1e-30), [var("2", 150, 1e-10, r2=0.7), var("2", 150, 1e-12, alt="T", r2=0.6)], Grouping.LD),
            PeakLocus(var("2", 100, 1e-8, alt="C"), [var("2", 90, 1e-8, r2=0.5)], Grouping.LD),
        ]
        data = PhenoData(PhenoInfo("TEST", "Test", 10, 20, "cat"), loci)
        columns = SummstatColumns("#chrom", "pos", "ref", "alt", "pval", "beta")
        report = StringIO()
        generate_variant_report(data, report, VariantReportOptions(columns, [], False), [])
        top = StringIO()
        generate_top_report(data, top, TopReportOptions(0.5, 5e-8, Grouping.LD, [], [], LDMode.CONSTANT, 0.1), [])

        top_rows = list(csv.DictReader(StringIO(top.getvalue()), delimiter="\t"))
        self.assertEqual([r["locus_id"] for r in top_rows], ["chr2_100_A_G", "chr2_100_A_C", "chr2_300_A_G", "chr10_500_A_G"])

        rows = list(csv.DictReader(StringIO(report.getvalue()), delimiter="\t"))
        self.assertEqual([(r["locus_id"], r["#variant"]) for r in rows], [
            ("chr2_100_A_G", "chr2_100_A_G"),
            ("chr2_100_A_G", "chr2_150_A_T"),
            ("chr2_100_A_G", "chr2_150_A_G"),
            ("chr2_100_A_C", "chr2_90_A_G"),
            ("chr2_100_A_C", "chr2_100_A_C"),
            ("chr2_300_A_G", "chr2_300_A_G"),
            ("chr10_500_A_G", "chr10_400_A_G"),
            ("chr10_500_A_G", "chr10_500_A_G"),
            ("chr10_500_A_G", "chr10_600_A_G"),
        ])

if __name__ == '__main__':
    unittest.main()
