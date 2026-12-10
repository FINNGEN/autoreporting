import unittest
import sys
import pysam
sys.path.append("../")
sys.path.append("./")
sys.path.insert(0, './Scripts')
from Scripts.load_tabix import tb_resource_manager,TabixResource
from Scripts.data_access.db import Variant

class TestTBResource(unittest.TestCase):
    def test_creating_tabixresource(self):
        with tb_resource_manager("testing/db_resources/test_vcf.vcf.gz","#CHROM","POS","REF","ALT") as tbres:
            pass

    def test_sequence_order(self):
        """Sequences are in the order of the tabix index, so that iterating over them is the same in every run"""
        import tempfile, os
        with tempfile.TemporaryDirectory() as d:
            fname = os.path.join(d, "seqs.tsv")
            chroms = ["1", "2", "10", "22", "23", "X"]
            with open(fname, "w") as f:
                f.write("#chrom\tpos\tref\talt\n")
                for c in chroms:
                    f.write(f"{c}\t100\tA\tG\n")
            pysam.tabix_index(fname, seq_col=0, start_col=1, end_col=1, meta_char="#")
            with tb_resource_manager(fname + ".gz","#chrom","pos","ref","alt") as tbres:
                self.assertEqual(tbres.sequences, chroms)

    def test_read_region(self):
        with tb_resource_manager("testing/db_resources/test_vcf.vcf.gz","#CHROM","POS","REF","ALT") as tbres:
            region = tbres.load_region("1",10018,10039,["ID"])
            validation = {
                Variant("1",10019,"TA","T"):["rs775809821"],
                Variant("1",10039,"A","C"):["rs978760828"]
            }
            self.assertEqual(region,validation)

    def test_fetch(self):
        with tb_resource_manager("testing/db_resources/test_vcf.vcf.gz","#CHROM","POS","REF","ALT") as tbres:
            region = [a for a in tbres.fetch("1",10018,10039)]
            validation = ['1\t10019\trs775809821\tTA\tT\t.\t.\tRS=775809821;dbSNPBuildID=144;SSR=0;PSEUDOGENEINFO=DDX11L1:100287102;VC=INDEL', '1\t10039\trs978760828\tA\tC\t.\t.\tRS=978760828;dbSNPBuildID=150;SSR=0;PSEUDOGENEINFO=DDX11L1:100287102;VC=SNV']
            self.assertEqual(region,validation)

    def test_header_skip_file(self):
        with tb_resource_manager("testing/db_resources/skip_header.tsv.gz","chrom","pos","ref","alt") as tbres:
            #validate header
            self.assertEqual(
                tbres.header,
                ['chrom', 'pos', 'ref', 'alt', 'data']
            )
            
            region = tbres.load_region("1",2,3,["data"])
            validation = {
                Variant("1",2,"T","CAA"):["20"],
                Variant("1",3,"T","CAAA"):["30"]
            }
            self.assertEqual(region,validation)

if __name__=="__main__":
    unittest.main()