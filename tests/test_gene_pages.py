import csv
import gzip
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class GenePagesTest(unittest.TestCase):
    def test_gene_export(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            data = work / "data"
            data.mkdir()
            (data / "traits.tsv").write_text(
                "OUTPUT\tID\tN\tPROJECT\tTAGS\tNAME\tDESCRIPTION\n"
                "a.tsv\ta\t5\tproject\ttag\tTrait A\tNA\n"
                "b.tsv\tb\t5\tproject\ttag\tTrait B\tNA\n"
            )
            (data / "panels.tsv").write_text(
                "ID\tPANEL\tSTUDY\tTISSUE\tMODALITY\tN\n"
                "1\tp1\tstudy\tBrain\tisoform ratio\t5\n"
                "2\tp2\tstudy\tLiver\tisoform ratio\t5\n"
            )
            (data / "all_models.tsv").write_text(
                "WGT PANEL ID CHR P0 P1 NSNPS HSQ HSQ.SE HSQ.PV TOP1.R2 BLUP.R2 ENET.R2 "
                "BSLMM.R2 LASSO.R2 TOP1.PV BLUP.PV ENET.PV BSLMM.PV LASSO.PV\n".replace(" ", "\t")
                + "".join(f"file\t{panel}\tG__tx\tchr1" + "\t1" * 16 + "\n"
                          for panel in ("p1", "p2"))
            )
            (work / "genes.gtf").write_text('chr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id "G";\n')
            header = "PANEL\tID\tTWAS.Z\tTWAS.P\n"
            (work / "a.tsv").write_text(header + "p2\tG__tx\t5\t1e-7\np1\tG__tx\tNA\tNA\n")
            (work / "b.tsv").write_text(header + "p1\tG__tx\t0.00012345678\tNA\np2\tG__tx\t0\t1\n")
            subprocess.run(["Rscript", ROOT / "scripts/site/build_gene_pages.R", "genes.gtf"],
                           cwd=work, check=True)
            site = work / "jekyll"
            self.assertNotIn("<tr>", (site / "genes/G.md").read_text())
            with (site / "_data/gene_models/G.tsv").open() as stream:
                diagnostics = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([m["tissue"] for m in diagnostics], ["Liver", "Brain"])
            with gzip.open(site / "genes/G/G.associations.tsv.gz", "rt") as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))

            def number(value):
                return None if value == "NA" else float(value)

            self.assertEqual([(r["trait_id"], r["model_num"], number(r["twas_z"]), number(r["twas_p"]),
                               r["significant"]) for r in rows], [
                ("a", "1", 5, 1e-7, "TRUE"),
                ("a", "2", None, None, "NA"),
                ("b", "1", 0, 1, "FALSE"),
                ("b", "2", 0.00012345678, None, "NA"),
            ])
            self.assertEqual(rows[0]["trait_mean_chisq"], "25")
            self.assertEqual(rows[0]["pheno_id"], "G__tx")


if __name__ == "__main__":
    unittest.main()
