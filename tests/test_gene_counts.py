"""Run with python3 -B tests/test_gene_counts.py from the repository root."""

import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/site"))
import preview_from_archives as preview
from trait_counts import trait_summary


class GeneCountsTest(unittest.TestCase):
    def restore(self, hits, loci, models):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        site = root / "jekyll"
        (site / "data").mkdir(parents=True)
        def keyed(rows):
            return "".join(f"panel\t{row.split()[0]}.wgt\t{row}\n" for row in rows.splitlines())

        with tarfile.open(site / "data/test.tar.bz2", "w:bz2") as archive:
            for name, content in {
                "test.all.tsv": "PANEL\tFILE\tID\tTWAS.P\tTWAS.Z\n" + keyed(hits),
                "test.post.tsv": "FILE\tHIT.GENES\tJOINT.GENES\n" + loci,
                "test/test.chr1.post.loc_1.genes": "PANEL\tFILE\tID\tJOINT\n" + keyed(models),
                "test/test.chr1.post.loc_1.cond.csv": "SNP,POS\n",
            }.items():
                source = root / "input"
                source.write_text(content)
                archive.add(source, arcname=name)
        with patch.object(preview, "SITE", site):
            summary = preview.restore_trait("test", root, 1e-7)
        return summary, preview.read_tsv(root / "data/twas_out/test.post.tsv")

    def test_features_and_unassigned_hit(self):
        summary, loci = self.restore(
            "A__x.1\t1e-9\t6\nA__y.1\t1e-9\t6\nB\t1e-9\t6\n"
            "C__unassigned\t1e-9\t6\nD\t1e-7\t5\nE\tNA\tNA\n",
            "data/twas_out/test/test.chr1.post.loc_1\t3\t2\n",
            "A__x.1\tTRUE\nA__y.1\tTRUE\nB\tFALSE\n",
        )
        self.assertEqual(summary["NUM.MODELS"], 4)
        self.assertEqual(summary["NUM.JOINT.MODELS"], 2)
        self.assertEqual(summary["NUM.GENES"], 3)
        self.assertEqual(summary["NUM.JOINT.GENES"], 1)
        # Counts come from model rows. The extracted source report stays intact.
        self.assertEqual(loci[0]["HIT.GENES"], "3")
        self.assertEqual(loci[0]["JOINT.GENES"], "2")

    def test_npp_velocity_v4(self):
        # Real v4 model identities and selections, with synthetic statistics.
        trait = "novelty_seeking_test_total_velocity"
        fixture = Path(__file__).parent / "fixtures/npp_velocity_v4.tsv"
        rows = preview.read_tsv(fixture)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        data = root / "data"
        output = data / "twas_out"
        output.mkdir(parents=True)
        site = root / "jekyll"
        for directory in ("traits", "_data/trait_loci", "_data/trait_panels", "assets/downloads/trait-results"):
            (site / directory).mkdir(parents=True)
        (data / "traits.tsv").write_text(
            "OUTPUT\tID\tN\tPROJECT\tTAGS\tNAME\tDESCRIPTION\n"
            f"data/twas_out/{trait}.all.tsv\t{trait}\t100\ttest\tNPP\tVelocity\tNPP\n"
        )
        panels = sorted({r["PANEL"] for r in rows})
        (data / "panels.tsv").write_text(
            "ID\tPANEL\tSTUDY\tTISSUE\tMODALITY\tN\n" +
            "".join(f"{p}\t{p}\ttest\t{p.split('.')[1]}\t{p.split('.')[2]}\t100\n" for p in panels)
        )
        (data / "all_models.tsv").write_text("ID\n" + "".join(r["ID"] + "\n" for r in rows))
        for i, row in enumerate(rows):
            row.update(FILE=f"weight{i}", **{"TWAS.P": "1e-9", "TWAS.Z": "6"})
        fields = ["PANEL", "FILE", "ID", "TWAS.P", "TWAS.Z"]
        for table in ("all", "top"):
            preview.write_tsv(output / f"{trait}.{table}.tsv", fields,
                              [{k: r[k] for k in fields} for r in rows])
        with (output / f"{trait}.post.tsv").open("w") as report:
            report.write("FILE\tCHR\tP0\tP1\tHIT.GENES\tJOINT.GENES\tBEST.TWAS.P\tBEST.SNP.P\tCOND.SNP.P\tVAR.EXP\n")
            for i, (hits, joint) in enumerate([(1, 1), (16, 3), (1, 1), (3, 3)], 1):
                prefix = f"data/twas_out/locus{i}"
                report.write(f"{prefix}\tchr{i}\t1\t2\t{hits}\t{joint}\t1.23456789e-9\t1e-9\t1\t0.123456\n")
                preview.write_tsv(root / f"{prefix}.genes", [*fields, "JOINT", "locus"],
                                  [r for r in rows if r["locus"] == str(i)])

        summary = trait_summary(trait, root)
        self.assertEqual(summary["AVG.CHISQ"], "36")
        self.assertEqual([summary[k] for k in ("NUM.GENES", "NUM.MODELS", "NUM.JOINT.MODELS", "NUM.JOINT.GENES")],
                         [9, 56, 10, 7])
        renderer = preview.ROOT / "scripts/site/build_pages_for_trait.R"
        locus_dir = site / "traits" / trait
        locus_dir.mkdir()
        (locus_dir / "1.md").touch()
        (locus_dir / "5.models.tsv").touch()
        subprocess.run(["Rscript", renderer, trait], cwd=root, check=True)
        self.assertTrue((locus_dir / "1.md").is_file())
        self.assertFalse((locus_dir / "5.models.tsv").exists())
        locus = preview.read_tsv(site / f"_data/trait_loci/{trait}.tsv")[1]
        self.assertEqual([locus[k] for k in ("hit_genes", "hit_models", "joint_models", "joint_genes", "genes")],
                         ["4", "50", "5", "2", "Ctsc,Grm5"])
        hits = preview.read_tsv(site / f"_data/trait_hits/{trait}.tsv")
        selected = [r["gene_id"] for r in hits if r["locus"] == "2" and r["joint"] == "TRUE"]
        self.assertCountEqual(selected, ["Ctsc"] * 4 + ["Grm5"])

        downloads = site / "assets/downloads/trait-results"
        exported = preview.read_tsv(downloads / f"{trait}.hits.tsv")
        self.assertEqual([{key: row[key] for key in hits[0]} for row in exported], hits)
        self.assertEqual({row["trait_id"] for row in exported}, {trait})
        self.assertEqual({row["panel"] for row in exported}, set(panels))
        loci = preview.read_tsv(downloads / f"{trait}.loci.tsv")
        self.assertEqual(loci[1]["best_twas_p"], "1.23456789e-9")
        self.assertEqual(loci[1]["var_exp"], "0.123456")
        counts = preview.read_tsv(downloads / f"{trait}.panels.tsv")
        self.assertEqual(sum(int(row["num_hits"]) for row in counts), len(hits))

        # A trait without loci can still have a significant model.
        post = output / f"{trait}.post.tsv"
        post.write_text(post.read_text().splitlines()[0] + "\n")
        row = {k: rows[0][k] for k in fields}
        for p_value in ("1.23e-250", "0.9"):
            row["TWAS.P"] = p_value
            preview.write_tsv(output / f"{trait}.all.tsv", fields, [row])
            subprocess.run(["Rscript", renderer, trait], cwd=root, check=True)
            path = downloads / f"{trait}.hits.tsv"
            self.assertEqual(path.read_text().splitlines()[0].split("\t"), list(exported[0]))
            result = preview.read_tsv(path)
            if p_value == "0.9":
                self.assertEqual(result, [])
            else:
                self.assertEqual([r["twas_p"] for r in result], [p_value])
                self.assertEqual((result[0]["locus"], result[0]["joint"]), ("NA", "NA"))
            self.assertEqual(preview.read_tsv(downloads / f"{trait}.loci.tsv"), [])

    def test_no_hits(self):
        summary, loci = self.restore("A\t0.5\t0.67\n", "", "")
        self.assertEqual(summary["NUM.GENES"], 0)
        self.assertEqual(summary["NUM.JOINT.GENES"], 0)
        self.assertEqual(loci, [])


if __name__ == "__main__":
    unittest.main()
