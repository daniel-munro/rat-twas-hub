"""Count significant and conditionally selected RNA models and distinct genes."""

import csv
import subprocess
import sys
from pathlib import Path

SUMMARY_FIELDS = ["NUM.LOCI", "NUM.GENES", "NUM.MODELS", "NUM.JOINT.GENES", "NUM.JOINT.MODELS", "AVG.CHISQ"]


def model_key(row):
    return row["PANEL"], row["FILE"], row["ID"]


def genes(models):
    return {key[2].partition("__")[0] for key in models}


def locus_counts(path):
    hits, selected = set(), set()
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = model_key(row)
            if key in hits:
                raise ValueError(f"Duplicate RNA model in {path}: {key}")
            hits.add(key)
            if {"TRUE": True, "FALSE": False}[row["JOINT"]]:
                selected.add(key)
    return hits, selected


def summarize(trait, hits, loci, root, avg_chisq):
    selected = set()
    for locus in loci:
        path = root / (locus["FILE"] + ".genes")
        models, joint = locus_counts(path)
        if not models <= hits:
            raise ValueError(f"{path} contains models absent from significant hits for {trait}")
        selected.update(joint)
    return {
        "ID": trait,
        "NUM.LOCI": len(loci),
        "NUM.GENES": len(genes(hits)),
        "NUM.MODELS": len(hits),
        "NUM.JOINT.GENES": len(genes(selected)),
        "NUM.JOINT.MODELS": len(selected),
        "AVG.CHISQ": avg_chisq,
    }


def trait_summary(trait, root):
    output = root / "data/twas_out"
    with (output / f"{trait}.top.tsv").open(newline="") as stream:
        hits = {model_key(row) for row in csv.DictReader(stream, delimiter="\t")}
    with (output / f"{trait}.post.tsv").open(newline="") as stream:
        loci = list(csv.DictReader(stream, delimiter="\t"))
    # Preserve the original awk rounding and include missing Z-scores as zero.
    associations = output / f"{trait}.all.tsv"
    with associations.open(newline="") as stream:
        z_col = next(csv.reader(stream, delimiter="\t")).index("TWAS.Z") + 1
    avg_chisq = subprocess.check_output([
        "awk", "-F", "\t", "-v", f"z={z_col}",
        'NR > 1 {s += sprintf("%.6g", $z^2)} END {if (NR>1) print s/(NR-1); else print "NA"}',
        associations,
    ], text=True).strip()
    return summarize(trait, hits, loci, root, avg_chisq)


if __name__ == "__main__":
    with open("data/traits.tsv", newline="") as stream:
        writer = csv.DictWriter(sys.stdout, ["ID", *SUMMARY_FIELDS], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for trait in csv.DictReader(stream, delimiter="\t"):
            writer.writerow(trait_summary(trait["ID"], Path(".")))
