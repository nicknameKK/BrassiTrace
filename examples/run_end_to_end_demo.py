"""Run all four installed BrassiTrace commands on a synthetic genome."""
import argparse
from pathlib import Path
from random import Random
import shutil
import subprocess

from run_prepare_review_demo import gff_model, records, tsv, write


CODON = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                 "GCT TGT GAT GAA TTC GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split()))
FOCAL = ((9001, 9300), (9401, 9703))


def build_inputs(output):
    random = Random(20261205)
    dna = list("".join(random.choices("ACGT", k=20_000)))

    def put(start, bases):
        dna[start - 1:start - 1 + len(bases)] = bases

    def peptide(size):
        return "M" + "".join(random.choices(list(CODON), k=size-1))

    def coding(protein):
        return "".join(CODON[aa] for aa in protein)

    left, right = ((4001, 4153),), ((15001, 15153),)
    protein = peptide(200)
    put(4001, coding(peptide(50)) + "TAA")
    put(15001, coding(peptide(50)) + "TAA")
    put(9001, coding(protein[:100]))
    put(9301, "GTAAGT" + "".join(random.choices("ACGT", k=87)) + "TTTTCAG")
    put(9401, coding(protein[100:]) + "TAA")
    genome = "".join(dna)
    fasta = ">chrDemo\n" + "\n".join(genome[i:i+80] for i in range(0, len(genome), 80)) + "\n"
    background = gff_model("left", left) + gff_model("right", right)
    sample_rows = [("sample", "role", "fasta", "gff", "anchor_column", "id_prefix")]
    for sample, role in (("target", "target_input"), ("donor1", "donor"), ("donor2", "donor")):
        write(output / (sample + ".fa"), fasta)
        focal = gff_model("focal", FOCAL) if role == "donor" else ""
        write(output / (sample + ".gff3"), "##gff-version 3\n" + background + focal)
        sample_rows.append((sample, role, sample + ".fa", sample + ".gff3", sample, ""))
    tsv(output / "samples.tsv", sample_rows)
    tsv(output / "anchors.tsv", [
        ("at_gene", "ancestral_chr", "ancestral_gene", "subgenome", "target", "donor1", "donor2"),
        ("anc1", "1", "anc1", "LF", "left", "left", "left"),
        ("anc2", "1", "anc2", "LF", "", "focal", "focal"),
        ("anc3", "1", "anc3", "LF", "right", "right", "right"),
    ])
    tsv(output / "demo.SJ.out.tab", [("chrDemo", 9301, 9400, 1, 1, 0, 5, 0, 20)])
    tsv(output / "pav_targets.tsv", [
        ("sample", "genome_fasta", "gff", "source_graph_label"),
        ("target", "target.fa", "target.gff3", "target"),
    ])
    tsv(output / "pav_case.tsv", [
        ("case", "sample", "family", "reference_gene", "reference_protein", "reference_contig",
         "reference_gene_start1", "reference_gene_end1", "reference_strand"),
        ("demo_focal", "target", "anc2", "focal", "focal", "chrDemo", FOCAL[0][0], FOCAL[-1][1], "+"),
    ])
    write(output / "focal.faa", ">focal\n" + protein + "\n")


def verify(output):
    windows = records(output / "prepared/windows.tsv")
    queries = records(output / "prepared/queries.tsv")
    reviewed = records(output / "reviewed/locus_review.tsv")
    if len(windows) != 1 or len(queries) != 2 or len(reviewed) != 1:
        raise RuntimeError("Expected one window, two donor proteins and one reviewed locus")
    if reviewed[0]["decision"] != "proposed" or reviewed[0]["supported_introns"] != "1":
        raise RuntimeError(f"Expected a proposed gene model with one supported intron: {reviewed[0]}")
    gff_rows = (output / "reviewed/proposed_models.gff3").read_text(encoding="utf-8").splitlines()
    bounds = [tuple(map(int, f[3:5])) for f in (line.split("\t") for line in gff_rows) if len(f) == 9 and f[2] == "CDS"]
    if tuple(sorted(bounds)) != FOCAL:
        raise RuntimeError(f"Expected CDS coordinates {FOCAL}, observed {bounds}")
    pav = records(output / "pav/pav_evidence.tsv")
    if len(pav) != 1 or pav[0]["classification"] != "annotation_gap_candidate" or pav[0]["target_contig"] != "chrDemo":
        raise RuntimeError(f"Expected a local annotation gap on chrDemo: {pav}")
    print("PASS: 1 window, 2 donor proteins, 1 exact two-CDS-block draft, 1 PAV annotation-gap candidate")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--brassitrace", default="brassitrace")
    parser.add_argument("--miniprot", default="miniprot")
    parser.add_argument("--minimap2", default="minimap2")
    args = parser.parse_args()
    tools = {name: shutil.which(getattr(args, name)) for name in ("brassitrace", "miniprot", "minimap2")}
    if not all(tools.values()):
        parser.error("Executable not found: " + ", ".join(name for name, path in tools.items() if not path))
    tools = {name: str(Path(path).resolve()) for name, path in tools.items()}
    output = args.output_dir.resolve()
    output.mkdir(parents=True)
    build_inputs(output)

    def run(command, *opts):
        subprocess.run([tools["brassitrace"], command, *opts], cwd=output, check=True)

    run("prepare", "--anchors", "anchors.tsv", "--samples", "samples.tsv", "--output-dir", "prepared")
    run("project", "--input-dir", "prepared", "--target-gff", "target.gff3",
        "--miniprot", tools["miniprot"], "--output-dir", "projected")
    run("review", "--projection", "projected/projection_evidence.tsv", "--genome", "target.fa",
        "--target-gff", "target.gff3", "--junctions", "demo=demo.SJ.out.tab", "--output-dir", "reviewed")
    run("pav-audit", "--cases", "pav_case.tsv", "--samples", "pav_targets.tsv",
        "--reference", "donor1.fa", "--donors", "focal.faa", "--miniprot", tools["miniprot"],
        "--minimap2", tools["minimap2"], "--output-dir", "pav")
    verify(output)


if __name__ == "__main__":
    main()

