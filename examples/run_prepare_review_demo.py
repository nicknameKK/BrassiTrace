"""Run the installed BrassiTrace prepare and review commands on a synthetic locus."""
import argparse
import csv
import json
import subprocess
from pathlib import Path


def write(path, value):
    path.write_text(value, encoding="ascii")


def tsv(path, rows):
    with path.open("w", encoding="ascii", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def gff_model(gene, blocks):
    low, high = blocks[0][0], blocks[-1][1]
    transcript = gene + ".t1"
    feats = [("gene", low, high, ".", f"ID={gene}"),
             ("mRNA", low, high, ".", f"ID={transcript};Parent={gene}")]
    for start, end in blocks:
        feats.extend([("exon", start, end, ".", f"Parent={transcript}"),
                      ("CDS", start, end, 0, f"Parent={transcript}")])
    return "".join(f"chrDemo\tdemo\t{kind}\t{start}\t{end}\t.\t+\t{phase}\t{attributes}\n"
                   for kind, start, end, phase, attributes in feats)


def build_inputs(output):
    left, right = ((10, 27),), ((90, 107),)
    focal = ((35, 43), (58, 66))
    reference = ["A"] * 120
    for start, dna in ((10, "ATGGCAGCAGCAGCATAA"), (35, "ATGAAAGAA"),
                       (44, "GTAAAAAAAAAAAG"), (58, "CAAATCTAA"),
                       (90, "ATGCCACCACCACCATAA")):
        reference[start - 1:start - 1 + len(dna)] = dna
    sample_rows = [("sample", "role", "fasta", "gff", "anchor_column", "id_prefix")]
    for sample in ("target", "donor1", "donor2"):
        role = "target_input" if sample == "target" else "donor"
        fasta, gff = sample + ".fa", sample + ".gff3"
        write(output / fasta, ">chrDemo\n" + "".join(reference) + "\n")
        models = gff_model("left", left) + gff_model("right", right)
        if role == "donor":
            models += gff_model("focal", focal)
        write(output / gff, "##gff-version 3\n" + models)
        sample_rows.append((sample, role, fasta, gff, sample, ""))
    tsv(output / "samples.tsv", sample_rows)
    tsv(output / "anchors.tsv", [
        ("at_gene", "ancestral_chr", "ancestral_gene", "subgenome", "target", "donor1", "donor2"),
        ("anc1", "1", "anc1", "LF", "left", "left", "left"),
        ("anc2", "1", "anc2", "LF", "", "focal", "focal"),
        ("anc3", "1", "anc3", "LF", "right", "right", "right"),
    ])
    tsv(output / "shortlist.tsv", [
        ("window_id", "at_gene", "subgenome", "seqid", "start_1based", "end_1based",
         "strand", "representative_coding_blocks_json", "supporting_donor_ids", "support_donors"),
        ("anc2.LF.candidate", "anc2", "LF", "chrDemo", focal[0][0], focal[-1][1], "+",
         json.dumps(focal, separators=(",", ":")), "donor1,donor2", 2),
    ])
    tsv(output / "demo.SJ.out.tab", [("chrDemo", 44, 57, 1, 1, 0, 5, 0, 20)])


def run(executable, output):
    def cli(command, *arguments):
        subprocess.run([executable, command, *arguments], cwd=output, check=True)

    cli("prepare", "--anchors", "anchors.tsv", "--samples", "samples.tsv", "--output-dir", "prepared")
    windows = records(output / "prepared/windows.tsv")
    queries = records(output / "prepared/queries.tsv")
    if len(windows) != 1 or windows[0]["window_id"] != "anc2.LF.candidate":
        raise RuntimeError("Expected exactly one candidate window")
    if {r["donor"] for r in queries} != {"donor1", "donor2"} or len(queries) != 2:
        raise RuntimeError("Expected two donor protein queries")
    cli("review", "--candidates", "shortlist.tsv", "--genome", "target.fa",
        "--target-gff", "target.gff3", "--junctions", "demo=demo.SJ.out.tab", "--output-dir", "reviewed")
    reviewed = records(output / "reviewed/locus_review.tsv")
    if len(reviewed) != 1 or reviewed[0]["decision"] != "proposed" or reviewed[0]["supported_introns"] != "1":
        raise RuntimeError("Expected one proposed model supported by one junction")
    gff = (output / "reviewed/proposed_models.gff3").read_text(encoding="utf-8")
    if gff.count("\tCDS\t") != 2 or "full_length_read_status=pending" not in gff:
        raise RuntimeError("Expected a two-CDS-block draft with pending full-length status")
    print("PASS: one anchored window, two donor proteins, and one two-block draft with one supported splice junction")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="new directory for demo inputs and outputs")
    parser.add_argument("--brassitrace", default="brassitrace", help="installed BrassiTrace command or full path")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True)
    build_inputs(output)
    run(args.brassitrace, output)

