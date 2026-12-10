"""Unit tests for core BrassiTrace edge cases and invariants."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

from brassitrace import __version__
from brassitrace.__main__ import main as cli_main
from brassitrace.junctions import junction_sources, load_star_junctions, spliced_introns
from brassitrace.pav_evidence import locate
from brassitrace.prepare import prepare_windows
from brassitrace.review import Candidate, check_orf, review_candidates, stop_extension


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gff_gene(gene_id, blocks, strand="+", seqid="chr1"):
    low, high = blocks[0][0], blocks[-1][1]
    transcript = f"{gene_id}.t1"
    rows = [
        (seqid, "test", "gene", low, high, ".", strand, ".", f"ID={gene_id}"),
        (seqid, "test", "mRNA", low, high, ".", strand, ".", f"ID={transcript};Parent={gene_id}"),
    ]
    used = 0
    ordered = sorted(blocks, reverse=(strand == "-"))
    for start, end in ordered:
        phase = (-used) % 3
        rows.append((seqid, "test", "exon", start, end, ".", strand, ".", f"Parent={transcript}"))
        rows.append((seqid, "test", "CDS", start, end, ".", strand, phase, f"Parent={transcript}"))
        used += end - start + 1
    return "\n".join("\t".join(map(str, r)) for r in rows) + "\n"


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


class TestBrassiTraceEdgeCases(unittest.TestCase):
    def test_version_string(self):
        self.assertEqual(__version__, "0.1.0")

    def test_spliced_introns_and_star_annotated_rejection(self):
        self.assertEqual(spliced_introns(((10, 20), (35, 50), (80, 95))), ((21, 34), (51, 79)))

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # Column 6 == 1 (annotated junction) must be rejected.
            bad_sj = tmp_path / "annotated.SJ.out.tab"
            write_tsv(bad_sj, [("chr1", 21, 34, 1, 1, 1, 5, 0, 20)])
            with self.assertRaisesRegex(ValueError, "annotation-free"):
                load_star_junctions(bad_sj, {("chr1", 21, 34, "+")})

            # Column 6 == 0 with strand code 2 ('-') must be parsed cleanly.
            good_sj = tmp_path / "firstpass.SJ.out.tab"
            write_tsv(good_sj, [("chr1", 21, 34, 2, 2, 0, 7, 1, 18)])
            loaded = load_star_junctions(good_sj, {("chr1", 21, 34, "-")})
            self.assertEqual(loaded, {("chr1", 21, 34, "-"): (7, 1, 18, 2)})

    def test_junction_sources_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            sj = Path(tmp) / "a.SJ.out.tab"
            sj.write_text("", encoding="utf-8")
            with self.assertRaises(ValueError):
                junction_sources(["invalid_entry_without_equals"])
            with self.assertRaises(ValueError):
                junction_sources([f"lib1={sj}", f"lib2={sj}"])

    def test_minus_strand_review_and_stop_extension(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # Build a minus-strand two-exon coding gene:
            # Transcribed 5'->3' on '-' strand:
            #   exon1 (upstream, higher coords 61..69): ATG AAA GAA (M K E)
            #   intron (45..60): 16 bp
            #   exon2 (downstream, lower coords 36..44): CAA ATC TAA (Q I *)
            # On forward genomic strand, blocks are:
            #   36..44 = revcomp("CAAATCTAA") = "TTAGATTTG"
            #   61..69 = revcomp("ATGAAAGAA") = "TTCTTTCAT"
            dna = ["A"] * 120
            dna[35:44] = list(revcomp("CAAATCTAA"))
            dna[60:69] = list(revcomp("ATGAAAGAA"))
            genome_fa = tmp_path / "target.fa"
            genome_fa.write_text(">chr1\n" + "".join(dna) + "\n", encoding="utf-8")

            target_gff = tmp_path / "target.gff3"
            target_gff.write_text("##gff-version 3\n", encoding="utf-8")

            # STAR strand code 2 = '-' strand, column 6 = 0 (unannotated).
            sj_path = tmp_path / "minus.SJ.out.tab"
            write_tsv(sj_path, [("chr1", 45, 60, 2, 2, 0, 6, 0, 18)])

            blocks = [[36, 44], [61, 69]]
            shortlist = tmp_path / "shortlist.tsv"
            write_tsv(
                shortlist,
                [
                    (
                        "window_id", "at_gene", "subgenome", "seqid",
                        "start_1based", "end_1based", "strand",
                        "representative_coding_blocks_json", "supporting_donor_ids", "support_donors",
                    ),
                    (
                        "anc_minus.LF.candidate", "anc_minus", "LF", "chr1",
                        36, 69, "-",
                        json.dumps(blocks, separators=(",", ":")), "donor1,donor2", 2,
                    ),
                ],
            )

            out_dir = tmp_path / "reviewed"
            review_candidates(
                shortlist, genome_fa, target_gff,
                {"minus": sj_path}, out_dir, from_projection=False,
            )
            rows = read_tsv(out_dir / "locus_review.tsv")
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["strand"], "-")
            self.assertEqual(rows[0]["decision"], "proposed")
            self.assertEqual(rows[0]["cds_status"], "complete_orf")
            self.assertEqual(rows[0]["supported_introns"], "1")

            gff_text = (out_dir / "proposed_models.gff3").read_text(encoding="utf-8")
            cds_lines = [line for line in gff_text.splitlines() if "\tCDS\t" in line]
            self.assertEqual(len(cds_lines), 2)
            self.assertTrue(all(line.split("\t")[6] == "-" for line in cds_lines))

            # Also verify minus-strand 3 bp stop-codon extension when stop codon sits immediately adjacent.
            truncated_candidate = Candidate(
                "anc_minus_ext", "anc_minus", "LF", "chr1", "-",
                ("donor1", "donor2"), ((39, 44), (61, 69)), (((39, 44), (61, 69)),), (1, 120),
            )
            self.assertEqual(stop_extension(truncated_candidate), ((36, 44), (61, 69)))
            seq_map = {
                ("chr1", 39, 44): "".join(dna[38:44]).encode("ascii"),
                ("chr1", 36, 44): "".join(dna[35:44]).encode("ascii"),
                ("chr1", 61, 69): "".join(dna[60:69]).encode("ascii"),
            }
            parts, aa_len, status = check_orf(truncated_candidate, seq_map)
            self.assertEqual(status, "included_adjacent_stop")
            self.assertEqual(aa_len, 5)
            self.assertEqual(len(parts), 2)

    def test_prepare_empty_windows_succeeds_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            dna = ["A"] * 120
            for start, seq in ((10, "ATGGCAGCAGCAGCATAA"), (50, "ATGCCACCACCACCATAA")):
                dna[start - 1:start - 1 + len(seq)] = list(seq)
            fasta = ">chr1\n" + "".join(dna) + "\n"
            gff = "##gff-version 3\n" + gff_gene("g1", ((10, 27),)) + gff_gene("g2", ((50, 67),))

            sample_rows = [("sample", "role", "fasta", "gff", "anchor_column", "id_prefix")]
            for name, role in (("target", "target_input"), ("donor1", "donor"), ("donor2", "donor")):
                (tmp_path / f"{name}.fa").write_text(fasta, encoding="utf-8")
                (tmp_path / f"{name}.gff3").write_text(gff, encoding="utf-8")
                sample_rows.append((name, role, f"{name}.fa", f"{name}.gff3", name, ""))
            write_tsv(tmp_path / "samples.tsv", sample_rows)

            # All slots are already annotated in target -> zero candidate windows.
            write_tsv(
                tmp_path / "anchors.tsv",
                [
                    ("at_gene", "ancestral_chr", "ancestral_gene", "subgenome", "target", "donor1", "donor2"),
                    ("anc1", "1", "anc1", "LF", "g1", "g1", "g1"),
                    ("anc2", "1", "anc2", "LF", "g2", "g2", "g2"),
                ],
            )
            out_dir = tmp_path / "prepared_empty"
            prepare_windows(tmp_path / "anchors.tsv", tmp_path / "samples.tsv", out_dir)
            self.assertEqual(read_tsv(out_dir / "windows.tsv"), [])
            self.assertEqual(read_tsv(out_dir / "queries.tsv"), [])
            self.assertTrue((out_dir / "prepare_metadata.json").is_file())

    def test_pav_locate_zero_based_coordinates_and_contraction(self):
        # Forward orientation: left flank ends at 5000 (0-based), right flank starts at 8000 (0-based).
        row_plus = {
            "case": "c_plus",
            "reference_gene": "ref1",
            "cohort": "matrix_zero",
            "reference_bracket_start1": 1001,
            "reference_bracket_end1": 4000,
            "prior_deletion_case": "",
        }
        hits_plus = {
            "c_plus.L": [("chrA", "+", 3500, 5000, 1500, 60, True)],
            "c_plus.R": [("chrA", "+", 8000, 9500, 1500, 60, True)],
        }
        window = locate(row_plus, hits_plus)
        self.assertIsNotNone(window)
        self.assertEqual((row_plus["target_start0"], row_plus["target_end0"]), (5000, 8000))
        self.assertEqual(row_plus["bracket_bp"], 3000)
        self.assertEqual(row_plus["target_orientation"], "+")

        # Reverse orientation: right flank end0 (4000) -> left flank start0 (7000).
        row_minus = dict(row_plus, case="c_minus")
        hits_minus = {
            "c_minus.L": [("chrA", "-", 7000, 8500, 1500, 60, True)],
            "c_minus.R": [("chrA", "-", 2500, 4000, 1500, 60, True)],
        }
        window_minus = locate(row_minus, hits_minus)
        self.assertIsNotNone(window_minus)
        self.assertEqual((row_minus["target_start0"], row_minus["target_end0"]), (4000, 7000))
        self.assertEqual(row_minus["target_orientation"], "-")

        # Strong contraction with and without prior deletion support.
        row_del = dict(row_plus, case="c_del", prior_deletion_case="del_01")
        hits_del = {
            "c_del.L": [("chrA", "+", 3500, 5000, 1500, 60, True)],
            "c_del.R": [("chrA", "+", 5020, 6520, 1500, 60, True)],
        }
        self.assertIsNone(locate(row_del, hits_del))
        self.assertEqual(row_del["classification"], "local_deletion_with_prior_junction_support")

        row_contract = dict(row_plus, case="c_contract", prior_deletion_case="")
        hits_contract = {
            "c_contract.L": [("chrA", "+", 3500, 5000, 1500, 60, True)],
            "c_contract.R": [("chrA", "+", 5020, 6520, 1500, 60, True)],
        }
        self.assertIsNone(locate(row_contract, hits_contract))
        self.assertEqual(row_contract["classification"], "local_contraction_candidate")

    def test_existing_output_directory_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            existing = tmp_path / "already_exists"
            existing.mkdir()
            anchors = tmp_path / "anchors.tsv"
            samples = tmp_path / "samples.tsv"
            anchors.write_text("", encoding="utf-8")
            samples.write_text("", encoding="utf-8")

            with self.assertRaises(FileExistsError):
                prepare_windows(anchors, samples, existing)

            exit_code = cli_main([
                "prepare",
                "--anchors", str(anchors),
                "--samples", str(samples),
                "--output-dir", str(existing),
            ])
            self.assertEqual(exit_code, 1)


if __name__ == "__main__":
    unittest.main()
