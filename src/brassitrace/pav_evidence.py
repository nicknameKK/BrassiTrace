"""Shared evidence and classification for locus-specific PAV audits."""

import csv
import json
import subprocess
from collections import defaultdict

from .evidence import Window, hit_context, hit_order, near_competitors, open_text, parse_paf
from .projection import MINIPROT_OPTIONS
from .review import Candidate, check_orf, stop_extension


FLANK = 1500
MAX_BRACKET = 100_000
MIN_FLANK_FRACTION = 0.90
MIN_FLANK_MAPQ = 20
MAX_FLANK_INNER_CLIP = 15
MIN_PROTEIN_COVERAGE = 0.80
MIN_PROTEIN_IDENTITY = 0.75
MIN_GAP_PROTEIN_COVERAGE = 0.95
MIN_GAP_PROTEIN_IDENTITY = 0.85
DESIGN_COLUMNS = (
    "case", "sample", "cohort", "family", "family_assemblies", "reference_gene",
    "reference_protein", "reference_contig", "reference_gene_start1", "reference_gene_end1",
    "reference_strand", "reference_bracket_start1", "reference_bracket_end1",
    "matrix_copies", "expected_gene", "prior_deletion_case",
)
OUTCOME_COLUMNS = DESIGN_COLUMNS + (
    "left_flank", "right_flank", "target_contig", "target_start0", "target_end0",
    "target_orientation", "bracket_bp", "ambiguous_bp", "protein_coverage", "protein_identity",
    "frameshifts", "internal_stops", "protein_strand", "projected_cds_blocks_1based",
    "orf_status", "visible_cds_genes", "visible_span_genes", "expected_cds_fraction",
    "projected_cds_fraction_at_expected_gene", "control_locus_match",
    "classification",
)


def tsv(path):
    with open_text(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def fasta_records(path):
    name, lines = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(lines).upper()
                name, lines = line[1:].split()[0], []
            else:
                lines.append(line.strip())
    if name is not None:
        yield name, "".join(lines).upper()


def align(executable, arguments, output, log):
    with output.open("xb") as paf, log.open("xb") as stderr:
        run = subprocess.run([executable, *map(str, arguments)], stdout=paf, stderr=stderr)
    if run.returncode:
        raise RuntimeError(f"{executable} failed ({run.returncode}): {log.read_text(errors='replace')[-1500:].strip()}")


def flank_hits(path):
    matches = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            query, qlen, start, end, strand, contig, _, lo, hi, same, length, mapq, *tags = line.rstrip().split("\t")
            qlen, start, end, lo, hi, same, length, mapq = map(int, (qlen, start, end, lo, hi, same, length, mapq))
            inner_clip = qlen - end if query.endswith(".L") else start
            if (inner_clip <= MAX_FLANK_INNER_CLIP and (end - start) / qlen >= MIN_FLANK_FRACTION
                    and same / length >= MIN_FLANK_FRACTION):
                matches[query].append((contig, strand, lo, hi, same, mapq, "tp:A:P" in tags))
    return matches


def unique_flank(hits):
    primaries = [hit for hit in hits if hit[-1] and hit[-2] >= MIN_FLANK_MAPQ]
    if len(primaries) != 1:
        return None, "ambiguous_or_low_mapq" if hits else "no_qualifying_hit"
    best = primaries[0]
    for hit in hits:
        if hit[4] >= 0.95 * best[4] and (
            hit[:2] != best[:2] or abs(hit[2] - best[2]) > 30 or abs(hit[3] - best[3]) > 30
        ):
            return None, "near_equivalent_hit"
    return best, "unique"


def locate(row, hits):
    left, row["left_flank"] = unique_flank(hits[row["case"] + ".L"])
    right, row["right_flank"] = unique_flank(hits[row["case"] + ".R"])
    if not left or not right or left[:2] != right[:2]:
        row["classification"] = "unresolved_flanks"
        return None
    contig, strand = left[:2]
    start, end = (left[3], right[2]) if strand == "+" else (right[3], left[2])
    row.update(target_contig=contig, target_start0=start, target_end0=end,
               target_orientation=strand, bracket_bp=end - start)
    if not 0 <= end - start <= MAX_BRACKET:
        row["classification"] = "unresolved_bracket_geometry"
        return None
    ref_span = row["reference_bracket_end1"] - row["reference_bracket_start1"] + 1
    if end - start <= max(50, int(0.1 * ref_span)):
        row["classification"] = ("local_deletion_with_prior_junction_support" if row["prior_deletion_case"]
                                 else "local_contraction_candidate")
        return None
    return Window(row["case"], row["reference_gene"], "", contig, start, end, row["cohort"])


def score_projection(row, window, dna, protein, annotation, miniprot, raw):
    row["ambiguous_bp"] = sum(base not in b"ACGT" for base in dna)
    if row["ambiguous_bp"] > 0.01 * len(dna):
        return "unresolved_assembly_sequence"
    case_dir = raw / row["case"]
    case_dir.mkdir()
    reference, query, paf = (case_dir / name for name in ("target.fa", "donor.faa", "protein.paf"))
    reference.write_bytes(f">{window.identifier}\n".encode() + dna + b"\n")
    query.write_text(f">{row['reference_protein']}\n{protein}\n", encoding="ascii")
    align(miniprot, (*MINIPROT_OPTIONS, reference, query), paf, case_dir / "miniprot.log")
    hits = sorted(parse_paf(paf, row["reference_protein"], window), key=hit_order)
    strand = "+" if row["reference_strand"] == row["target_orientation"] else "-"
    oriented = [hit for hit in hits if hit.strand == strand and hit.coverage >= MIN_PROTEIN_COVERAGE
                and (hit.identity or 0) >= MIN_PROTEIN_IDENTITY]
    if not oriented:
        return "no_qualifying_local_protein_alignment"
    best = oriented[0]
    blocks = tuple((window.start + lo + 1, window.start + hi) for lo, hi in best.segments)
    row.update(protein_coverage=f"{best.coverage:.4f}", protein_identity=f"{best.identity:.4f}",
               frameshifts=best.frameshifts, internal_stops=best.stop_codons, protein_strand=best.strand,
               projected_cds_blocks_1based=json.dumps(blocks, separators=(",", ":")))
    if near_competitors(best, [hit for hit in hits if hit is not best]):
        return "ambiguous_protein_projection"

    expected = row["expected_gene"]
    contexts = [model for model in hit_context(best, window, annotation) if model["same_strand"]]
    expected_bp = sum(hi - lo for name, _, _, _, cds in annotation[window.seqid] if name == expected for lo, hi in cds)
    projected_bp = sum(hi - lo + 1 for lo, hi in blocks)
    shared = next((model["coding_alignment_overlap_with_gene_cds_union_bp"] for model in contexts
                   if model["gene_id"] == expected), 0)
    if expected:
        expected_fraction = shared / expected_bp if expected_bp else 0
        projected_fraction = shared / projected_bp if projected_bp else 0
        row.update(expected_cds_fraction=f"{expected_fraction:.4f}",
                   projected_cds_fraction_at_expected_gene=f"{projected_fraction:.4f}",
                   control_locus_match="yes" if min(expected_fraction, projected_fraction) >= 0.8 else "no")
    visible = [model for model in contexts if row["cohort"] != "masked" or model["gene_id"] != expected]
    row["visible_cds_genes"] = ",".join(model["gene_id"] for model in visible
                                       if model["coding_alignment_overlap_with_gene_cds_union_bp"])
    row["visible_span_genes"] = ",".join(model["gene_id"] for model in visible)

    candidate = Candidate(window.identifier, window.at_gene, "", window.seqid, best.strand, (best.query,),
                          blocks, (blocks,), (window.start + 1, window.end))
    sequences = {(window.seqid, lo, hi): dna[lo - window.start - 1:hi - window.start]
                 for lo, hi in set(blocks + stop_extension(candidate))}
    _, _, row["orf_status"] = check_orf(candidate, sequences)
    if row["visible_cds_genes"]:
        return "overlapping_existing_annotation"
    if visible:
        return "overlapping_gene_span_review"
    if best.reports_events:
        return "coding_disruption_candidate"
    if (best.coverage >= MIN_GAP_PROTEIN_COVERAGE and best.identity >= MIN_GAP_PROTEIN_IDENTITY
            and row["orf_status"] in ("complete_orf", "included_adjacent_stop")):
        return "annotation_gap_candidate"
    return "incomplete_coding_projection"
