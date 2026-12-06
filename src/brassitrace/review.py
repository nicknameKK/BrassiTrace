"""Build review-only coding model proposals from projection and RNA-seq evidence."""

import csv
import json
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import quote

from . import __version__
from .evidence import Window, load_annotation, open_text
from .junctions import load_star_junctions, spliced_introns
from .preparation import Feature, read_regions, translate_model


CONCORDANT = "concordant_reported_donor_endpoints"
LOCATION_COLUMNS = ("window_id", "at_gene", "subgenome", "seqid", "start_1based", "end_1based")
ALIGNED_COLUMNS = LOCATION_COLUMNS + ("kind", "status", "donor_details_json", "supported_strand", "representative_start_1based",
                                      "representative_end_1based", "donors_without_reported_conflict_event_edge")
SHORTLIST_COLUMNS = LOCATION_COLUMNS + ("strand", "representative_coding_blocks_json", "supporting_donor_ids", "support_donors")


@dataclass(frozen=True)
class Candidate:
    identifier: str
    ancestral_gene: str
    subgenome: str
    seqid: str
    strand: str
    donors: tuple
    blocks: tuple
    supporting_blocks: tuple
    projected_window: tuple


def input_rows(path, columns):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(columns) - set(reader.fieldnames or ())
        if missing or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: missing or duplicate input columns ({', '.join(sorted(missing))})")
        found = set()
        for row in reader:
            identifier = row["window_id"]
            if not identifier or identifier in found or None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: repeated window ID or malformed row")
            found.add(identifier)
            yield row


def normalized_blocks(value):
    if not isinstance(value, list) or not value:
        raise ValueError("expected nonempty coding blocks")
    merged = []
    for lo, hi in sorted((int(lo), int(hi)) for lo, hi in value):
        if not 1 <= lo <= hi or (merged and lo <= merged[-1][1]):
            raise ValueError("invalid or overlapping coding blocks")
        if merged and lo == merged[-1][1] + 1:
            merged[-1] = merged[-1][0], hi
        else:
            merged.append((lo, hi))
    return tuple(merged)


def load_candidates(path, from_projection):
    for row in input_rows(path, ALIGNED_COLUMNS if from_projection else SHORTLIST_COLUMNS):
        bounds = int(row["start_1based"]), int(row["end_1based"])
        if from_projection:
            if row["kind"] != "candidate" or row["status"] != CONCORDANT:
                continue
            strand = row["supported_strand"]
            details = json.loads(row["donor_details_json"])
            donors = row["donors_without_reported_conflict_event_edge"].split(",")
            representative = int(row["representative_start_1based"]), int(row["representative_end_1based"])
            matching = []
            all_blocks = []
            for donor in sorted(donors):
                hit = details[donor]["best_high_coverage_identity"] or details[donor]["best"]
                blocks = normalized_blocks(hit["cigar_target_blocks_1based"])
                limits = int(hit["genomic_start_1based"]), int(hit["genomic_end_1based"])
                if hit["strand"] != strand or limits != (blocks[0][0], blocks[-1][1]):
                    raise ValueError(f"{row['window_id']}: inconsistent donor alignment coordinates")
                all_blocks.append(blocks)
                if limits == representative:
                    quality = float(hit["query_coverage"]) * float(hit["paf_identity"])
                    matching.append((-quality, donor, blocks))
            if not matching:
                raise ValueError(f"{row['window_id']}: representative missing among clean donors")
            blocks = min(matching)[2]
            window = bounds
        else:
            strand = row["strand"]
            donors = row["supporting_donor_ids"].split(",")
            blocks = normalized_blocks(json.loads(row["representative_coding_blocks_json"]))
            if int(row["support_donors"]) != len(donors) or bounds != (blocks[0][0], blocks[-1][1]):
                raise ValueError(f"{row['window_id']}: shortlist and coding blocks disagree")
            all_blocks, window = [blocks], (1, None)
        if strand not in {"+", "-"} or not row["seqid"] or not row["at_gene"] or not row["subgenome"] or (
            len(set(donors)) != len(donors) or len(donors) < 2 or not all(d.strip() for d in donors)
        ) or any(not bounds[0] <= lo <= hi <= bounds[1] for model in all_blocks for lo, hi in model):
            raise ValueError(f"{row['window_id']}: invalid locus, strand, or donor support")
        yield Candidate(row["window_id"], row["at_gene"], row["subgenome"], row["seqid"], strand, tuple(sorted(donors)),
                        blocks, tuple(all_blocks), window)


def stop_extension(candidate):
    blocks = candidate.blocks
    lo, hi = candidate.projected_window
    if candidate.strand == "+" and (hi is None or blocks[-1][1] + 3 <= hi):
        return blocks[:-1] + ((blocks[-1][0], blocks[-1][1] + 3),)
    if candidate.strand == "-" and blocks[0][0] - 3 >= lo:
        return ((blocks[0][0] - 3, blocks[0][1]),) + blocks[1:]
    return blocks


def coding_parts(candidate, blocks):
    parts, used = [], 0
    for lo, hi in sorted(blocks, reverse=candidate.strand == "-"):
        parts.append((Feature(candidate.seqid, lo, hi, candidate.strand), str((-used) % 3)))
        used += hi - lo + 1
    return tuple(parts)


def check_orf(candidate, sequences):
    for blocks in (candidate.blocks, stop_extension(candidate)):
        parts = coding_parts(candidate, blocks)
        span = Feature(candidate.seqid, blocks[0][0], blocks[-1][1], candidate.strand)
        peptide, issue, _ = translate_model(span, parts, sequences)
        if peptide:
            return parts, len(peptide), "included_adjacent_stop" if blocks != candidate.blocks else "complete_orf"
        if blocks == candidate.blocks:
            original_issue = issue
            if issue != "missing_start_or_stop":
                break
    return (), 0, original_issue


def old_cds_conflicts(annotation, candidate, blocks):
    return sorted({name for name, _, _, strand, old in annotation.get(candidate.seqid, ()) if strand == candidate.strand
                   and any(max(lo - 1, old_lo) < min(hi, old_hi) for lo, hi in blocks for old_lo, old_hi in old)})


def write_tsv(path, fieldnames, records):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def write_gff3(path, proposals):
    def emit(handle, part, kind, phase, **attributes):
        attr = ";".join(f"{k}={quote(str(v), safe='-._:')}" for k, v in attributes.items())
        handle.write("\t".join(map(str, (part.seqid, "BrassiTrace", kind, part.start, part.end, ".", part.strand, phase, attr))) + "\n")

    with path.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write("##gff-version 3\n# Review-only coding proposals. Transcript bounds use CDS extent.\n")
        for candidate, row, parts in proposals:
            if row["decision"] != "proposed":
                continue
            ordered = sorted(parts, key=lambda part: part[0].start)
            span = Feature(candidate.seqid, ordered[0][0].start, ordered[-1][0].end, candidate.strand)
            name = f"BrassiTrace.review.{candidate.identifier}"
            transcript = f"{name}.t1"
            emit(handle, span, "gene", ".", ID=name, ancestral_gene=candidate.ancestral_gene, subgenome=candidate.subgenome)
            emit(handle, span, "mRNA", ".", ID=transcript, Parent=name, review_status="proposal",
                 transcript_bounds="cds_extent_only", full_length_read_status="pending",
                 short_read_supported_introns=row["supported_introns"], cds_check=row["cds_status"])
            for number, (part, phase) in enumerate(ordered, 1):
                emit(handle, part, "exon", ".", ID=f"{transcript}.exon{number}", Parent=transcript)
                emit(handle, part, "CDS", phase, ID=f"{transcript}.cds{number}", Parent=transcript)
            handle.write("###\n")


def review_candidates(source, genome, target_gff, libraries, output_dir, *, from_projection=True, min_reads=2, min_overhang=12):
    if not libraries or min_reads < 1 or min_overhang < 1:
        raise ValueError("expected STAR inputs and positive read and overhang thresholds")
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"output directory already exists: {output_dir}")
    if not genome.is_file() or not target_gff.is_file():
        raise ValueError("genome FASTA and original GFF3 must exist")
    candidates = list(load_candidates(source, from_projection))
    keys = {(c.seqid, lo, hi, c.strand) for c in candidates for lo, hi in spliced_introns(c.blocks)}
    junctions = {run: load_star_junctions(path, keys) for run, path in libraries.items()}
    wanted = {(c.seqid, lo, hi) for c in candidates for blocks in (c.blocks, stop_extension(c)) for lo, hi in blocks}
    dna = read_regions(genome, wanted)
    windows = [Window(c.identifier, c.ancestral_gene, c.subgenome, c.seqid,
                      min(b[0][0] for b in (*c.supporting_blocks, stop_extension(c))) - 1,
                      max(b[-1][1] for b in (*c.supporting_blocks, stop_extension(c))), "candidate") for c in candidates]
    old = load_annotation(target_gff, windows) if windows else {}
    records, junction_rows = [], []
    for candidate in candidates:
        introns = spliced_introns(candidate.blocks)
        covered = 0
        for lo, hi in introns:
            key = candidate.seqid, lo, hi, candidate.strand
            support = []
            for run, by_key in junctions.items():
                unique, multi, overhang, motif = by_key.get(key, (0, 0, 0, 0))
                passed = unique >= min_reads and overhang >= min_overhang
                support.append(passed)
                junction_rows.append(dict(window_id=candidate.identifier, seqid=candidate.seqid, intron_start_1based=lo,
                                          intron_end_1based=hi, strand=candidate.strand, sample=run, unique_reads=unique,
                                          multimapping_reads=multi, max_overhang=overhang, motif=motif, passes=int(passed)))
            covered += any(support)
        junction_status = ("no_introns_to_test" if not introns else "all_introns_supported" if covered == len(introns)
                           else "some_introns_supported" if covered else "no_supported_introns")
        parts, aa, cds_status = check_orf(candidate, dna)
        final_blocks = tuple((part.start, part.end) for part, _ in parts)
        existing = old_cds_conflicts(old, candidate, (*final_blocks, *(interval for donor in candidate.supporting_blocks for interval in donor)))
        decision = ("existing_same_strand_cds" if existing else "junction_evidence_incomplete" if junction_status != "all_introns_supported"
                    else "cds_needs_review" if not parts else "proposed")
        row = dict(window_id=candidate.identifier, at_gene=candidate.ancestral_gene, subgenome=candidate.subgenome,
                   seqid=candidate.seqid, strand=candidate.strand, projection_start_1based=candidate.blocks[0][0],
                   projection_end_1based=candidate.blocks[-1][1], projection_cds_blocks_json=json.dumps(candidate.blocks, separators=(",", ":")),
                   checked_cds_blocks_json=json.dumps(sorted(final_blocks), separators=(",", ":")) if parts else "",
                   support_donors=len(candidate.donors),
                   supporting_donor_ids=",".join(candidate.donors), predicted_introns=len(introns), supported_introns=covered,
                   junction_status=junction_status, cds_status=cds_status, translated_aa=aa or "",
                   old_same_strand_cds_ids=",".join(existing), decision=decision)
        records.append((candidate, row, parts))

    pending = defaultdict(list)
    for candidate, row, parts in records:
        if row["decision"] == "proposed":
            pending[candidate.seqid, candidate.strand].append((min(p.start for p, _ in parts), max(p.end for p, _ in parts), row, parts))
    for proposed in pending.values():
        proposed.sort(key=lambda item: item[0])
        for index, (_, end, row, parts) in enumerate(proposed):
            for start, _, other, other_parts in proposed[index + 1:]:
                if start > end:
                    break
                if any(max(a.start, b.start) <= min(a.end, b.end) for a, _ in parts for b, _ in other_parts):
                    row["decision"] = other["decision"] = "overlapping_proposals_need_review"

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".brassitrace-", dir=output_dir.parent) as work:
        staged = Path(work) / "review"
        staged.mkdir()
        write_tsv(staged / "locus_review.tsv", ("window_id", "at_gene", "subgenome", "seqid", "strand", "projection_start_1based",
                  "projection_end_1based", "projection_cds_blocks_json", "checked_cds_blocks_json", "support_donors",
                  "supporting_donor_ids", "predicted_introns", "supported_introns", "junction_status", "cds_status",
                  "translated_aa", "old_same_strand_cds_ids", "decision"), (row for _, row, _ in records))
        write_tsv(staged / "junction_support_by_library.tsv", ("window_id", "seqid", "intron_start_1based", "intron_end_1based",
                  "strand", "sample", "unique_reads", "multimapping_reads", "max_overhang", "motif", "passes"), junction_rows)
        write_gff3(staged / "proposed_models.gff3", records)
        summary = {"brassitrace": __version__, "source": str(source.resolve()), "source_type": "projection" if from_projection else "shortlist",
                   "target_gff": str(target_gff.resolve()), "genome": str(genome.resolve()),
                   "libraries": {run: str(path.resolve()) for run, path in libraries.items()},
                   "min_unique_reads": min_reads, "min_overhang": min_overhang, "reviewed_windows": len(records),
                   "junction_status_counts": Counter(row["junction_status"] for _, row, _ in records),
                   "decision_counts": Counter(row["decision"] for _, row, _ in records)}
        (staged / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        staged.rename(output_dir)
    return output_dir / "locus_review.tsv"
