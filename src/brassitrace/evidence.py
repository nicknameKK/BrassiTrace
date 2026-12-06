#!/usr/bin/env python3
"""Summarize reported miniprot hits in forward-oriented Chiifu windows."""

import argparse
import bisect
import csv
import gzip
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Optional
from urllib.parse import unquote


WINDOW_COLUMNS = (
    "window_id", "at_gene", "subgenome", "seqid", "start_1based", "end_1based", "kind",
)
RUN_COLUMNS = ("window_id", "donor", "query_id", "paf_path")
OUTPUT_COLUMNS = WINDOW_COLUMNS + (
    "status", "n_runs", "n_donors_attempted", "n_donors_with_reported_alignment",
    "n_donors_passing_coverage_identity", "donors_without_reported_conflict_event_edge",
    "donors_with_competitor", "donors_with_frameshift_or_stop", "donors_near_window_edge",
    "donor_endpoint_conflicts_json", "supported_strand",
    "representative_start_1based", "representative_end_1based", "donor_details_json",
)
CIGAR_TERM = re.compile(r"([1-9][0-9]*)([MIDFGNUV])")
MIN_COVERAGE = 0.80
MIN_IDENTITY = 0.70
ENDPOINT_TOLERANCE_BP = 30
MIN_EDGE_CLEARANCE_BP = 15
MAX_COMPETITOR_SCORE_DROP = 0.05


@dataclass(frozen=True)
class Window:
    identifier: str
    at_gene: str
    subgenome: str
    seqid: str
    start: int
    end: int
    kind: str

    @property
    def length(self):
        return self.end - self.start


@dataclass(frozen=True)
class Hit:
    query: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    target: str
    tstart: int
    tend: int
    matches: int
    alignment_length: int
    mapq: int
    frameshifts: Optional[int]
    stop_codons: Optional[int]
    algorithm_score: Optional[int]
    cigar: Optional[str]
    segments: tuple

    @property
    def coverage(self):
        return (self.qend - self.qstart) / self.qlen

    @property
    def identity(self):
        if self.cigar and self.frameshifts is not None and self.stop_codons is not None:
            return self.matches / self.alignment_length
        return None

    @property
    def score(self):
        return self.coverage * (self.identity or 0.0)

    @property
    def high_coverage_identity(self):
        return self.coverage >= MIN_COVERAGE and (self.identity or 0.0) >= MIN_IDENTITY

    @property
    def reports_events(self):
        return bool(self.frameshifts or self.stop_codons)


def open_text(path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


def read_manifest(path, columns):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not set(columns).issubset(reader.fieldnames or ()):
            raise ValueError("{}: expected columns {}".format(path, ", ".join(columns)))
        for line, row in enumerate(reader, 2):
            if not all(row.get(column, "").strip() if row.get(column) else False for column in columns):
                raise ValueError("{}:{}: missing required value".format(path, line))
            yield line, [row[column].strip() for column in columns]


def load_windows(path):
    windows = {}
    for line, fields in read_manifest(path, WINDOW_COLUMNS):
        identifier, at_gene, subgenome, seqid, first, last, kind = fields
        start, end = int(first) - 1, int(last)
        if identifier in windows or start < 0 or end <= start or kind not in ("candidate", "control", "positive_control"):
            raise ValueError("{}:{}: duplicate window or invalid coordinates/kind".format(path, line))
        windows[identifier] = Window(identifier, at_gene, subgenome, seqid, start, end, kind)
    return windows


def protein_cigar_blocks(cigar, qstart, qend, tstart, tend, strand):
    blocks = []
    position = previous_cut = query_consumed = parsed = 0
    for term in CIGAR_TERM.finditer(cigar):
        if term.start() != parsed:
            break
        parsed = term.end()
        count = int(term.group(1))
        operation = term.group(2)
        if operation in "MI":
            query_consumed += count
        elif operation in "GUV":
            query_consumed += 1
        if operation == "I":
            continue
        if operation in "MID":
            position += count * 3
            continue
        if operation in "FG":
            position += count
            continue
        left_shift = {"N": 0, "U": 1, "V": 2}[operation]
        right_shift = 3 - left_shift if left_shift else 0
        if count <= left_shift + right_shift:
            raise ValueError("nonpositive intron length in {}".format(cigar))
        intron_start = position + left_shift
        if previous_cut < intron_start:
            blocks.append((previous_cut, intron_start))
        position += count
        previous_cut = position - right_shift
    if parsed != len(cigar) or position != tend - tstart or query_consumed != qend - qstart:
        raise ValueError("protein CIGAR and PAF coordinates disagree: {}".format(cigar))
    if previous_cut < position:
        blocks.append((previous_cut, position))
    if strand == "+":
        return tuple((tstart + start, tstart + end) for start, end in blocks)
    return tuple((tend - end, tend - start) for start, end in reversed(blocks))


def parse_paf(path, query, window):
    hits = []
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##PAF\t"):
                line = line[6:]
            elif line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                if len(fields) < 12 or fields[0] != query:
                    raise ValueError("expected PAF record for query {!r}".format(query))
                if fields[4:6] == ["*", "*"]:
                    continue
                qlen, qstart, qend = map(int, fields[1:4])
                strand, target = fields[4:6]
                tlen, tstart, tend, matches, alignment_length, mapq = map(int, fields[6:12])
                if not (
                    strand in ("+", "-") and target == window.identifier and tlen == window.length
                    and 0 <= qstart < qend <= qlen and 0 <= tstart < tend <= tlen
                    and alignment_length > 0 and 0 <= matches <= alignment_length and 0 <= mapq <= 255
                ):
                    raise ValueError("invalid alignment fields or incorrect target ID/bracket length")
                tags = {}
                for tag in fields[12:]:
                    parts = tag.split(":", 2)
                    if len(parts) == 3:
                        key, value_type, value = parts
                        tags[(key, value_type)] = value
                cigar = tags.get(("cg", "Z"))
                frameshifts = int(tags[("fs", "i")]) if ("fs", "i") in tags else None
                stop_codons = int(tags[("st", "i")]) if ("st", "i") in tags else None
                score = int(tags[("AS", "i")]) if ("AS", "i") in tags else None
                if (frameshifts is not None and frameshifts < 0) or (stop_codons is not None and stop_codons < 0):
                    raise ValueError("negative frameshift/stop count")
                segments = protein_cigar_blocks(cigar, qstart, qend, tstart, tend, strand) if cigar else ()
                hits.append(Hit(
                    query, qlen, qstart, qend, strand, target, tstart, tend, matches, alignment_length,
                    mapq, frameshifts, stop_codons, score, cigar, segments,
                ))
            except ValueError as error:
                raise ValueError("{}:{}: {}".format(path, number, error)) from error
    return hits


def union(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def overlap_size(start, end, other_start, other_end):
    return max(0, min(end, other_end) - max(start, other_start))


def load_annotation(path, windows):
    ranges = defaultdict(list)
    for window in windows:
        ranges[window.seqid].append((window.start, window.end))
    ranges = {seqid: union(intervals) for seqid, intervals in ranges.items()}
    starts = {seqid: [item[0] for item in intervals] for seqid, intervals in ranges.items()}
    genes = {}
    transcripts = {}
    cds = []
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError("{}:{}: expected 9 GFF3 columns".format(path, number))
            seqid, _, kind, lo, hi, _, strand, _, attributes = fields
            if seqid not in ranges or kind not in ("gene", "mRNA", "transcript", "CDS"):
                continue
            start, end = int(lo) - 1, int(hi)
            row = bisect.bisect_left(starts[seqid], end) - 1
            if row < 0 or ranges[seqid][row][1] <= start:
                continue
            attrs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
            identifier = unquote(attrs.get("ID", ""))
            parents = tuple(unquote(item) for item in attrs.get("Parent", "").split(",") if item)
            if kind == "gene":
                if not identifier or identifier in genes:
                    raise ValueError("{}:{}: missing or duplicate GFF3 gene ID".format(path, number))
                genes[identifier] = (seqid, start, end, strand, [])
            elif kind == "CDS":
                if not parents:
                    raise ValueError("{}:{}: CDS without GFF3 Parent".format(path, number))
                cds.append((parents, seqid, start, end, strand))
            else:
                if not identifier or identifier in transcripts or not parents:
                    raise ValueError("{}:{}: invalid GFF3 transcript ID or Parent".format(path, number))
                transcripts[identifier] = parents
    for parents, seqid, start, end, strand in cds:
        for parent in parents:
            gene_ids = transcripts.get(parent, (parent,) if parent in genes else ())
            if not gene_ids:
                raise ValueError("{}: CDS lacks a transcript or gene Parent: {}".format(path, parent))
            for gene_id in gene_ids:
                if gene_id not in genes or (genes[gene_id][0], genes[gene_id][3]) != (seqid, strand):
                    raise ValueError("{}: CDS and gene disagree: {}".format(path, gene_id))
                genes[gene_id][4].append((start, end))
    by_seqid = defaultdict(list)
    for identifier, (seqid, start, end, strand, intervals) in genes.items():
        by_seqid[seqid].append((identifier, start, end, strand, union(intervals)))
    return by_seqid


def hit_context(hit, window, annotation):
    low, high = window.start + hit.tstart, window.start + hit.tend
    blocks = [(window.start + start, window.start + end) for start, end in hit.segments]
    models = []
    for gene_id, start, end, strand, cds in annotation.get(window.seqid, ()):
        span_bp = overlap_size(low, high, start, end)
        if span_bp:
            shared_cds_bp = sum(overlap_size(a, b, c, d) for a, b in blocks for c, d in cds)
            models.append({
                "gene_id": gene_id,
                "same_strand": strand == hit.strand,
                "gene_start_1based": start + 1,
                "gene_end_1based": end,
                "overlap_with_gene_span_bp": span_bp,
                "coding_alignment_overlap_with_gene_cds_union_bp": shared_cds_bp if blocks else None,
            })
    return sorted(models, key=lambda model: (model["gene_start_1based"], model["gene_id"]))


def hit_order(hit):
    return (
        -hit.score, -hit.coverage, -(hit.identity or 0.0), -(hit.algorithm_score or 0),
        hit.target, hit.tstart, hit.tend, hit.strand, hit.query, hit.cigar or "",
        -1 if hit.frameshifts is None else hit.frameshifts,
        -1 if hit.stop_codons is None else hit.stop_codons,
        hit.qlen, hit.qstart, hit.qend, hit.matches, hit.alignment_length, hit.mapq,
    )


def similar_endpoints(left, right):
    return (
        left.strand == right.strand and left.target == right.target
        and abs(left.tstart - right.tstart) <= ENDPOINT_TOLERANCE_BP
        and abs(left.tend - right.tend) <= ENDPOINT_TOLERANCE_BP
        and overlap_size(left.tstart, left.tend, right.tstart, right.tend) > 0
    )


def near_competitors(best, alternatives):
    return [
        hit for hit in alternatives
        if hit.high_coverage_identity and best.score - hit.score <= MAX_COMPETITOR_SCORE_DROP
        and not similar_endpoints(best, hit)
    ]


def display_hit(hit, window, old, revised):
    return {
        "query_id": hit.query,
        "query_length_aa": hit.qlen,
        "query_start_0based": hit.qstart,
        "query_end_exclusive": hit.qend,
        "query_coverage": round(hit.coverage, 6),
        "paf_identity": round(hit.identity, 6) if hit.identity is not None else None,
        "paf_matching_nt_equivalents": hit.matches,
        "paf_alignment_length": hit.alignment_length,
        "paf_mapping_quality": hit.mapq,
        "paf_alignment_score_AS": hit.algorithm_score,
        "paf_frameshifts": hit.frameshifts,
        "paf_inframe_stops": hit.stop_codons,
        "paf_protein_cigar": hit.cigar,
        "paf_target": hit.target,
        "target_start_0based_in_window": hit.tstart,
        "target_end_exclusive_in_window": hit.tend,
        "strand": hit.strand,
        "genomic_start_1based": window.start + hit.tstart + 1,
        "genomic_end_1based": window.start + hit.tend,
        "min_window_edge_clearance_bp": min(hit.tstart, window.length - hit.tend),
        "cigar_target_blocks_1based": [
            (window.start + start + 1, window.start + end) for start, end in hit.segments
        ],
        "old_annotation_context": hit_context(hit, window, old),
        "revised_annotation_context": hit_context(hit, window, revised) if revised is not None else None,
    }


def summarize(window, donor_runs, old, revised):
    donor_records = {}
    high = {}
    clean = {}
    competitors = []
    event_donors = []
    edge_donors = []
    for donor, runs in sorted(donor_runs.items()):
        hits = sorted(set(hit for _, run_hits in runs for hit in run_hits), key=hit_order)
        record = {
            "attempted_query_ids": sorted(query for query, _ in runs),
            "reported_alignment_count": len(hits),
            "best": None,
            "best_high_coverage_identity": None,
            "competing_high_coverage_identity_hits": [],
        }
        donor_records[donor] = record
        if not hits:
            continue
        best = hits[0]
        record["best"] = display_hit(best, window, old, revised)
        passing = [hit for hit in hits if hit.high_coverage_identity]
        if not passing:
            continue
        top = passing[0]
        if top != best:
            record["best_high_coverage_identity"] = display_hit(top, window, old, revised)
        high[donor] = top
        alternatives = near_competitors(top, passing[1:])
        if alternatives:
            competitors.append(donor)
            record["competing_high_coverage_identity_hits"] = [
                display_hit(hit, window, old, revised) for hit in alternatives
            ]
        if top.reports_events:
            event_donors.append(donor)
        if min(top.tstart, window.length - top.tend) < MIN_EDGE_CLEARANCE_BP:
            edge_donors.append(donor)
        if donor not in competitors and donor not in event_donors and donor not in edge_donors:
            clean[donor] = top
    endpoint_conflicts = [
        (left, right) for left, right in combinations(high, 2)
        if not similar_endpoints(high[left], high[right])
    ]
    support = None
    if not donor_runs:
        status = "no_alignment_runs"
    elif not any(record["reported_alignment_count"] for record in donor_records.values()):
        status = "no_reported_alignment"
    elif not high:
        status = "review_low_or_unscorable_alignment"
    elif endpoint_conflicts:
        status = "review_discordant_donor_endpoints"
    elif competitors:
        status = "review_reported_competing_alignments"
    elif event_donors:
        status = "review_reported_frameshift_or_stop"
    elif edge_donors:
        status = "review_alignment_near_window_edge"
    elif len(clean) < 2:
        status = "single_donor_endpoint_support"
    else:
        status = "concordant_reported_donor_endpoints"
        support = min(clean.values(), key=hit_order)
    return [
        status, sum(len(runs) for runs in donor_runs.values()), len(donor_records),
        sum(bool(record["reported_alignment_count"]) for record in donor_records.values()),
        len(high), ",".join(clean), ",".join(competitors), ",".join(event_donors), ",".join(edge_donors),
        json.dumps(endpoint_conflicts, separators=(",", ":")),
        support.strand if support else "",
        window.start + support.tstart + 1 if support else "",
        window.start + support.tend if support else "",
        json.dumps(donor_records, separators=(",", ":"), sort_keys=True),
    ]


def load_runs(path, windows):
    runs = defaultdict(lambda: defaultdict(list))
    seen = set()
    for line, (identifier, donor, query, raw_path) in read_manifest(path, RUN_COLUMNS):
        key = identifier, donor, query
        if identifier not in windows or key in seen:
            raise ValueError("{}:{}: unknown window or duplicate window/donor/query".format(path, line))
        seen.add(key)
        hit_path = Path(raw_path)
        if not hit_path.is_absolute():
            hit_path = path.parent / hit_path
        runs[identifier][donor].append((query, parse_paf(hit_path, query, windows[identifier])))
    return runs


def summarize_alignments(windows_path, runs_path, old_gff, output_path, *, revised_gff=None):
    """Write one row per window, with optional revised annotation context."""
    windows = load_windows(Path(windows_path))
    runs = load_runs(Path(runs_path), windows)
    old = load_annotation(Path(old_gff), windows.values())
    revised = load_annotation(Path(revised_gff), windows.values()) if revised_gff is not None else None
    rows = [
        [
            window.identifier, window.at_gene, window.subgenome, window.seqid,
            window.start + 1, window.end, window.kind,
        ] + summarize(window, runs.get(window.identifier, {}), old, revised)
        for window in windows.values()
    ]
    with Path(output_path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(OUTPUT_COLUMNS)
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Endpoint support requires two different donor labels, agreement within 30 bp on both "
            "ends, 0.80 query coverage, 0.70 official PAF identity, known zero fs/st, and 15 bp "
            "edge clearance. Competitor score is coverage times identity; report a competitor within "
            "0.05 with different endpoints among reported hits. Labels are alignment evidence only."
        ),
    )
    parser.add_argument("--windows", required=True, type=Path)
    parser.add_argument("--runs", required=True, type=Path)
    parser.add_argument("--old-gff", required=True, type=Path)
    parser.add_argument("--revised-gff", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    summarize_alignments(args.windows, args.runs, args.old_gff, args.output, revised_gff=args.revised_gff)


if __name__ == "__main__":
    main()
