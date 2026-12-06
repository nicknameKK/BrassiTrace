"""Localize PAV audit cases with nucleotide flanks and one-to-one neighbors."""

import json
from collections import defaultdict
from pathlib import Path

from .evidence import Window, load_annotation
from .pav_evidence import (
    DESIGN_COLUMNS, FLANK, MAX_BRACKET, MAX_FLANK_INNER_CLIP, MIN_FLANK_FRACTION, OUTCOME_COLUMNS,
    align, locate, score_projection, unique_flank,
)
from .preparation import read_regions


LENGTHS = (FLANK, 3000, 6000)
ARMS = ("strict_1500", "strict_multiscale", "inner_anchored_multiscale")
ENDPOINT_TOLERANCE = 40
EXTRA_COLUMNS = ("arm", "left_template_lengths", "right_template_lengths", "left_selected_template", "right_selected_template")
ANCHOR_COLUMNS = ("case", "sample", "side", "template_bp", "strict_status", "inner_anchored_status",
                  "strict_anchor", "inner_anchored_anchor")


def intervals(row, size):
    seqid = row["reference_contig"]
    start, end = row["reference_bracket_start1"], row["reference_bracket_end1"]
    return (seqid, start - size, start - 1), (seqid, end + 1, end + size)


def identifier(case, side, size):
    return f"{case}.{size}.{side}"


def anchors_from_paf(path):
    matches = defaultdict(lambda: ([], []))
    with path.open() as handle:
        for line in handle:
            query, qlen, start, end, strand, contig, _, lo, hi, same, length, mapq, *tags = line.rstrip().split("\t")
            qlen, start, end, lo, hi, same, length, mapq = map(int, (qlen, start, end, lo, hi, same, length, mapq))
            inner_clip = qlen - end if query.endswith(".L") else start
            if inner_clip > MAX_FLANK_INNER_CLIP or same / length < MIN_FLANK_FRACTION:
                continue
            hit = (contig, strand, lo, hi, same, mapq, "tp:A:P" in tags)
            strict, inner = matches[query]
            if (end - start) / qlen >= MIN_FLANK_FRACTION:
                strict.append(hit)
            if end - start >= max(1000, (2 * qlen + 4) // 5):
                inner.append(hit)
    return matches


def gene_facing_coordinate(hit, side):
    return hit[3] if (side == "L") == (hit[1] == "+") else hit[2]


def resolve(length_hits, side):
    """Require unique hits with compatible endpoints across successful lengths."""
    hits = [(size, hit) for size, (hit, _) in length_hits.items() if hit is not None]
    if not hits:
        statuses = ",".join(sorted({status for _, status in length_hits.values()}))
        return None, statuses, "", ""
    sizes = ",".join(str(size) for size, _ in hits)
    size, selected = hits[0]
    positions = [gene_facing_coordinate(hit, side) for _, hit in hits]
    if any(hit[:2] != selected[:2] for _, hit in hits) or max(positions) - min(positions) > ENDPOINT_TOLERANCE:
        return None, "discordant_across_lengths", sizes, ""
    return selected, "unique", sizes, size


def pick_anchors(row, anchors, arm):
    picked, statuses = defaultdict(list), {}
    for side, label in (("L", "left"), ("R", "right")):
        strict = {size: anchors[identifier(row["case"], side, size)][0] for size in LENGTHS}
        inner = {size: anchors[identifier(row["case"], side, size)][1] for size in LENGTHS}
        if arm == "strict_1500":
            eligible = {FLANK: strict[FLANK]}
        elif arm == "strict_multiscale":
            eligible = strict
        else:
            # Prefer the strict alignment at an individual scale when it is available.
            eligible = {size: strict[size] if strict[size][0] else inner[size] for size in LENGTHS}
        hit, status, sizes, selected = resolve(eligible, side)
        if hit:
            picked[row["case"] + "." + side] = [hit]
        statuses[label + "_flank"] = status
        row[label + "_template_lengths"] = sizes
        row[label + "_selected_template"] = selected
    window = locate(row, picked)
    row.update(statuses)
    return window


def classify_arm(cases, anchors, fasta, gff, proteins, miniprot, raw, arm):
    rows = [dict(case, arm=arm) for case in cases]
    windows = {row["case"]: pick_anchors(row, anchors, arm) for row in rows}
    valid = [window for window in windows.values() if window is not None]
    annotation = load_annotation(gff, valid)
    sequences = read_regions(fasta, {(w.seqid, w.start + 1, w.end) for w in valid})
    raw.mkdir()
    for row in rows:
        window = windows[row["case"]]
        if window is None:
            continue
        key = window.seqid, window.start + 1, window.end
        row["classification"] = score_projection(
            row, window, sequences[key], proteins[row["reference_protein"]], annotation, miniprot, raw,
        )
    return rows


def map_flank_arms(cases, manifest, proteins, reference, output, *, minimap2, miniprot, threads, targets, arms=ARMS):
    ref = read_regions(reference,
                       {interval for row in cases for size in LENGTHS for interval in intervals(row, size)})
    all_rows, all_anchors = [], []
    for sample in targets:
        selected = [row for row in cases if row["sample"] == sample]
        raw = output / sample
        raw.mkdir()
        fasta, gff = (Path(manifest[sample][key]) for key in ("genome_fasta", "gff"))
        queries, paf = raw / "flanks.fa", raw / "flanks.paf"
        written = set()
        with queries.open("xb") as handle:
            for row in selected:
                for size in LENGTHS:
                    for side, interval in zip("LR", intervals(row, size)):
                        if interval in ref:
                            name = identifier(row["case"], side, size)
                            handle.write(f">{name}\n".encode() + ref[interval] + b"\n")
                            written.add(name)
        align(minimap2, ("-cx", "asm20", "--secondary=yes", "-N", 20, "-t", threads, fasta, queries),
              paf, raw / "minimap2.log")
        matches = anchors_from_paf(paf)
        anchors = {}
        for row in selected:
            for side in "LR":
                for size in LENGTHS:
                    name = identifier(row["case"], side, size)
                    pair = tuple(unique_flank(hits) for hits in matches[name]) if name in written else (
                        (None, "template_unavailable"), (None, "template_unavailable"),
                    )
                    anchors[name] = pair
                    (strict, strict_status), (inner, inner_status) = pair
                    all_anchors.append(dict(
                        case=row["case"], sample=sample, side=side, template_bp=size,
                        strict_status=strict_status, inner_anchored_status=inner_status,
                        strict_anchor=json.dumps(strict) if strict else "",
                        inner_anchored_anchor=json.dumps(inner) if inner else "",
                    ))
        for arm in arms:
            all_rows.extend(classify_arm(selected, anchors, fasta, gff, proteins, miniprot, raw / arm, arm))
    return all_rows, all_anchors


NEIGHBOR_DISTANCE = 60_000
EXTRA = ("prior_classification", "neighbor_families", "reference_neighbor_ids", "target_neighbor_ids")
COMBINED_COLUMNS = ("locator",) + EXTRA + OUTCOME_COLUMNS


def distance(row, ref):
    # A negative result denotes a neighbor to the left of the focal locus.
    before = int(row["reference_bracket_start1"]) - int(ref["end1"])
    after = int(ref["start1"]) - int(row["reference_bracket_end1"])
    return -before if before > 0 else max(0, after)


def find_window(row, neighbors):
    left, right = [], []
    for family, ref, hit in neighbors[row["reference_contig"]]:
        if family == row["family"]:
            continue
        offset = distance(row, ref)
        if 0 < abs(offset) <= NEIGHBOR_DISTANCE:
            side = left if offset < 0 else right
            side.append((abs(offset), family, ref, hit))
    if min(len(left), len(right)) < 2:
        row["classification"] = "unresolved_too_few_syntenic_neighbors"
        return None
    nearest = sorted(left)[:2][::-1] + sorted(right)[:2]
    reference = [ref for _, _, ref, _ in nearest]
    hits = [hit for _, _, _, hit in nearest]
    row["neighbor_families"] = ",".join(family for _, family, _, _ in nearest)
    row["reference_neighbor_ids"] = ",".join(ref["gene"] for ref in reference)
    row["target_neighbor_ids"] = ",".join(hit["gene"] for hit in hits)
    expected_orientation = {"+" if ref["strand"] == hit["strand"] else "-" for ref, hit in zip(reference, hits)}
    if len({hit["contig"] for hit in hits}) != 1 or len(expected_orientation) != 1:
        row["classification"] = "unresolved_discordant_syntenic_neighbors"
        return None
    strand = expected_orientation.pop()
    ref_spans = [(int(ref["start1"]), int(ref["end1"])) for ref in reference]
    ordered_hits = hits if strand == "+" else list(reversed(hits))
    spans = [(int(hit["start1"]), int(hit["end1"])) for hit in ordered_hits]
    if any(a[1] >= b[0] for chain in (ref_spans, spans) for a, b in zip(chain, chain[1:])):
        row["classification"] = "unresolved_discordant_syntenic_neighbors"
        return None
    start, end = spans[1][1], spans[2][0] - 1
    contig = hits[0]["contig"]
    row.update(target_contig=contig, target_start0=start, target_end0=end,
               target_orientation=strand, bracket_bp=end - start)
    if not 0 < end - start <= MAX_BRACKET:
        row["classification"] = "unresolved_syntenic_bracket_geometry"
        return None
    return Window(row["case"], row["reference_gene"], "", contig, start, end, row["cohort"])


def combined_evidence(cases, rescued):
    by_case = {row["case"]: row for row in rescued}
    expected = {row["case"] for row in cases if row["classification"] == "unresolved_flanks"}
    if set(by_case) != expected or len(by_case) != len(rescued):
        raise ValueError("syntenic rescue must cover each unresolved flank case once")
    rows = []
    for case in cases:
        identifier = case["case"]
        row = by_case.get(identifier, case)
        locator = "syntenic_neighbors" if identifier in by_case else "inner_anchored_multiscale"
        rows.append(dict({"locator": locator}, **{field: row.get(field, "") for field in EXTRA + OUTCOME_COLUMNS}))
    return rows


def rescue_flanks(cases, manifest, proteins, output, *, miniprot, neighbors_by_sample):
    outputs = []
    for sample, neighbors in neighbors_by_sample.items():
        raw = output / sample
        raw.mkdir()
        fasta, gff = (Path(manifest[sample][field]) for field in ("genome_fasta", "gff"))
        rows = [dict({column: row[column] for column in DESIGN_COLUMNS},
                     prior_classification=row["classification"])
                for row in cases if row["sample"] == sample and row["classification"] == "unresolved_flanks"]
        windows = {row["case"]: find_window(row, neighbors) for row in rows}
        valid = [w for w in windows.values() if w is not None]
        annotation = load_annotation(gff, valid)
        seqs = read_regions(fasta, {(w.seqid, w.start + 1, w.end) for w in valid})
        for row in rows:
            w = windows[row["case"]]
            if w:
                row["classification"] = score_projection(
                    row, w, seqs[w.seqid, w.start + 1, w.end], proteins[row["reference_protein"]],
                    annotation, miniprot, raw,
                )
        outputs.extend(rows)
    return outputs
