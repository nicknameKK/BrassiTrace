"""Nominate target search windows from same-subgenome donor gene anchors."""

import csv
import gzip
import json
import re
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote


SAMPLE_FIELDS = ("sample", "role", "fasta", "gff", "anchor_column", "id_prefix")
ANCHOR_FIELDS = ("at_gene", "ancestral_chr", "ancestral_gene", "subgenome")
SUBGENOMES = ("LF", "MF1", "MF2")
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
MISSING_VALUES = {"", ".", "-", "NA", "NAN", "NONE"}
OUTPUT_FIELDS = (
    "at_gene", "ancestral_chr", "ancestral_gene", "subgenome", "target_sample", "seqid",
    "start_1based", "end_1based", "window_bp", "target_order", "lower_anchor_gene",
    "lower_anchor_start_1based", "lower_anchor_end_1based", "lower_anchor_strand",
    "upper_anchor_gene", "upper_anchor_start_1based", "upper_anchor_end_1based",
    "upper_anchor_strand", "preceding_at_gene", "following_at_gene", "preceding_slot_distance",
    "following_slot_distance", "donor_count", "donor_samples", "donor_evidence_json",
)


@dataclass(frozen=True)
class Sample:
    name: str
    role: str
    fasta: Path
    gff: Path
    column: str
    prefix: str


@dataclass(frozen=True)
class Gene:
    identifier: str
    seqid: str
    start: int
    end: int
    strand: str


def table_rows(path, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        missing = sorted(set(required).difference(header))
        if len(header) != len(set(header)):
            raise ValueError(f"{path}: duplicate column names")
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(missing)}")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: wrong number of fields")
            yield reader.line_num, {key: value.strip() for key, value in row.items()}


def load_samples(path, data_root=None):
    """Return the configured target and an insertion-ordered mapping of donors."""
    path = Path(path).resolve()
    root = Path(data_root).resolve() if data_root is not None else path.parent
    chosen = []
    names = set()
    for number, row in table_rows(path, SAMPLE_FIELDS):
        name, role = row["sample"], row["role"]
        if not name or name in names:
            raise ValueError(f"{path}:{number}: missing or repeated sample name")
        names.add(name)
        if role in ("outgroup", "validation_only"):
            continue
        if role not in ("target_input", "donor"):
            raise ValueError(f"{path}:{number}: unsupported sample role {role!r}")
        if not SAMPLE_ID.fullmatch(name):
            raise ValueError(f"{path}:{number}: invalid target or donor name {name!r}")
        if not all(row[field] for field in ("fasta", "gff", "anchor_column")):
            raise ValueError(f"{path}:{number}: missing FASTA, GFF, or anchor column")
        chosen.append(Sample(
            name, role, (root / row["fasta"]).resolve(), (root / row["gff"]).resolve(),
            row["anchor_column"], row["id_prefix"],
        ))
    targets = [sample for sample in chosen if sample.role == "target_input"]
    if len(targets) != 1:
        raise ValueError(f"{path}: exactly one target_input sample is required")
    columns = {sample.column for sample in chosen}
    if columns.intersection(ANCHOR_FIELDS) or len(columns) != len(chosen):
        raise ValueError(f"{path}: each target or donor needs a distinct sample anchor column")
    donors = {sample.name: sample for sample in chosen if sample.role == "donor"}
    return targets[0], donors


def fasta_lengths(path):
    """Read FASTA record names and lengths without retaining sequence bases."""
    lengths = {}
    seqid = None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        for number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(b">"):
                header = line[1:].split(maxsplit=1)
                if not header:
                    raise ValueError(f"{path}:{number}: missing FASTA sequence ID")
                seqid = header[0].decode("utf-8")
                if seqid in lengths:
                    raise ValueError(f"{path}:{number}: duplicate FASTA sequence ID {seqid!r}")
                lengths[seqid] = 0
            elif seqid is None:
                raise ValueError(f"{path}:{number}: sequence before the first FASTA header")
            else:
                lengths[seqid] += len(line)
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError(f"{path}: FASTA has no records or contains an empty sequence")
    return lengths


def load_genes(sample):
    opener = gzip.open if sample.gff.suffix == ".gz" else open
    genes = {}
    with opener(sample.gff, "rt", encoding="utf-8-sig") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{sample.gff}:{number}: expected nine GFF3 columns")
            if fields[2] != "gene":
                continue
            identifier = next((unquote(item[3:]) for item in fields[8].split(";") if item.startswith("ID=")), "")
            if sample.prefix and identifier.startswith(sample.prefix):
                identifier = identifier[len(sample.prefix):]
            seqid, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
            if not identifier or identifier in genes:
                raise ValueError(f"{sample.gff}:{number}: missing or repeated gene ID {identifier!r}")
            if not 1 <= start <= end or strand not in ("+", "-", ".", "?"):
                raise ValueError(f"{sample.gff}:{number}: invalid gene coordinates or strand")
            genes[identifier] = Gene(identifier, seqid, start, end, strand)
    if not genes:
        raise ValueError(f"{sample.gff}: no gene features")
    return genes


def load_groups(path, samples, genes):
    groups = defaultdict(list)
    seen_slots = set()
    seen_genes = defaultdict(set)
    for number, row in table_rows(path, ANCHOR_FIELDS + tuple(sample.column for sample in samples)):
        if row["ancestral_gene"].upper() in MISSING_VALUES:
            continue
        chromosome, subgenome = row["ancestral_chr"], row["subgenome"]
        slot = chromosome, subgenome, row["at_gene"]
        if not chromosome or not row["at_gene"] or subgenome not in SUBGENOMES or slot in seen_slots:
            raise ValueError(f"{path}:{number}: invalid or repeated ancestral slot {slot!r}")
        seen_slots.add(slot)
        for sample in samples:
            identifier = row[sample.column]
            if identifier.upper() in MISSING_VALUES:
                row[sample.column] = ""
            elif identifier not in genes[sample.name] or identifier in seen_genes[sample.name]:
                raise ValueError(f"{path}:{number}: {sample.name} gene {identifier!r} missing from GFF or reused")
            else:
                seen_genes[sample.name].add(identifier)
        # Preserve the source workbook's ancestral gene order within each group.
        groups[chromosome, subgenome].append(row)
    return groups


def bracket(before, after):
    if before.seqid != after.seqid:
        return None
    if before.end < after.start:
        return before, after, "+"
    if after.end < before.start:
        return after, before, "-"
    return None


def gene_evidence(gene):
    return {"gene": gene.identifier, "seqid": gene.seqid, "start_1based": gene.start,
            "end_1based": gene.end, "strand": gene.strand}


def donor_evidence(rows, slot, previous, following, donors, genes):
    evidence = []
    for donor in donors:
        identifiers = [rows[i][donor.column] for i in (previous, slot, following)]
        if not all(identifiers):
            continue
        before, candidate, after = (genes[donor.name][identifier] for identifier in identifiers)
        pair = bracket(before, after)
        if not pair:
            continue
        lower, upper, order = pair
        if candidate.seqid == lower.seqid and lower.end < candidate.start <= candidate.end < upper.start:
            evidence.append({"sample": donor.name, "order": order, "candidate": gene_evidence(candidate),
                             "lower_anchor": gene_evidence(lower), "upper_anchor": gene_evidence(upper)})
    return evidence


def nominate(groups, target, donors, genes, max_anchor_step, max_window_bp, min_donors):
    target_genes = genes[target.name]
    for rows in groups.values():
        present = [i for i, row in enumerate(rows) if row[target.column]]
        for slot, row in enumerate(rows):
            if row[target.column] or sum(bool(row[donor.column]) for donor in donors) < min_donors:
                continue
            insertion = bisect_left(present, slot)
            if not 0 < insertion < len(present):
                continue
            previous, following = present[insertion - 1], present[insertion]
            if max(slot - previous, following - slot) > max_anchor_step:
                continue
            before = target_genes[rows[previous][target.column]]
            after = target_genes[rows[following][target.column]]
            pair = bracket(before, after)
            if not pair:
                continue
            lower, upper, order = pair
            start, end = lower.end + 1, upper.start - 1
            width = end - start + 1
            if not 0 < width <= max_window_bp:
                continue
            evidence = donor_evidence(rows, slot, previous, following, donors, genes)
            if len(evidence) < min_donors:
                continue
            yield (
                *(row[key] for key in ANCHOR_FIELDS), target.name, lower.seqid, start, end, width, order,
                lower.identifier, lower.start, lower.end, lower.strand, upper.identifier, upper.start,
                upper.end, upper.strand, rows[previous]["at_gene"], rows[following]["at_gene"],
                slot - previous, following - slot, len(evidence), ",".join(item["sample"] for item in evidence),
                json.dumps(evidence, separators=(",", ":")),
            )


def nominate_windows(
    anchors_path, samples_path, output_path, *,
    data_root=None, max_anchor_step=5, max_window_bp=100_000, min_donors=2,
):
    """Write a new TSV of proposed windows using 1-based inclusive coordinates.

    The anchors must be in ancestral order within each chromosome/subgenome
    group. Relative manifest paths are resolved against data_root when given,
    and against the manifest directory otherwise. The returned windows are
    candidates for sequence-level analysis.
    """
    for name, value in (
        ("max_anchor_step", max_anchor_step), ("max_window_bp", max_window_bp),
        ("min_donors", min_donors),
    ):
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    anchors_path = Path(anchors_path)
    output_path = Path(output_path)
    if output_path.exists():
        raise FileExistsError(f"output file already exists: {output_path}")

    target, donors_by_name = load_samples(samples_path, data_root=data_root)
    donors = list(donors_by_name.values())
    if len(donors) < min_donors:
        raise ValueError(f"need at least {min_donors} distinct donors in the sample table")

    samples = [target, *donors]
    genes = {sample.name: load_genes(sample) for sample in samples}
    lengths = fasta_lengths(target.fasta)
    for gene in genes[target.name].values():
        if gene.end > lengths.get(gene.seqid, 0):
            raise ValueError(
                f"{target.gff}: {gene.identifier!r} is outside {gene.seqid!r} in {target.fasta}"
            )
    groups = load_groups(anchors_path, samples, genes)
    rows = nominate(groups, target, donors, genes, max_anchor_step, max_window_bp, min_donors)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    handle = output_path.open("x", encoding="utf-8", newline="")
    try:
        with handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n",
                                quoting=csv.QUOTE_NONE, quotechar=None)
            writer.writerow(OUTPUT_FIELDS)
            writer.writerows(rows)
    except BaseException:
        output_path.unlink()
        raise
    return output_path
