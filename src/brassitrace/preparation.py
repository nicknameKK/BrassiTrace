"""Stage target windows and donor protein queries for local alignment."""

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from urllib.parse import unquote

from .nomination import MISSING_VALUES, SAMPLE_ID, SUBGENOMES, load_samples, table_rows


DNA_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
# Standard nuclear genetic code (NCBI table 1), using T,C,A,G codon order.
CODONS = dict(zip((bytes(c) for c in product(b"TCAG", repeat=3)),
                  "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


@dataclass(frozen=True)
class Feature:
    seqid: str
    start: int
    end: int
    strand: str

    def location(self):
        return self.seqid, self.start, self.end


@dataclass
class Window:
    at_gene: str
    subgenome: str
    kind: str
    donors: dict
    location: tuple = ()
    target_gene: str = ""

    @property
    def identifier(self):
        suffix = "control" if self.kind == "positive_control" else "candidate"
        return f"{self.at_gene}.{self.subgenome}.{suffix}"


def open_data(path, mode):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, mode, **({"encoding": "utf-8-sig", "newline": ""} if "t" in mode else {}))


def deterministic_rank(row):
    value = "brassitrace-pilot-v1|" + row.at_gene + "|" + row.subgenome + "|" + row.kind
    return hashlib.sha256(value.encode("utf-8")).digest(), row.at_gene


def select_windows(windows_path, anchors_path, target, donors, per_subgenome, controls_per_subgenome):
    samples = [target, *donors.values()]
    columns = [sample.column for sample in samples]
    anchors = {}
    keys = ["ancestral_gene", *columns]
    for _, row in table_rows(anchors_path, ["at_gene", "subgenome", *keys]):
        key = row["at_gene"], row["subgenome"]
        if key in anchors or row["subgenome"] not in SUBGENOMES or not SAMPLE_ID.fullmatch(row["at_gene"]):
            raise ValueError(f"invalid or repeated anchor key {key}")
        for column in keys:
            if row[column].upper() in MISSING_VALUES:
                row[column] = ""
        anchors[key] = row

    candidates = defaultdict(list)
    seen = set()
    fields = ("at_gene", "subgenome", "target_sample", "seqid", "start_1based", "end_1based", "donor_evidence_json")
    for _, row in table_rows(windows_path, fields):
        key = row["at_gene"], row["subgenome"]
        anchor = anchors.get(key)
        if (key in seen or not anchor or not anchor["ancestral_gene"] or anchor[target.column]
                or row["target_sample"] != target.name or not row["seqid"]):
            raise ValueError(f"invalid or repeated candidate locus {key}")
        seen.add(key)
        source = json.loads(row["donor_evidence_json"])
        if not isinstance(source, list):
            raise ValueError(f"{key}: donor_evidence_json must be an array")
        source_genes = {}
        for record in source:
            if not isinstance(record, dict) or not isinstance(record.get("candidate"), dict):
                raise ValueError(f"{key}: invalid donor evidence entry")
            sample, gene = record.get("sample"), record["candidate"].get("gene")
            if (not isinstance(sample, str) or sample not in donors or sample in source_genes
                    or not gene or anchor[donors[sample].column] != gene):
                raise ValueError(f"{key}: invalid or repeated donor evidence for {sample}")
            source_genes[sample] = gene
        start, end = int(row["start_1based"]), int(row["end_1based"])
        if len(source_genes) < 2 or not 1 <= start <= end:
            raise ValueError(f"{key}: invalid window coordinates or donor count")
        candidates[key[1]].append(Window(*key, "candidate", source_genes, (row["seqid"], start, end)))

    controls = defaultdict(list)
    if controls_per_subgenome:
        for key, row in anchors.items():
            target_gene = row[target.column]
            eligible = {name: row[sample.column] for name, sample in donors.items() if row[sample.column]}
            if row["ancestral_gene"] and target_gene and len(eligible) >= 2:
                controls[key[1]].append(Window(*key, "positive_control", eligible, target_gene=target_gene))
    selected, control_pool = [], []
    for subgenome in SUBGENOMES:
        selected.extend(sorted(candidates[subgenome], key=deterministic_rank)[:per_subgenome])
        if controls_per_subgenome:
            control_pool.extend(sorted(controls[subgenome], key=deterministic_rank)[:controls_per_subgenome * 8])
    identifiers = {window.identifier.casefold() for window in [*selected, *control_pool]}
    if len(identifiers) != len(selected) + len(control_pool):
        raise ValueError("prepared window identifiers must be unique on case-insensitive filesystems")
    return selected, control_pool


def attrs(text):
    return dict(part.split("=", 1) for part in text.split(";") if "=" in part)


def gff_rows(path):
    with open_data(path, "rt") as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{number}: expected nine GFF3 columns")
            yield fields


def gene_models(sample, requested):
    genes, transcripts, parents, segments = {}, {}, defaultdict(list), defaultdict(list)
    seqids = set()
    for fields in gff_rows(sample.gff):
        seqids.add(fields[0])
        kind = fields[2]
        if kind not in ("gene", "mRNA", "transcript"):
            continue
        tags = attrs(fields[8])
        identifier = unquote(tags.get("ID", ""))
        if kind == "gene":
            gene = identifier[len(sample.prefix):] if sample.prefix and identifier.startswith(sample.prefix) else identifier
            if gene not in requested:
                continue
            if not identifier or gene in genes:
                raise ValueError(f"{sample.gff}: missing or repeated selected gene ID {gene!r}")
            genes[gene] = Feature(fields[0], int(fields[3]), int(fields[4]), fields[6])
        else:
            normalized = []
            for value in tags.get("Parent", "").split(","):
                value = unquote(value)
                if sample.prefix and value.startswith(sample.prefix):
                    value = value[len(sample.prefix):]
                if value in requested:
                    normalized.append(value)
            if not normalized:
                continue
            if not identifier or identifier in transcripts:
                raise ValueError(f"{sample.gff}: missing or repeated selected transcript ID {identifier!r}")
            transcripts[identifier] = Feature(fields[0], int(fields[3]), int(fields[4]), fields[6])
            for gene in normalized:
                parents[gene].append(identifier)
    for fields in gff_rows(sample.gff):
        if fields[2] != "CDS":
            continue
        ids = [unquote(part) for part in attrs(fields[8]).get("Parent", "").split(",")]
        for parent in ids:
            if parent in transcripts:
                segments[parent].append((Feature(fields[0], int(fields[3]), int(fields[4]), fields[6]), fields[7]))
    return genes, transcripts, parents, segments, seqids


def read_regions(path, positions):
    requested = defaultdict(list)
    for seqid, start, end in set(positions):
        if 1 <= start <= end:
            requested[seqid].append((start, end))
    if not requested:
        return {}
    result = {}
    request_count = sum(map(len, requested.values()))

    def store_seq(seqid, sequence):
        for start, end in requested[seqid]:
            if end <= len(sequence):
                result[seqid, start, end] = bytes(sequence[start - 1:end]).upper()

    sequence = None
    seqid = None
    with open_data(path, "rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if sequence is not None:
                    store_seq(seqid, sequence)
                    if len(result) == request_count:
                        break
                seqid = line[1:].split()[0].decode("utf-8")
                sequence = bytearray() if seqid in requested else None
            elif sequence is not None:
                sequence.extend(line.strip())
        else:
            if sequence is not None:
                store_seq(seqid, sequence)
    return result


def translate_model(transcript, segments, sequences):
    if transcript.strand not in ("+", "-") or not segments:
        return "", "missing_or_unstranded_cds", []
    ordered = sorted(set(segments), key=lambda pair: pair[0].start, reverse=transcript.strand == "-")
    bases, coding_end, previous = [], 0, None
    for region, phase in ordered:
        if (region.seqid != transcript.seqid or region.strand != transcript.strand
                or not transcript.start <= region.start <= region.end <= transcript.end):
            return "", "cds_outside_transcript", ordered
        if previous and max(previous.start, region.start) <= min(previous.end, region.end):
            return "", "overlapping_cds", ordered
        if phase != str((-coding_end) % 3):
            return "", "inconsistent_phase", ordered
        sequence = sequences.get(region.location())
        if not sequence:
            return "", "cds_outside_fasta", ordered
        bases.append(sequence if transcript.strand == "+" else sequence.translate(DNA_COMPLEMENT)[::-1])
        coding_end += len(sequence)
        previous = region
    cds = b"".join(bases)
    if len(cds) < 6 or len(cds) % 3:
        return "", "incomplete_frame", ordered
    if cds[:3] != b"ATG" or cds[-3:] not in (b"TAA", b"TAG", b"TGA"):
        return "", "missing_start_or_stop", ordered
    protein = "".join(CODONS.get(cds[i:i + 3], "X") for i in range(0, len(cds) - 3, 3))
    if "*" in protein or "X" in protein:
        return "", "internal_stop_or_ambiguous_base", ordered
    return protein, "", ordered


def get_queries(sample, requested, get_windows=None):
    if not requested and get_windows is None:
        return {}, {}, {}
    genes, transcripts, parents, segments, seqids = gene_models(sample, requested)
    positions = [region.location() for exons in segments.values() for region, _ in exons]
    if get_windows:
        positions.extend(get_windows(genes, seqids))
    sequences = read_regions(sample.fasta, positions)
    result, failures = {}, {}
    for identifier in sorted(requested):
        valid, reasons = [], set()
        if identifier not in genes:
            failures[identifier] = "gene_absent_from_gff"
            continue
        for transcript_id in sorted(parents[identifier]):
            transcript = transcripts[transcript_id]
            gene = genes[identifier]
            if (transcript.seqid != gene.seqid or transcript.strand != gene.strand
                    or not gene.start <= transcript.start <= transcript.end <= gene.end):
                reasons.add("transcript_outside_gene")
                continue
            peptide, reason, ordered = translate_model(transcript, segments[transcript_id], sequences)
            if reason:
                reasons.add(reason)
            else:
                valid.append((peptide, transcript_id, transcript, ordered))
        if valid:
            result[identifier] = min(valid, key=lambda query: (-len(query[0]), query[1]))
        else:
            failures[identifier] = ",".join(sorted(reasons)) if reasons else "no_transcript"
    return result, failures, sequences


def save_tsv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(header)
        writer.writerows(rows)


def save_fasta(path, identifier, sequence):
    with path.open("xb") as stream:
        stream.write(f">{identifier}\n".encode("ascii"))
        for offset in range(0, len(sequence), 80):
            stream.write(sequence[offset:offset + 80] + b"\n")


def stage(output, target, donors, candidates, controls, controls_per_subgenome, control_flank_bp):
    pool = [*candidates, *controls]
    donor_models = {}
    donor_failures = {}
    for name, sample in donors.items():
        needed = {window.donors[name] for window in pool if name in window.donors}
        donor_models[name], donor_failures[name], _ = get_queries(sample, needed)

    def target_windows(genes, seqids):
        positions = []
        for item in candidates:
            if item.location[0] not in seqids:
                raise ValueError(f"{item.identifier}: sequence {item.location[0]!r} is absent from target GFF")
            positions.append(item.location)
        for window in controls:
            gene = genes.get(window.target_gene)
            if gene:
                window.location = (gene.seqid, max(1, gene.start - control_flank_bp), gene.end + control_flank_bp)
                positions.append(window.location)
        return positions

    target_genes = {window.target_gene for window in controls}
    target_models, target_failures, target_sequences = get_queries(target, target_genes, target_windows if pool else None)
    for window in candidates:
        if window.location not in target_sequences:
            raise ValueError(f"{window.identifier}: candidate coordinate missing from target FASTA: {window.location}")
    output.mkdir(parents=True, exist_ok=True)
    (output / "regions").mkdir()
    (output / "queries").mkdir()
    manifests, queries, query_sources, control_truth, rejections = [], [], [], [], []
    control_counts = Counter()
    for window in pool:
        window_id = window.identifier
        control = window.kind == "positive_control"
        if control and control_counts[window.subgenome] >= controls_per_subgenome:
            continue
        if control and (window.target_gene not in target_models or window.location not in target_sequences):
            reason = target_failures.get(window.target_gene, "control_window_outside_fasta")
            rejections.append((window_id, window.kind, target.name, window.target_gene, reason))
            continue
        matched = {}
        for name, gene in sorted(window.donors.items()):
            if gene in donor_models[name]:
                matched[name] = donor_models[name][gene]
            else:
                rejections.append((window_id, window.kind, name, gene, donor_failures[name][gene]))
        if len(matched) < 2:
            rejections.append((window_id, window.kind, "", "", "fewer_than_two_usable_donor_proteins"))
            if control:
                continue
        seqid, start, end = window.location
        manifests.append((window_id, window.at_gene, window.subgenome, seqid, start, end, window.kind))
        save_fasta(output / "regions" / (window_id + ".fa"), window_id, target_sequences[window.location])
        if control:
            peptide, tid, feature, segments = target_models[window.target_gene]
            control_truth.append((window_id, window.target_gene, tid, feature.seqid, feature.start, feature.end,
                                  feature.strand, len(peptide), cds_json(segments)))
            control_counts[window.subgenome] += 1
        for name, (peptide, tid, feature, segments) in matched.items():
            query_id = f"{window_id}.{name}"
            relative = f"queries/{query_id}.faa"
            save_fasta(output / relative, query_id, peptide.encode("ascii"))
            queries.append((window_id, name, query_id, relative))
            query_sources.append((window_id, name, query_id, window.donors[name], tid, feature.seqid,
                                  feature.start, feature.end, feature.strand, len(peptide), cds_json(segments)))
    save_tsv(output / "windows.tsv", ("window_id", "at_gene", "subgenome", "seqid", "start_1based", "end_1based", "kind"), manifests)
    save_tsv(output / "queries.tsv", ("window_id", "donor", "query_id", "query_path"), queries)
    evidence = ("gene", "transcript", "seqid", "start_1based", "end_1based", "strand", "protein_aa", "cds_json")
    save_tsv(output / "query_sources.tsv", ("window_id", "donor", "query_id", *evidence), query_sources)
    save_tsv(output / "controls.tsv", ("window_id", *evidence), control_truth)
    save_tsv(output / "rejections.tsv", ("window_id", "kind", "sample", "gene", "reason"), rejections)


def cds_json(segments):
    return json.dumps([[region.start, region.end, int(phase)] for region, phase in segments], separators=(",", ":"))


def prepare_alignments(windows_path, anchors_path, samples_path, output_dir, *,
                       data_root=None, per_subgenome=10, controls_per_subgenome=3,
                       control_flank_bp=1000):
    """Write alignment input files and return the resolved output directory.

    The window quota is a maximum per subgenome. Pass ``None`` for all
    nominated windows or set the control quota to zero to omit controls.
    Relative FASTA/GFF paths are based on the sample TSV's directory unless
    ``data_root`` is given. Only target_input and donor samples supply models.
    """
    if per_subgenome is not None and (not isinstance(per_subgenome, int) or per_subgenome < 1):
        raise ValueError("per_subgenome must be a positive integer or None")
    if not isinstance(controls_per_subgenome, int) or controls_per_subgenome < 0:
        raise ValueError("controls_per_subgenome must be a nonnegative integer")
    if not isinstance(control_flank_bp, int) or control_flank_bp < 0:
        raise ValueError("control_flank_bp must be a nonnegative integer")
    output = Path(output_dir).resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"output directory already contains data: {output}")
    target, donors = load_samples(Path(samples_path).resolve(), data_root=data_root)
    if len(donors) < 2:
        raise ValueError("at least two distinct donor samples are required")
    selected, controls = select_windows(Path(windows_path).resolve(), Path(anchors_path).resolve(),
                                        target, donors, per_subgenome, controls_per_subgenome)
    stage(output, target, donors, selected, controls, controls_per_subgenome, control_flank_bp)
    return output
