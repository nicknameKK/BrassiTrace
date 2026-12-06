"""Audit reported gene absences at reference-defined loci."""

import csv
import json
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from . import __version__
from .evidence import open_text
from .pav_annotation import GFF_ADJUSTMENTS, normalize_gene_bounds
from .pav_evidence import DESIGN_COLUMNS, fasta_records
from .pav_localization import ANCHOR_COLUMNS, COMBINED_COLUMNS, combined_evidence, map_flank_arms, rescue_flanks
from .projection import FILE_ID
from .review import write_tsv


CASE_FIELDS = (
    "case", "sample", "family", "reference_gene", "reference_protein", "reference_contig",
    "reference_gene_start1", "reference_gene_end1", "reference_strand",
)
SAMPLE_FIELDS = ("sample", "genome_fasta", "gff")
ANCHOR_FIELDS = ("gene", "contig", "start1", "end1", "strand")
NEIGHBOR_FIELDS = ("sample", "family") + tuple(
    f"{side}_{field}" for side in ("reference", "target") for field in ANCHOR_FIELDS
)
COHORTS = {"matrix_zero", "present", "masked", "deletion"}
ARM = "inner_anchored_multiscale"


def table_rows(path, required):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(required).issubset(header):
            raise ValueError(f"{path}: expected unique headers including {', '.join(required)}")
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{number}: malformed TSV row")
            row = {key: value.strip() for key, value in row.items()}
            if any(not row[key] for key in required):
                raise ValueError(f"{path}:{number}: missing required value")
            yield f"{path}:{number}", row


def coordinates(start, end, source):
    try:
        lo, hi = int(start), int(end)
    except ValueError as error:
        raise ValueError(f"{source}: expected integer coordinates") from error
    if not 0 < lo <= hi:
        raise ValueError(f"{source}: invalid 1-based interval {lo}..{hi}")
    return lo, hi


def load_cases(path):
    cases, seen = [], set()
    for source, row in table_rows(path, CASE_FIELDS):
        name, sample = row["case"], row["sample"]
        if any(not FILE_ID.fullmatch(value) for value in (name, sample)) or name.casefold() in seen:
            raise ValueError(f"{source}: invalid path identifier or duplicate case")
        seen.add(name.casefold())
        lo, hi = coordinates(row["reference_gene_start1"], row["reference_gene_end1"], source)
        bracket_start, bracket_end = row.get("reference_bracket_start1", ""), row.get("reference_bracket_end1", "")
        first, last = coordinates(bracket_start or str(lo), bracket_end or str(hi), source)
        cohort = row.get("cohort") or "matrix_zero"
        if (cohort not in COHORTS or row["reference_strand"] not in {"+", "-"} or not first <= lo <= hi <= last
                or bool(bracket_start) != bool(bracket_end)):
            raise ValueError(f"{source}: invalid cohort, strand, or reference bracket")
        if cohort in {"present", "masked"} and not row.get("expected_gene"):
            raise ValueError(f"{source}: expected_gene is required for a {cohort} control")
        if cohort == "deletion" and (not row.get("prior_deletion_case") or not bracket_start):
            raise ValueError(f"{source}: deletion controls require a prior evidence ID and explicit bracket")
        if cohort != "deletion" and row.get("prior_deletion_case"):
            raise ValueError(f"{source}: prior_deletion_case is only applicable to deletion controls")
        case = {column: row.get(column, "") for column in DESIGN_COLUMNS}
        case.update(cohort=cohort, reference_gene_start1=lo, reference_gene_end1=hi,
                    reference_bracket_start1=first, reference_bracket_end1=last)
        cases.append(case)
    if not cases:
        raise ValueError(f"{path}: expected at least one case")
    return cases


def load_samples(path, targets):
    samples, seen = {}, set()
    for source, row in table_rows(path, SAMPLE_FIELDS):
        sample = row["sample"]
        if not FILE_ID.fullmatch(sample) or sample.casefold() in seen:
            raise ValueError(f"{source}: invalid or duplicate sample ID")
        seen.add(sample.casefold())
        if sample in targets:
            samples[sample] = row
            for field in ("genome_fasta", "gff"):
                file = (path.parent / row[field]).resolve()
                if not file.is_file():
                    raise FileNotFoundError(f"{source}: expected {field} at {file}")
                row[field] = str(file)
    missing = set(targets) - set(samples)
    if missing:
        raise ValueError(f"{path}: missing samples {', '.join(sorted(missing))}")
    return samples


def load_neighbors(path, targets):
    neighbors = {sample: defaultdict(list) for sample in targets}
    seen = defaultdict(set)
    for source, row in table_rows(path, NEIGHBOR_FIELDS):
        sample, family = row["sample"], row["family"]
        if sample not in neighbors:
            continue
        reference, target = [{field: row[f"{side}_{field}"] for field in ANCHOR_FIELDS}
                             for side in ("reference", "target")]
        for anchor in (reference, target):
            anchor["start1"], anchor["end1"] = coordinates(anchor["start1"], anchor["end1"], source)
            if anchor["strand"] not in {"+", "-"}:
                raise ValueError(f"{source}: expected a stranded neighbor")
        for category, value in (("family", family), ("reference_gene", reference["gene"]), ("target_gene", target["gene"])):
            key = sample, category
            if value in seen[key]:
                raise ValueError(f"{source}: neighbors must be one-to-one within a sample ({category} {value})")
            seen[key].add(value)
        neighbors[sample][reference["contig"]].append((family, reference, target))
    return neighbors


def load_donors(path, cases):
    wanted = {row["reference_protein"] for row in cases}
    proteins = {}
    for identifier, sequence in fasta_records(path):
        if identifier not in wanted:
            continue
        sequence = sequence.rstrip("*")
        if identifier in proteins or not sequence or any(ch not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ" for ch in sequence):
            raise ValueError(f"{path}: invalid or duplicate donor sequence {identifier}")
        proteins[identifier] = sequence
    missing = wanted - set(proteins)
    if missing:
        raise ValueError(f"{path}: missing donor proteins {', '.join(sorted(missing))}")
    return proteins


def aligner(name):
    executable = shutil.which(name)
    if executable is None:
        raise FileNotFoundError(f"executable not found: {name}")
    run = subprocess.run([executable, "--version"], capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f"{executable} --version failed: {run.stderr.strip()}")
    return executable, run.stdout.strip() or run.stderr.strip()


def audit_pav(cases, samples, reference, donors, output_dir, *, neighbors=None, normalize_parent_bounds=False,
              minimap2="minimap2", miniprot="miniprot", threads=1):
    """Run the multiscale PAV audit, with optional collinear-neighbor evidence."""
    output_dir = Path(output_dir).resolve()
    reference, donors = Path(reference).resolve(), Path(donors).resolve()
    if output_dir.exists():
        raise FileExistsError(f"output directory already exists: {output_dir}")
    if threads < 1:
        raise ValueError("threads must be at least 1")
    if not reference.is_file():
        raise FileNotFoundError(f"reference FASTA not found: {reference}")
    case_manifest, sample_manifest = Path(cases).resolve(), Path(samples).resolve()
    neighbor_manifest = Path(neighbors).resolve() if neighbors is not None else None
    cases = load_cases(case_manifest)
    targets = tuple(dict.fromkeys(row["sample"] for row in cases))
    samples = load_samples(sample_manifest, targets)
    proteins = load_donors(donors, cases)
    anchors = load_neighbors(neighbor_manifest, targets) if neighbor_manifest is not None else None
    minimap2, minimap2_version = aligner(minimap2)
    miniprot, miniprot_version = aligner(miniprot)

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".brassitrace-pav-", dir=output_dir.parent) as temp:
        staged = Path(temp) / "result"
        flank = staged / "flanks"
        flank.mkdir(parents=True)
        changes = []
        if normalize_parent_bounds:
            annotation = staged / "annotation"
            annotation.mkdir()
            for sample, row in samples.items():
                gff, edits = normalize_gene_bounds(Path(row["gff"]), annotation / f"{sample}.analysis.gff3", sample)
                row["gff"] = str(gff)
                changes.extend(edits)
        rows, flank_anchors = map_flank_arms(
            cases, samples, proteins, reference, flank, minimap2=minimap2, miniprot=miniprot,
            threads=threads, targets=targets, arms=(ARM,),
        )
        if anchors is None:
            outcomes = [dict(locator=ARM, **{column: row.get(column, "") for column in COMBINED_COLUMNS[1:]})
                        for row in rows]
        else:
            rescue = staged / "syntenic_rescue"
            rescue.mkdir()
            recovered = rescue_flanks(rows, samples, proteins, rescue, miniprot=miniprot, neighbors_by_sample=anchors)
            outcomes = combined_evidence(rows, recovered)
        write_tsv(staged / "pav_evidence.tsv", COMBINED_COLUMNS, outcomes)
        write_tsv(staged / "flank_anchors.tsv", ANCHOR_COLUMNS, flank_anchors)
        write_tsv(staged / "gff_parent_bounds.tsv", GFF_ADJUSTMENTS, changes)
        metadata = {
            "brassitrace": __version__, "minimap2": minimap2_version, "miniprot": miniprot_version,
            "cases_tsv": str(case_manifest), "samples_tsv": str(sample_manifest),
            "neighbors_tsv": str(neighbor_manifest) if neighbor_manifest is not None else None,
            "reference_fasta": str(reference), "donor_fasta": str(donors), "samples": targets,
            "threads": threads, "neighbors_enabled": anchors is not None,
            "normalize_parent_bounds": normalize_parent_bounds, "gff_parent_span_adjustments": len(changes),
            "cases": len(cases), "classification": dict(Counter(row["classification"] for row in outcomes)),
        }
        (staged / "pav_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        if output_dir.exists():
            raise FileExistsError(f"output directory already exists: {output_dir}")
        staged.rename(output_dir)
    return output_dir / "pav_evidence.tsv"
