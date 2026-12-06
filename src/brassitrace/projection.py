import csv
import json
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import __version__
from .evidence import RUN_COLUMNS, load_windows, read_manifest, summarize_alignments


QUERY_COLUMNS = ("window_id", "donor", "query_id", "query_path")
FILE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
MINIPROT_OPTIONS = ("-t", "1", "--outs", "0.80", "--outc", "0.30")


def input_file(root, relative):
    path = (root / relative).resolve()
    if root not in path.parents or not path.is_file():
        raise ValueError(f"expected an input file within {root}: {relative}")
    return path


def check_fasta(path, expected_id):
    with path.open("rb") as handle:
        header = handle.readline().split(maxsplit=1)
        if not header or header[0] != (">" + expected_id).encode("ascii"):
            raise ValueError(f"{path}: expected FASTA ID {expected_id}")
        length = 0
        for line in handle:
            sequence = line.strip()
            if sequence.startswith(b">"):
                raise ValueError(f"{path}: expected a single FASTA record")
            length += len(sequence)
    if not length:
        raise ValueError(f"{path}: empty FASTA record")
    return length


def project_windows(input_dir, target_gff, output_dir, *, revised_gff=None, miniprot="miniprot", threads=1):
    input_dir = Path(input_dir).resolve()
    output_dir = Path(output_dir).resolve()
    target_gff = Path(target_gff)
    revised_gff = Path(revised_gff) if revised_gff is not None else None
    windows_path = input_dir / "windows.tsv"
    queries_path = input_dir / "queries.tsv"
    windows = load_windows(windows_path)
    if output_dir.exists():
        raise FileExistsError(f"output directory already exists: {output_dir}")
    for annotation in (target_gff, revised_gff):
        if annotation is not None and not annotation.is_file():
            raise FileNotFoundError(f"annotation does not exist: {annotation}")
    if threads < 1:
        raise ValueError("threads must be at least 1")
    tasks = []
    query_ids = set()
    references = {}
    for number, (window_id, donor, query_id, query_path) in read_manifest(queries_path, QUERY_COLUMNS):
        if (window_id not in windows or not FILE_ID.fullmatch(window_id) or not FILE_ID.fullmatch(query_id)
                or query_id.casefold() in query_ids):
            raise ValueError(f"{queries_path}:{number}: invalid window, invalid query ID, or duplicate query ID")
        query_ids.add(query_id.casefold())
        if window_id not in references:
            reference = input_file(input_dir, f"regions/{window_id}.fa")
            if check_fasta(reference, window_id) != windows[window_id].length:
                raise ValueError(f"{reference}: FASTA length differs from window coordinates")
            references[window_id] = reference
        query = input_file(input_dir, query_path)
        check_fasta(query, query_id)
        tasks.append((window_id, donor, query_id, references[window_id], query))
    executable = build_version = None
    if tasks:
        executable = shutil.which(miniprot)
        if executable is None:
            raise FileNotFoundError(f"miniprot executable not found: {miniprot}")
        version = subprocess.run([executable, "--version"], capture_output=True, text=True)
        if version.returncode != 0:
            raise RuntimeError(f"miniprot --version failed: {version.stderr.strip()}")
        build_version = version.stdout.strip() or version.stderr.strip()
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".brassitrace-", dir=output_dir.parent) as working_dir:
        staged = Path(working_dir) / "result"
        (staged / "paf").mkdir(parents=True)

        def align(task):
            window_id, donor, query_id, reference, query = task
            relative = f"paf/{query_id}.paf"
            with (staged / relative).open("wb") as handle:
                run = subprocess.run(
                    [executable, *MINIPROT_OPTIONS, str(reference), str(query)],
                    stdout=handle, stderr=subprocess.PIPE, text=True,
                )
            if run.returncode != 0:
                raise RuntimeError(f"miniprot failed for {query_id} ({run.returncode}): {run.stderr[-1500:].strip()}")
            return (window_id, donor, query_id, relative)

        runs_path = staged / "runs.tsv"
        with ThreadPoolExecutor(max_workers=threads) as pool, runs_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(RUN_COLUMNS)
            writer.writerows(pool.map(align, tasks))
        shutil.copyfile(windows_path, staged / "windows.tsv")
        shutil.copyfile(queries_path, staged / "queries.tsv")
        metadata = {
            "brassitrace": __version__,
            "input_dir": str(input_dir),
            "miniprot": build_version,
            "miniprot_options": list(MINIPROT_OPTIONS),
            "query_count": len(tasks),
            "revised_gff": str(revised_gff.resolve()) if revised_gff is not None else None,
            "target_gff": str(target_gff.resolve()),
            "threads": threads,
            "window_count": len(windows),
        }
        (staged / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        summarize_alignments(windows_path, runs_path, target_gff, staged / "projection_evidence.tsv", revised_gff=revised_gff)
        staged.rename(output_dir)
    return output_dir / "projection_evidence.tsv"
