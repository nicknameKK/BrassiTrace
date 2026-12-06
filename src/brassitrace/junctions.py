"""Read exact strand-specific splice observations from STAR junction tables."""

from pathlib import Path

from .evidence import open_text


STRANDS = {"0": None, "1": "+", "2": "-"}


def junction_sources(values):
    sources = {}
    for value in values:
        label, separator, filename = value.partition("=")
        if not separator or not label.strip() or not filename or label in sources:
            raise ValueError(f"expected one RUN=STAR_SJ_TABLE path per unique sample: {value!r}")
        sources[label] = Path(filename).resolve()
    if not sources or len(set(sources.values())) != len(sources):
        raise ValueError("use at least one STAR junction table and supply each file once")
    return sources


def spliced_introns(blocks):
    """Use one-based inclusive coding blocks and emit one-based inclusive introns."""
    return tuple((left[1] + 1, right[0] - 1) for left, right in zip(blocks, blocks[1:]))


def load_star_junctions(path, regions):
    junctions = {}
    with open_text(path) as stream:
        for line, record in enumerate(stream, 1):
            fields = record.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line}: expected 9 STAR splice junction columns")
            seqid, lo, hi, strand, motif, annotated, unique, multi, overhang = fields
            start, end = int(lo), int(hi)
            values = int(unique), int(multi), int(overhang), int(motif)
            if not seqid or not 1 <= start <= end or strand not in STRANDS or min(values) < 0:
                raise ValueError(f"{path}:{line}: invalid STAR splice junction")
            if annotated != "0":
                raise ValueError(f"{path}:{line}: use first-pass STAR junction tables from an annotation-free run")
            key = seqid, start, end, STRANDS[strand]
            if key in regions:
                if key in junctions:
                    raise ValueError(f"{path}:{line}: repeated STAR junction {key}")
                junctions[key] = values
    return junctions
