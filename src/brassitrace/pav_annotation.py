"""Create optional GFF3 analysis copies with consistent parent spans."""

from .evidence import open_text
from .preparation import attrs, gff_rows


GFF_ADJUSTMENTS = ("sample", "gene", "contig", "strand", "old_start1", "old_end1", "new_start1", "new_end1")


def normalize_gene_bounds(source, output, sample):
    """Expand gene spans to cover their same-strand transcripts in a working copy."""
    genes, bounds = {}, {}
    for seqid, _, kind, lo, hi, _, strand, _, attributes in gff_rows(source):
        if kind not in ("gene", "mRNA", "transcript"):
            continue
        info = attrs(attributes)
        lo, hi = int(lo), int(hi)
        if kind == "gene":
            name = info.get("ID")
            if name:
                genes[name, seqid, strand] = lo, hi
        else:
            for name in info.get("Parent", "").split(","):
                key = name, seqid, strand
                previous = bounds.get(key, (lo, hi))
                bounds[key] = min(lo, previous[0]), max(hi, previous[1])
    changes, expanded = [], {}
    for key in genes.keys() & bounds.keys():
        lo, hi = genes[key]
        first, last = bounds[key]
        new = min(lo, first), max(hi, last)
        if new != (lo, hi):
            expanded[key] = new
            name, seqid, strand = key
            changes.append(dict(zip(GFF_ADJUSTMENTS, (sample, name, seqid, strand, lo, hi, *new))))
    if not expanded:
        return source, []
    with open_text(source) as original, output.open("x", encoding="utf-8", newline="") as working:
        in_fasta = False
        for line in original:
            if line.startswith("##FASTA"):
                in_fasta = True
            if not in_fasta and not line.startswith("#") and line.strip():
                fields = line.rstrip("\r\n").split("\t")
                if fields[2] == "gene":
                    key = attrs(fields[8]).get("ID"), fields[0], fields[6]
                    if key in expanded:
                        fields[3:5] = map(str, expanded[key])
                        line = "\t".join(fields) + "\n"
            working.write(line)
    return output, sorted(changes, key=lambda row: (row["contig"], row["old_start1"], row["gene"]))
