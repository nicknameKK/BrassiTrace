import argparse
import csv
import sys
from pathlib import Path

from . import __version__
from .junctions import junction_sources
from .pav import audit_pav
from .prepare import prepare_windows
from .projection import project_windows
from .review import review_candidates


def positive_int(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def nonnegative_int(value):
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("must be at least 0")
    return number


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build and review evidence for plant genome annotation.")
    parser.add_argument("--version", action="version", version=f"BrassiTrace {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare", help="nominate WGT-constrained windows and extract donor proteins")
    prepare.add_argument("--anchors", required=True, type=Path, help="ordered WGT anchor TSV")
    prepare.add_argument("--samples", required=True, type=Path, help="target and donor FASTA/GFF3 sample TSV")
    prepare.add_argument("--data-root", type=Path, help="base for relative sample paths (default: sample TSV directory)")
    prepare.add_argument("--output-dir", required=True, type=Path, help="new directory for projection inputs")
    prepare.add_argument("--max-anchor-step", type=positive_int, default=5, help="maximum ancestral slots to either flank (default: 5)")
    prepare.add_argument("--max-window-bp", type=positive_int, default=100_000, help="maximum target gap length (default: 100000)")
    prepare.add_argument("--min-donors", type=positive_int, default=2, help="minimum syntenic donor genomes to nominate (default: 2)")
    prepare.add_argument("--per-subgenome", type=positive_int, help="limit candidate windows per subgenome (default: all)")
    prepare.add_argument("--controls-per-subgenome", type=nonnegative_int, default=0, help="known annotated loci per subgenome to stage as controls (default: 0)")
    prepare.add_argument("--control-flank-bp", type=nonnegative_int, default=1000, help="flank length for positive controls (default: 1000)")

    project = commands.add_parser("project", help="map donor proteins to prepared target windows")
    project.add_argument("--input-dir", required=True, type=Path, help="directory with windows.tsv and queries.tsv")
    project.add_argument("--target-gff", required=True, type=Path, help="original target annotation in GFF3 or GFF3.gz")
    project.add_argument("--revised-gff", type=Path, help="optional annotation for validation on the same assembly")
    project.add_argument("--output-dir", required=True, type=Path, help="new directory for PAF and evidence TSV")
    project.add_argument("--miniprot", default="miniprot", help="miniprot executable name or path")
    project.add_argument("--threads", type=positive_int, default=1, help="maximum number of concurrent one-thread alignments")

    review = commands.add_parser("review", help="check splice evidence and export review-only CDS models")
    inputs = review.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--projection", type=Path, help="projection_evidence.tsv from the project command")
    inputs.add_argument("--candidates", type=Path, help="TSV containing a shortlist of projected loci")
    review.add_argument("--genome", required=True, type=Path, help="target FASTA used for projection")
    review.add_argument("--target-gff", required=True, type=Path, help="original target annotation in GFF3 or GFF3.gz")
    review.add_argument("--junctions", required=True, action="append", metavar="RUN=SJ.OUT.TAB", help="first-pass annotation-free STAR junction table, repeat for each library")
    review.add_argument("--min-unique-reads", type=positive_int, default=2, help="minimum unique reads in one library (default: 2)")
    review.add_argument("--min-overhang", type=positive_int, default=12, help="minimum STAR maximum overhang in that library (default: 12)")
    review.add_argument("--output-dir", required=True, type=Path, help="new directory for evidence and GFF3 proposals")

    pav = commands.add_parser("pav-audit", help="audit reported PAV loci against assembly and annotation evidence")
    pav.add_argument("--cases", required=True, type=Path, help="reference focal locus and donor TSV")
    pav.add_argument("--samples", required=True, type=Path, help="target FASTA/GFF3 manifest TSV")
    pav.add_argument("--reference", required=True, type=Path, help="reference genome FASTA for case coordinates")
    pav.add_argument("--donors", required=True, type=Path, help="protein FASTA including case donor IDs")
    pav.add_argument("--neighbors", type=Path, help="optional one-to-one conserved gene pair TSV")
    pav.add_argument("--normalize-parent-bounds", action="store_true", help="expand compatible GFF3 gene spans in analysis copies")
    pav.add_argument("--output-dir", required=True, type=Path, help="new directory for PAV evidence and alignments")
    pav.add_argument("--minimap2", default="minimap2", help="minimap2 executable name or path")
    pav.add_argument("--miniprot", default="miniprot", help="miniprot executable name or path")
    pav.add_argument("--threads", type=positive_int, default=1, help="minimap2 threads per target")
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            result = prepare_windows(
                args.anchors, args.samples, args.output_dir, data_root=args.data_root,
                max_anchor_step=args.max_anchor_step, max_window_bp=args.max_window_bp, min_donors=args.min_donors,
                per_subgenome=args.per_subgenome, controls_per_subgenome=args.controls_per_subgenome,
                control_flank_bp=args.control_flank_bp,
            )
        elif args.command == "project":
            result = project_windows(
                args.input_dir, args.target_gff, args.output_dir,
                revised_gff=args.revised_gff, miniprot=args.miniprot, threads=args.threads,
            )
        elif args.command == "review":
            result = review_candidates(
                args.projection or args.candidates, args.genome, args.target_gff, junction_sources(args.junctions), args.output_dir,
                from_projection=args.projection is not None, min_reads=args.min_unique_reads, min_overhang=args.min_overhang,
            )
        else:
            result = audit_pav(
                args.cases, args.samples, args.reference, args.donors, args.output_dir,
                neighbors=args.neighbors, normalize_parent_bounds=args.normalize_parent_bounds,
                minimap2=args.minimap2, miniprot=args.miniprot, threads=args.threads,
            )
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, csv.Error) as error:
        print(f"brassitrace: {error}", file=sys.stderr)
        return 1
    print(result)
    return 0


if __name__ == "__main__":
    sys.exit(main())
