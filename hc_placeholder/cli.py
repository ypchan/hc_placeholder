import argparse
from pathlib import Path

from .core import (
    DEFAULT_DOMAIN,
    __version__,
    build_placeholder_taxonomy,
    check_executable,
    load_validated_fasta_records,
    run_vsearch_hierarchical_clustering,
    validate_tax_token,
    write_mapping_table,
    write_placeholder_name_table,
    write_rank_summary,
    write_sintax_fasta,
    write_taxonomy_table,
)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="hc-placeholder",
        description=(
            "Build hierarchical placeholder taxonomy using vsearch. "
            "No 100% clustering step. Output FASTA contains all original sequences "
            "with SINTAX-compatible taxonomy."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input FASTA file.",
    )

    parser.add_argument(
        "-o", "--outdir",
        default="hier_placeholder",
        help="Output directory. Default: hier_placeholder",
    )

    parser.add_argument(
        "--prefix",
        default="FLPace16S",
        help="Prefix for output files and placeholder names.",
    )

    parser.add_argument(
        "--domain",
        default=DEFAULT_DOMAIN,
        help="Domain label written to SINTAX FASTA and taxonomy tables.",
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=24,
        help="Number of vsearch threads.",
    )

    parser.add_argument(
        "--strand",
        choices=["plus", "both"],
        default="both",
        help="vsearch strand option.",
    )

    parser.add_argument(
        "--vsearch",
        default="vsearch",
        help="Path to vsearch executable.",
    )

    parser.add_argument(
        "--skip-clustering",
        action="store_true",
        help=(
            "Skip vsearch clustering and only parse existing UC files. "
            "Use this when clustering has already been completed."
        ),
    )

    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    input_fasta = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()
    prefix = args.prefix
    domain = args.domain

    if not input_fasta.exists():
        raise FileNotFoundError(f"Input FASTA not found: {input_fasta}")

    validate_tax_token(prefix, "prefix")
    validate_tax_token(domain, "domain")

    if args.threads < 1:
        raise ValueError("--threads must be >= 1")

    fasta_records = load_validated_fasta_records(input_fasta)

    outdir.mkdir(parents=True, exist_ok=True)

    if not args.skip_clustering:
        check_executable(args.vsearch)

    print()
    print("[INFO] Input FASTA :", input_fasta)
    print("[INFO] Output dir  :", outdir)
    print("[INFO] Prefix      :", prefix)
    print("[INFO] Domain      :", domain)
    print("[INFO] Threads     :", args.threads)
    print("[INFO] Strand      :", args.strand)
    print("[INFO] VSEARCH     :", args.vsearch)
    print("[INFO] Skip cluster:", args.skip_clustering)

    if not args.skip_clustering:
        run_vsearch_hierarchical_clustering(
            input_fasta=input_fasta,
            outdir=outdir,
            prefix=prefix,
            threads=args.threads,
            strand=args.strand,
            vsearch_bin=args.vsearch,
        )
    else:
        print("[INFO] Skip vsearch clustering. Existing UC files will be used.")

    records, placeholder_maps = build_placeholder_taxonomy(
        input_fasta=input_fasta,
        outdir=outdir,
        prefix=prefix,
        domain=domain,
        fasta_records=fasta_records,
    )

    output_fasta = outdir / f"{prefix}.placeholder.sintax.fa"
    mapping_tsv = outdir / f"{prefix}.placeholder.hierarchy.mapping.tsv"
    taxonomy_tsv = outdir / f"{prefix}.placeholder.taxonomy.tsv"
    summary_tsv = outdir / f"{prefix}.placeholder.rank.summary.tsv"
    name_map_tsv = outdir / f"{prefix}.placeholder.name.map.tsv"

    write_sintax_fasta(records, output_fasta)
    write_mapping_table(records, mapping_tsv)
    write_taxonomy_table(records, taxonomy_tsv)
    write_rank_summary(placeholder_maps, len(records), summary_tsv)
    write_placeholder_name_table(placeholder_maps, name_map_tsv)

    print()
    print("[INFO] All jobs finished.")
    print("[INFO] Main outputs:")
    print(f"  FASTA        : {output_fasta}")
    print(f"  Mapping TSV  : {mapping_tsv}")
    print(f"  Taxonomy TSV : {taxonomy_tsv}")
    print(f"  Summary TSV  : {summary_tsv}")
    print(f"  Name map TSV : {name_map_tsv}")


if __name__ == "__main__":
    main()
