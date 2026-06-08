import argparse
import difflib
import sys
import textwrap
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


DEFAULT_OUTDIR = "hc_cluster"
DEFAULT_PLACEHOLDER_PREFIX = "hifimeta"


class HelpFormatter(
    argparse.RawDescriptionHelpFormatter,
):
    def _get_help_string(self, action):
        help_text = action.help

        if (
            "%(default)" not in help_text
            and action.default is not argparse.SUPPRESS
            and action.default is not None
            and action.option_strings
        ):
            help_text += " (default: %(default)s)"

        return help_text


class SmartArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        self._print_message(f"\nError: {message}\n", sys.stderr)

        hint = self._build_error_hint(message)
        if hint:
            self._print_message(f"\nHint: {hint}\n", sys.stderr)

        self._print_message(
            "\nRun `hc-placeholder --help` for full usage and examples.\n",
            sys.stderr,
        )
        self.exit(2)

    def _build_error_hint(self, message):
        if message.startswith("unrecognized arguments:"):
            return self._unknown_argument_hint(message)

        if "expected one argument" in message:
            return "The option was provided without its value. Add the missing value after the option."

        if "invalid choice" in message:
            return "Check the accepted values listed in the usage line."

        return None

    def _unknown_argument_hint(self, message):
        unknown_tokens = message.partition(":")[2].split()
        suggestions = []

        for token in unknown_tokens:
            if not token.startswith("-"):
                continue

            suggestion = self._closest_visible_option(token)
            if suggestion:
                suggestions.append(f"`{token}` -> `{suggestion}`")

        if suggestions:
            return "Did you mean " + ", ".join(suggestions) + "?"

        return "Check option spelling. Common options are `--input`, `--output-prefix`, and `--placeholder-prefix`."

    def _closest_visible_option(self, token):
        visible_options = []

        for action in self._actions:
            if action.help == argparse.SUPPRESS:
                continue
            visible_options.extend(action.option_strings)

        matches = difflib.get_close_matches(token, visible_options, n=1, cutoff=0.55)
        if matches:
            return matches[0]

        legacy_map = {
            "--prefix": "--output-prefix",
            "--threads": "--vsearch-threads",
        }
        return legacy_map.get(token)


def parse_args(argv=None):
    parser = SmartArgumentParser(
        prog="hc-placeholder",
        usage="hc-placeholder -i FASTA --output-prefix NAME [options]",
        description=(
            "Build hierarchical placeholder taxonomy using vsearch. "
            "It clusters with vsearch, traces UC files, and writes SINTAX-compatible "
            "FASTA plus audit TSV tables."
        ),
        epilog=textwrap.dedent(
            """
            Examples:
              hc-placeholder -i input.fa --output-prefix FLPace16S
              hc-placeholder -i input.fa --output-prefix FLPace16S --placeholder-prefix hifimeta
              hc-placeholder -i input.fa --output-prefix FLPace16S --skip-clustering

            Prefixes:
              --output-prefix       Prefix for output files and vsearch UC/centroid files.
              --placeholder-prefix  Prefix written inside placeholder taxonomy labels.
            """
        ),
        formatter_class=HelpFormatter,
    )

    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    required = parser.add_argument_group("required inputs")
    output = parser.add_argument_group("output naming")
    taxonomy = parser.add_argument_group("taxonomy labels")
    vsearch = parser.add_argument_group("vsearch options")
    workflow = parser.add_argument_group("workflow")

    required.add_argument(
        "-i", "--input",
        metavar="FASTA",
        help="Input FASTA file.",
    )

    required.add_argument(
        "--output-prefix",
        metavar="NAME",
        help="Required. Prefix for output files and vsearch UC/centroid files.",
    )

    output.add_argument(
        "-o", "--outdir",
        default=DEFAULT_OUTDIR,
        metavar="DIR",
        help="Output directory.",
    )

    output.add_argument(
        "--prefix",
        dest="legacy_prefix",
        metavar="NAME",
        help=argparse.SUPPRESS,
    )

    taxonomy.add_argument(
        "--placeholder-prefix",
        default=DEFAULT_PLACEHOLDER_PREFIX,
        metavar="NAME",
        help="Prefix used inside placeholder taxonomy labels, for example hifimeta_g000001.",
    )

    taxonomy.add_argument(
        "--domain",
        default=DEFAULT_DOMAIN,
        metavar="NAME",
        help="Domain label written to SINTAX FASTA and taxonomy tables.",
    )

    vsearch.add_argument(
        "--vsearch-threads",
        dest="vsearch_threads",
        type=int,
        default=24,
        metavar="N",
        help=(
            "Threads passed to `vsearch --threads`. "
            "The Python parsing and table-writing steps are single-process."
        ),
    )

    vsearch.add_argument(
        "--threads",
        dest="legacy_threads",
        type=int,
        help=argparse.SUPPRESS,
    )

    vsearch.add_argument(
        "--strand",
        choices=["plus", "both"],
        default="both",
        help="Value passed to `vsearch --strand`.",
    )

    vsearch.add_argument(
        "--vsearch",
        default="vsearch",
        metavar="PATH",
        help="Path to vsearch executable.",
    )

    workflow.add_argument(
        "--skip-clustering",
        action="store_true",
        help=(
            "Skip vsearch clustering and only parse existing UC files. "
            "Use this when clustering has already been completed."
        ),
    )

    if argv is None:
        argv = sys.argv[1:]

    if not argv:
        parser.print_help(sys.stderr)
        parser.exit(
            2,
            "\nError: missing required arguments: --input/-i and --output-prefix\n\n"
            "Example:\n"
            "  hc-placeholder -i input.fa --output-prefix FLPace16S\n",
        )

    args = parser.parse_args(argv)

    if args.legacy_prefix and args.output_prefix:
        parser.error("do not use --prefix together with --output-prefix; use --output-prefix only")

    if args.legacy_prefix:
        args.output_prefix = args.legacy_prefix
        print(
            "[WARN] --prefix is deprecated; use --output-prefix for output file naming.",
            file=sys.stderr,
        )

    if args.legacy_threads is not None:
        args.vsearch_threads = args.legacy_threads
        print(
            "[WARN] --threads is deprecated; use --vsearch-threads to make the scope explicit.",
            file=sys.stderr,
        )

    missing = []
    if not args.input:
        missing.append("--input/-i")
    if not args.output_prefix:
        missing.append("--output-prefix")

    if missing:
        parser.error(
            "missing required argument(s): "
            + ", ".join(missing)
            + ". Example: hc-placeholder -i input.fa --output-prefix FLPace16S"
        )

    if args.vsearch_threads < 1:
        parser.error("--vsearch-threads must be >= 1")

    return args


def missing_input_message(input_fasta: Path) -> str:
    message = f"Error: input FASTA not found: {input_fasta}"
    parent = input_fasta.parent

    if not parent.exists():
        return message + f"\nHint: parent directory does not exist: {parent}"

    candidates = [path.name for path in parent.iterdir() if path.is_file()]
    matches = difflib.get_close_matches(input_fasta.name, candidates, n=3, cutoff=0.45)

    if matches:
        shown = ", ".join(str(parent / match) for match in matches)
        return message + f"\nHint: did you mean one of these files? {shown}"

    return message + "\nHint: check the FASTA path after --input/-i."


def main(argv=None):
    args = parse_args(argv)
    try:
        run(args)
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        raise SystemExit(f"Error: {exc}") from None


def run(args):

    input_fasta = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()
    output_prefix = args.output_prefix
    placeholder_prefix = args.placeholder_prefix
    domain = args.domain

    if not input_fasta.exists():
        raise SystemExit(missing_input_message(input_fasta))

    validate_tax_token(output_prefix, "output-prefix")
    validate_tax_token(placeholder_prefix, "placeholder-prefix")
    validate_tax_token(domain, "domain")

    fasta_records = load_validated_fasta_records(input_fasta)

    outdir.mkdir(parents=True, exist_ok=True)

    if not args.skip_clustering:
        check_executable(args.vsearch)

    print()
    print("[INFO] Input FASTA        :", input_fasta)
    print("[INFO] Output dir         :", outdir)
    print("[INFO] Output prefix      :", output_prefix)
    print("[INFO] Placeholder prefix :", placeholder_prefix)
    print("[INFO] Domain             :", domain)
    print("[INFO] VSEARCH threads    :", args.vsearch_threads)
    print("[INFO] Strand             :", args.strand)
    print("[INFO] VSEARCH            :", args.vsearch)
    print("[INFO] Skip clustering    :", args.skip_clustering)

    if not args.skip_clustering:
        run_vsearch_hierarchical_clustering(
            input_fasta=input_fasta,
            outdir=outdir,
            prefix=output_prefix,
            threads=args.vsearch_threads,
            strand=args.strand,
            vsearch_bin=args.vsearch,
        )
    else:
        print("[INFO] Skip vsearch clustering. Existing UC files will be used.")

    records, placeholder_maps = build_placeholder_taxonomy(
        input_fasta=input_fasta,
        outdir=outdir,
        prefix=output_prefix,
        domain=domain,
        fasta_records=fasta_records,
        placeholder_prefix=placeholder_prefix,
    )

    output_fasta = outdir / f"{output_prefix}.placeholder.sintax.fa"
    mapping_tsv = outdir / f"{output_prefix}.placeholder.hierarchy.mapping.tsv"
    taxonomy_tsv = outdir / f"{output_prefix}.placeholder.taxonomy.tsv"
    summary_tsv = outdir / f"{output_prefix}.placeholder.rank.summary.tsv"
    name_map_tsv = outdir / f"{output_prefix}.placeholder.name.map.tsv"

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
