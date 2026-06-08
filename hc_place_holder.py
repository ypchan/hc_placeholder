#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Hierarchical placeholder taxonomy construction using vsearch.

Main features:
    1. No 100% clustering step.
    2. First clustering level is species-level at 97.2%.
    3. Each lower rank uses centroids from the previous rank.
    4. Domain defaults to Archaea and can be changed with --domain.
    5. Existing tax= information in FASTA headers is ignored.
    6. Output FASTA contains all original sequences.
    7. Output FASTA uses SINTAX-compatible taxonomy format.

Input FASTA header example:
    >AY846379.1.1791;tax=k:Eukaryota,p:Archaeplastida,c:Chloroplastida,o:Chlorophyta,f:Chlorophyceae,g:Sphaeropleales,s:Monoraphidium

Output FASTA header example:
    >AY846379.1.1791;tax=d:Archaea,p:FLPace16S_p000001,c:FLPace16S_c000001,o:FLPace16S_o000001,f:FLPace16S_f000001,g:FLPace16S_g000001,s:FLPace16S_s000001
"""

import argparse
import re
import shutil
import subprocess
from pathlib import Path
from collections import Counter, OrderedDict


__version__ = "0.1.0"


# ============================================================
# Default rank thresholds
# ============================================================

RANKS = [
    "species",
    "genus",
    "family",
    "order",
    "class",
    "phylum",
]

IDS = [
    "0.972",
    "0.901",
    "0.801",
    "0.729",
    "0.722",
    "0.696",
]

RANK_CODES = {
    "phylum": "p",
    "class": "c",
    "order": "o",
    "family": "f",
    "genus": "g",
    "species": "s",
}

DEFAULT_DOMAIN = "Archaea"
INVALID_TAX_TOKEN_CHARS = re.compile(r"[\s,;:\t\r\n]")


# ============================================================
# FASTA functions
# ============================================================

def clean_seq_id(full_id: str) -> str:
    """
    Extract clean sequence ID from FASTA header.

    Example:
        AY846379.1.1791;tax=k:Eukaryota,p:Archaeplastida,...

    Return:
        AY846379.1.1791
    """
    first_token = full_id.strip().split()[0]
    clean_id = first_token.split(";tax=")[0]
    return clean_id


def validate_tax_token(value: str, label: str):
    """
    Validate a token used in SINTAX taxonomy labels or placeholder names.
    """
    if not value:
        raise ValueError(f"{label} cannot be empty.")

    if INVALID_TAX_TOKEN_CHARS.search(value):
        raise ValueError(
            f"{label} contains whitespace or SINTAX separator characters: {value!r}"
        )


def _summarize_duplicates(counter: Counter, limit: int = 5) -> str:
    duplicated = [value for value, count in counter.items() if count > 1]
    shown = ", ".join(repr(value) for value in duplicated[:limit])

    if len(duplicated) > limit:
        shown += f", ... ({len(duplicated)} total)"

    return shown


def validate_fasta_records(records, fasta_file: Path):
    """
    Validate assumptions required by vsearch UC tracing and SINTAX output.
    """
    if not records:
        raise RuntimeError(f"No FASTA records found: {fasta_file}")

    original_id_counts = Counter(r["original_id"] for r in records)
    seq_id_counts = Counter(r["seq_id"] for r in records)

    if any(count > 1 for count in original_id_counts.values()):
        raise RuntimeError(
            "Input FASTA contains duplicated original IDs. "
            "vsearch UC tracing requires unique FASTA labels. "
            f"Examples: {_summarize_duplicates(original_id_counts)}"
        )

    if any(count > 1 for count in seq_id_counts.values()):
        raise RuntimeError(
            "Input FASTA contains duplicated clean sequence IDs after removing ;tax=. "
            "The SINTAX FASTA output would contain duplicated sequence labels. "
            f"Examples: {_summarize_duplicates(seq_id_counts)}"
        )

    empty_seq_ids = [r["original_id"] for r in records if not r["sequence"]]
    if empty_seq_ids:
        shown = ", ".join(repr(value) for value in empty_seq_ids[:5])
        if len(empty_seq_ids) > 5:
            shown += f", ... ({len(empty_seq_ids)} total)"
        raise RuntimeError(f"Input FASTA contains empty sequences. Examples: {shown}")


def load_validated_fasta_records(fasta_file: Path):
    records = read_fasta_records(fasta_file)
    validate_fasta_records(records, fasta_file)
    return records


def read_fasta_records(fasta_file: Path):
    """
    Read FASTA records.

    Return:
        list of dict:
            original_id : original FASTA ID used by vsearch
            seq_id      : clean sequence ID before ;tax=
            sequence    : sequence string
    """
    records = []
    current_id = None
    seq_chunks = []

    with open(fasta_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    records.append({
                        "original_id": current_id,
                        "seq_id": clean_seq_id(current_id),
                        "sequence": "".join(seq_chunks),
                    })

                current_id = line[1:].strip().split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())

        if current_id is not None:
            records.append({
                "original_id": current_id,
                "seq_id": clean_seq_id(current_id),
                "sequence": "".join(seq_chunks),
            })

    return records


def write_sintax_fasta(records, output_fasta: Path):
    """
    Write all original sequences to FASTA with SINTAX-compatible taxonomy.

    This function writes all original input sequences, not only centroids.

    Output header example:
        >AY846379.1.1791;tax=d:Archaea,p:FLPace16S_p000001,c:FLPace16S_c000001,o:FLPace16S_o000001,f:FLPace16S_f000001,g:FLPace16S_g000001,s:FLPace16S_s000001
    """
    with open(output_fasta, "w", encoding="utf-8") as out:
        for r in records:
            tax_string = ",".join([
                f"d:{r['d_name']}",
                f"p:{r['p_name']}",
                f"c:{r['c_name']}",
                f"o:{r['o_name']}",
                f"f:{r['f_name']}",
                f"g:{r['g_name']}",
                f"s:{r['s_name']}",
            ])

            out.write(f">{r['seq_id']};tax={tax_string}\n")

            seq = r["sequence"]
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")


# ============================================================
# vsearch functions
# ============================================================

def check_executable(program: str):
    """
    Check whether an executable is available in PATH.
    """
    if shutil.which(program) is None:
        raise RuntimeError(f"Executable not found in PATH: {program}")


def run_command(cmd):
    """
    Run shell command safely.
    """
    print("[CMD]", " ".join(str(x) for x in cmd))

    result = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    if result.stdout:
        print(result.stdout)

    if result.stderr:
        print(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(
            "Command failed with non-zero exit code.\n"
            f"Exit code: {result.returncode}\n"
            f"Command: {' '.join(str(x) for x in cmd)}"
        )


def run_vsearch_hierarchical_clustering(
    input_fasta: Path,
    outdir: Path,
    prefix: str,
    threads: int,
    strand: str,
    vsearch_bin: str,
):
    """
    Run hierarchical clustering using vsearch.

    Clustering path:
        input FASTA
            -> species 0.972
            -> genus   0.901
            -> family  0.801
            -> order   0.729
            -> class   0.722
            -> phylum  0.696

    Each rank uses previous rank's centroids as input.
    """
    current_input = input_fasta

    for rank, identity in zip(RANKS, IDS):
        level_prefix = outdir / f"{prefix}.{rank}.id{identity}"
        centroid_fasta = Path(f"{level_prefix}.centroids.fa")
        uc_file = Path(f"{level_prefix}.uc")

        print()
        print("=" * 70)
        print(f"[INFO] Rank     : {rank}")
        print(f"[INFO] Identity : {identity}")
        print(f"[INFO] Input    : {current_input}")
        print(f"[INFO] Centroid : {centroid_fasta}")
        print(f"[INFO] UC file  : {uc_file}")
        print("=" * 70)

        cmd = [
            vsearch_bin,
            "--cluster_fast", str(current_input),
            "--id", identity,
            "--strand", strand,
            "--threads", str(threads),
            "--centroids", str(centroid_fasta),
            "--uc", str(uc_file),
            "--fasta_width", "0",
        ]

        run_command(cmd)

        current_input = centroid_fasta

    print()
    print("[INFO] Hierarchical vsearch clustering finished.")


# ============================================================
# UC parsing and placeholder taxonomy
# ============================================================

def parse_uc(uc_file: Path):
    """
    Parse vsearch UC file.

    Return:
        member_to_centroid dict

    UC fields used:
        S line:
            field 8 = centroid itself
        H line:
            field 8 = query/member
            field 9 = target/centroid
    """
    member_to_centroid = {}

    with open(uc_file, "r", encoding="utf-8", errors="replace") as f:
        for line_no, line in enumerate(f, start=1):
            line = line.rstrip("\n")

            if not line or line.startswith("#"):
                continue

            fields = line.split("\t")
            record_type = fields[0]

            if record_type == "S":
                if len(fields) < 9:
                    raise RuntimeError(
                        f"Malformed UC S record in {uc_file} at line {line_no}: "
                        f"expected at least 9 fields, found {len(fields)}"
                    )
                centroid = fields[8]
                member_to_centroid[centroid] = centroid

            elif record_type == "H":
                if len(fields) < 10:
                    raise RuntimeError(
                        f"Malformed UC H record in {uc_file} at line {line_no}: "
                        f"expected at least 10 fields, found {len(fields)}"
                    )
                member = fields[8]
                centroid = fields[9]
                member_to_centroid[member] = centroid

            else:
                continue

    return member_to_centroid


def make_placeholder_ids(values, rank_code: str, prefix: str):
    """
    Create placeholder names.

    Example:
        FLPace16S_p000001
        FLPace16S_c000001
        FLPace16S_o000001
        FLPace16S_f000001
        FLPace16S_g000001
        FLPace16S_s000001

    Note:
        These names do not include p__, c__, o__, etc.,
        because the SINTAX header already uses p:, c:, o:, etc.
    """
    mapping = OrderedDict()
    counter = 1

    for value in values:
        if value not in mapping:
            mapping[value] = f"{prefix}_{rank_code}{counter:06d}"
            counter += 1

    return mapping


def build_placeholder_taxonomy(
    input_fasta: Path,
    outdir: Path,
    prefix: str,
    domain: str = DEFAULT_DOMAIN,
    fasta_records=None,
):
    """
    Build hierarchical placeholder taxonomy from vsearch UC files.
    """
    validate_tax_token(prefix, "prefix")
    validate_tax_token(domain, "domain")

    if fasta_records is None:
        fasta_records = load_validated_fasta_records(input_fasta)
    else:
        validate_fasta_records(fasta_records, input_fasta)

    print(f"[INFO] Input sequences: {len(fasta_records)}")

    level_maps = {}

    for rank, identity in zip(RANKS, IDS):
        uc_file = outdir / f"{prefix}.{rank}.id{identity}.uc"

        if not uc_file.exists():
            raise FileNotFoundError(f"UC file not found: {uc_file}")

        level_maps[rank] = parse_uc(uc_file)
        print(f"[INFO] Parsed UC: {rank:8s} id{identity}, records={len(level_maps[rank])}")

    records = []

    for rec in fasta_records:
        original_id = rec["original_id"]

        try:
            species_centroid = level_maps["species"][original_id]
            genus_centroid = level_maps["genus"][species_centroid]
            family_centroid = level_maps["family"][genus_centroid]
            order_centroid = level_maps["order"][family_centroid]
            class_centroid = level_maps["class"][order_centroid]
            phylum_centroid = level_maps["phylum"][class_centroid]

        except KeyError as e:
            raise RuntimeError(
                f"Failed to trace hierarchy for original_id:\n"
                f"  {original_id}\n"
                f"Missing key:\n"
                f"  {e}\n\n"
                f"Possible reasons:\n"
                f"  1. FASTA IDs were modified during clustering.\n"
                f"  2. UC files do not match the input FASTA.\n"
                f"  3. Intermediate centroids were manually changed.\n"
            )

        records.append({
            "original_id": original_id,
            "seq_id": rec["seq_id"],
            "sequence": rec["sequence"],
            "species_centroid": species_centroid,
            "genus_centroid": genus_centroid,
            "family_centroid": family_centroid,
            "order_centroid": order_centroid,
            "class_centroid": class_centroid,
            "phylum_centroid": phylum_centroid,
            "d_name": domain,
        })

    phylum_ids = make_placeholder_ids(
        [r["phylum_centroid"] for r in records],
        "p",
        prefix,
    )

    class_ids = make_placeholder_ids(
        [r["class_centroid"] for r in records],
        "c",
        prefix,
    )

    order_ids = make_placeholder_ids(
        [r["order_centroid"] for r in records],
        "o",
        prefix,
    )

    family_ids = make_placeholder_ids(
        [r["family_centroid"] for r in records],
        "f",
        prefix,
    )

    genus_ids = make_placeholder_ids(
        [r["genus_centroid"] for r in records],
        "g",
        prefix,
    )

    species_ids = make_placeholder_ids(
        [r["species_centroid"] for r in records],
        "s",
        prefix,
    )

    for r in records:
        r["p_name"] = phylum_ids[r["phylum_centroid"]]
        r["c_name"] = class_ids[r["class_centroid"]]
        r["o_name"] = order_ids[r["order_centroid"]]
        r["f_name"] = family_ids[r["family_centroid"]]
        r["g_name"] = genus_ids[r["genus_centroid"]]
        r["s_name"] = species_ids[r["species_centroid"]]

        r["lineage"] = ",".join([
            f"d:{r['d_name']}",
            f"p:{r['p_name']}",
            f"c:{r['c_name']}",
            f"o:{r['o_name']}",
            f"f:{r['f_name']}",
            f"g:{r['g_name']}",
            f"s:{r['s_name']}",
        ])

    return records, {
        "phylum": phylum_ids,
        "class": class_ids,
        "order": order_ids,
        "family": family_ids,
        "genus": genus_ids,
        "species": species_ids,
    }


# ============================================================
# Output tables
# ============================================================

def write_mapping_table(records, output_tsv: Path):
    """
    Write full hierarchy mapping table.
    """
    cols = [
        "seq_id",
        "original_id",
        "species_centroid",
        "genus_centroid",
        "family_centroid",
        "order_centroid",
        "class_centroid",
        "phylum_centroid",
        "d_name",
        "p_name",
        "c_name",
        "o_name",
        "f_name",
        "g_name",
        "s_name",
        "lineage",
    ]

    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("\t".join(cols) + "\n")
        for r in records:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")


def write_taxonomy_table(records, output_tsv: Path):
    """
    Write compact taxonomy table.
    """
    cols = [
        "seq_id",
        "original_id",
        "d_tax",
        "p_tax",
        "c_tax",
        "o_tax",
        "f_tax",
        "g_tax",
        "s_tax",
    ]

    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("\t".join(cols) + "\n")

        for r in records:
            row = {
                "seq_id": r["seq_id"],
                "original_id": r["original_id"],
                "d_tax": r["d_name"],
                "p_tax": r["p_name"],
                "c_tax": r["c_name"],
                "o_tax": r["o_name"],
                "f_tax": r["f_name"],
                "g_tax": r["g_name"],
                "s_tax": r["s_name"],
            }
            out.write("\t".join(row[c] for c in cols) + "\n")


def write_rank_summary(placeholder_maps, n_sequences: int, output_tsv: Path):
    """
    Write rank count summary.
    """
    summary = [
        ("domain", 1),
        ("phylum", len(placeholder_maps["phylum"])),
        ("class", len(placeholder_maps["class"])),
        ("order", len(placeholder_maps["order"])),
        ("family", len(placeholder_maps["family"])),
        ("genus", len(placeholder_maps["genus"])),
        ("species", len(placeholder_maps["species"])),
        ("sequence", n_sequences),
    ]

    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("rank\tcount\n")
        for rank, count in summary:
            out.write(f"{rank}\t{count}\n")


def write_placeholder_name_table(placeholder_maps, output_tsv: Path):
    """
    Write centroid-to-placeholder-name mapping table.

    This table is useful for tracking which centroid represents each placeholder.
    """
    with open(output_tsv, "w", encoding="utf-8") as out:
        out.write("rank\tcentroid_id\tplaceholder_name\n")

        for rank in ["phylum", "class", "order", "family", "genus", "species"]:
            for centroid_id, placeholder_name in placeholder_maps[rank].items():
                out.write(f"{rank}\t{centroid_id}\t{placeholder_name}\n")


# ============================================================
# CLI
# ============================================================

def parse_args():
    parser = argparse.ArgumentParser(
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

    return parser.parse_args()


def main():
    args = parse_args()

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
