import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import hc_placeholder as hc
from hc_placeholder import cli


def uc_s(label: str) -> str:
    return "\t".join(["S", "0", "100", "*", "*", "*", "*", "*", label, "*"])


def uc_h(member: str, centroid: str) -> str:
    return "\t".join(["H", "0", "100", "99.0", "+", "0", "0", "=", member, centroid])


class HcPlaceholderTests(unittest.TestCase):
    def tearDown(self):
        cli.console.configure_color("never")

    def test_cli_can_force_colored_help(self):
        stdout = io.StringIO()

        with redirect_stdout(stdout):
            with self.assertRaises(SystemExit):
                cli.parse_args(["--color", "always", "--help"])

        self.assertIn("\033[", stdout.getvalue())
        self.assertIn("hc_placeholder", stdout.getvalue())

    def test_cli_defaults_are_explicit_for_package_workflow(self):
        args = cli.parse_args(["-i", "input.fa", "--output-prefix", "OUT"])

        self.assertEqual(args.outdir, "hc_cluster")
        self.assertEqual(args.output_prefix, "OUT")
        self.assertEqual(args.placeholder_prefix, "hifimeta")
        self.assertEqual(args.vsearch_threads, 24)

    def test_cli_requires_output_prefix(self):
        stderr = io.StringIO()

        with redirect_stderr(stderr):
            with self.assertRaises(SystemExit):
                cli.parse_args(["-i", "input.fa"])

        self.assertIn("--output-prefix", stderr.getvalue())

    def test_cli_suggests_misspelled_input_option(self):
        stderr = io.StringIO()

        with redirect_stderr(stderr):
            with self.assertRaises(SystemExit):
                cli.parse_args(["--inpt", "input.fa", "--output-prefix", "OUT"])

        self.assertIn("Did you mean `--inpt` -> `--input`?", stderr.getvalue())

    def test_cli_keeps_legacy_threads_alias(self):
        stderr = io.StringIO()

        with redirect_stderr(stderr):
            args = cli.parse_args(["-i", "input.fa", "--output-prefix", "OUT", "--threads", "8"])

        self.assertEqual(args.vsearch_threads, 8)
        self.assertIn("--threads is deprecated", stderr.getvalue())

    def test_clean_seq_id_removes_tax_and_trailing_text(self):
        self.assertEqual(
            hc.clean_seq_id("AY846379.1.1791;tax=k:Eukaryota,p:X extra description"),
            "AY846379.1.1791",
        )

    def test_clean_seq_id_preserves_non_tax_semicolon_fields(self):
        self.assertEqual(
            hc.clean_seq_id("seq1;size=42;tax=d:Archaea,p:X\tmore description"),
            "seq1;size=42",
        )

    def test_read_fasta_records_drops_header_descriptions(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_fasta = Path(tmpdir) / "input.fa"
            input_fasta.write_text(
                ">seq1;size=42;tax=d:Archaea,p:X first description\n"
                "ACGT\n"
                ">seq2\tsecond description\n"
                "ACGA\n",
                encoding="utf-8",
            )

            records = hc.read_fasta_records(input_fasta)

        self.assertEqual(records[0]["original_id"], "seq1;size=42;tax=d:Archaea,p:X")
        self.assertEqual(records[0]["seq_id"], "seq1;size=42")
        self.assertEqual(records[1]["original_id"], "seq2")
        self.assertEqual(records[1]["seq_id"], "seq2")

    def test_parse_uc_maps_seeds_and_hits(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            uc_file = Path(tmpdir) / "x.uc"
            uc_file.write_text(
                "\n".join([
                    uc_s("seqA"),
                    uc_h("seqB", "seqA"),
                    "",
                ]),
                encoding="utf-8",
            )

            self.assertEqual(
                hc.parse_uc(uc_file),
                {
                    "seqA": "seqA",
                    "seqB": "seqA",
                },
            )

    def test_build_placeholder_taxonomy_traces_all_ranks(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            input_fasta = tmp / "input.fa"
            input_fasta.write_text(
                ">seqA;tax=d:Old,p:Old\n"
                "ACGTACGT\n"
                ">seqB;tax=d:Old,p:Old\n"
                "ACGTACGA\n",
                encoding="utf-8",
            )

            prefix = "TEST"
            rank_to_rows = {
                "species": [uc_s("seqA;tax=d:Old,p:Old"), uc_h("seqB;tax=d:Old,p:Old", "seqA;tax=d:Old,p:Old")],
                "genus": [uc_s("seqA;tax=d:Old,p:Old")],
                "family": [uc_s("seqA;tax=d:Old,p:Old")],
                "order": [uc_s("seqA;tax=d:Old,p:Old")],
                "class": [uc_s("seqA;tax=d:Old,p:Old")],
                "phylum": [uc_s("seqA;tax=d:Old,p:Old")],
            }

            for rank, identity in zip(hc.RANKS, hc.IDS):
                uc_file = tmp / f"{prefix}.{rank}.id{identity}.uc"
                uc_file.write_text("\n".join(rank_to_rows[rank]) + "\n", encoding="utf-8")

            records, placeholder_maps = hc.build_placeholder_taxonomy(
                input_fasta=input_fasta,
                outdir=tmp,
                prefix=prefix,
                domain="Bacteria",
                placeholder_prefix="hifimeta",
            )

            self.assertEqual(len(records), 2)
            self.assertEqual(records[0]["d_name"], "Bacteria")
            self.assertEqual(records[0]["lineage"].split(",")[0], "d:Bacteria")
            self.assertEqual(records[0]["s_name"], "hifimeta_s000001")
            self.assertEqual(records[1]["s_name"], "hifimeta_s000001")
            self.assertEqual(len(placeholder_maps["species"]), 1)

    def test_validated_fasta_rejects_duplicated_clean_ids(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_fasta = Path(tmpdir) / "input.fa"
            input_fasta.write_text(
                ">seq1;tax=d:Archaea,p:A\n"
                "ACGT\n"
                ">seq1;tax=d:Bacteria,p:B\n"
                "ACGA\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(RuntimeError, "duplicated clean sequence IDs"):
                hc.load_validated_fasta_records(input_fasta)


if __name__ == "__main__":
    unittest.main()
