import tempfile
import unittest
from pathlib import Path

import hc_place_holder as hc


def uc_s(label: str) -> str:
    return "\t".join(["S", "0", "100", "*", "*", "*", "*", "*", label, "*"])


def uc_h(member: str, centroid: str) -> str:
    return "\t".join(["H", "0", "100", "99.0", "+", "0", "0", "=", member, centroid])


class HcPlaceholderTests(unittest.TestCase):
    def test_clean_seq_id_removes_tax_and_trailing_text(self):
        self.assertEqual(
            hc.clean_seq_id("AY846379.1.1791;tax=k:Eukaryota,p:X extra"),
            "AY846379.1.1791",
        )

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
            )

            self.assertEqual(len(records), 2)
            self.assertEqual(records[0]["d_name"], "Bacteria")
            self.assertEqual(records[0]["lineage"].split(",")[0], "d:Bacteria")
            self.assertEqual(records[0]["s_name"], "TEST_s000001")
            self.assertEqual(records[1]["s_name"], "TEST_s000001")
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
