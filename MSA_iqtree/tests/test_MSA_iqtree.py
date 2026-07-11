from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from iqtree_cry import run_mafft


class TestRunMafft(unittest.TestCase):
    def test_writes_aligned_sequences(self) -> None:
        with TemporaryDirectory() as temporary_directory:
            tmp_path = Path(temporary_directory)
            input_fasta = tmp_path / "sequences.fasta"
            output_fasta = tmp_path / "sequences_aligned.fasta"
            input_fasta.write_text(">seq1\nACGT\n>seq2\nAGT\n", encoding="utf-8")

            aligned_fasta = ">seq1\nACGT\n>seq2\nA-GT\n"

            def fake_mafft(command, stdout, check):
                self.assertEqual(
                    command,
                    ["mafft", "--auto", "--quiet", "--preservecase", str(input_fasta)],
                )
                self.assertTrue(check)
                stdout.write(aligned_fasta)

            with patch("iqtree_cry.subprocess.run", side_effect=fake_mafft):
                run_mafft(Path("mafft"), input_fasta, output_fasta)

            self.assertEqual(output_fasta.read_text(encoding="utf-8"), aligned_fasta)


if __name__ == "__main__":
    unittest.main()
