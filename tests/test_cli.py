import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class CliTests(unittest.TestCase):
    def test_cli_writes_all_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            env = dict(os.environ)
            env["PYTHONPATH"] = str(ROOT / "src")
            result = subprocess.run(
                [sys.executable, "-m", "microbiome_time_atlas.cli", "--out", str(out_dir), "--seed", "7"],
                capture_output=True,
                text=True,
                timeout=120,
                env=env,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("wrote outputs to", result.stdout)
            for name in (
                "trajectories.csv",
                "pathway_summary.csv",
                "network_edges.csv",
                "complementarity.csv",
                "summary.md",
            ):
                self.assertTrue((out_dir / name).is_file(), name)

            with (out_dir / "pathway_summary.csv").open(newline="", encoding="utf-8") as handle:
                summary_rows = list(csv.DictReader(handle))
            self.assertEqual(len(summary_rows), 4)

            summary_text = (out_dir / "summary.md").read_text(encoding="utf-8")
            self.assertIn("Strongest rising pathway", summary_text)
            self.assertIn("Nothing here is a biological claim", summary_text)


if __name__ == "__main__":
    unittest.main()
