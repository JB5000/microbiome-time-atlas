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


class CliDeterminismTests(unittest.TestCase):
    def _run(self, out_dir: Path, seed: int) -> subprocess.CompletedProcess:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT / "src")
        return subprocess.run(
            [sys.executable, "-m", "microbiome_time_atlas.cli", "--out", str(out_dir), "--seed", str(seed)],
            capture_output=True,
            text=True,
            timeout=120,
            env=env,
        )

    def test_same_seed_reproduces_identical_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "first"
            second = Path(tmp) / "second"
            self.assertEqual(self._run(first, 7).returncode, 0)
            self.assertEqual(self._run(second, 7).returncode, 0)
            for name in ("trajectories.csv", "pathway_summary.csv", "network_edges.csv", "summary.md"):
                self.assertEqual(
                    (first / name).read_bytes(),
                    (second / name).read_bytes(),
                    msg=name,
                )

    def test_different_seed_changes_trajectories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "base"
            other = Path(tmp) / "other"
            self.assertEqual(self._run(base, 7).returncode, 0)
            self.assertEqual(self._run(other, 8).returncode, 0)
            self.assertNotEqual(
                (base / "trajectories.csv").read_bytes(),
                (other / "trajectories.csv").read_bytes(),
            )

    def test_output_contents_and_summary_lines(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            result = self._run(out_dir, 7)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("4 pathways", result.stdout)
            self.assertIn("4 complementarity links", result.stdout)

            with (out_dir / "trajectories.csv").open(newline="", encoding="utf-8") as handle:
                traj_rows = list(csv.reader(handle))
            self.assertEqual(len(traj_rows), 25)  # header + 24 timepoints
            header = traj_rows[0]
            self.assertEqual(header[0], "timepoint")
            self.assertEqual(header[1:], sorted(header[1:]))

            with (out_dir / "pathway_summary.csv").open(newline="", encoding="utf-8") as handle:
                summary_rows = list(csv.DictReader(handle))
            self.assertEqual(
                [r["pathway"] for r in summary_rows],
                sorted(r["pathway"] for r in summary_rows),
            )

            summary_text = (out_dir / "summary.md").read_text(encoding="utf-8")
            # Expected extremes come from the library functions themselves,
            # not from hardcoded pathway names.
            sys.path.insert(0, str(ROOT / "src"))
            from microbiome_time_atlas.atlas import pathway_trajectories
            from microbiome_time_atlas.demo_data import generate

            times, abundances = generate(seed=7)
            trajectories = pathway_trajectories(times, abundances)
            rising = max(trajectories, key=lambda r: r["trend_spearman"])
            falling = min(trajectories, key=lambda r: r["trend_spearman"])
            self.assertIn(f"**{rising['pathway']}**", summary_text)
            self.assertIn(f"**{falling['pathway']}**", summary_text)
            self.assertIn("Association is not interaction", summary_text)



class CliArgTests(unittest.TestCase):
    def _run_cli_module(self, *args: str) -> subprocess.CompletedProcess:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT / "src")
        return subprocess.run(
            [sys.executable, "-m", "microbiome_time_atlas.cli", *args],
            capture_output=True,
            text=True,
            timeout=120,
            env=env,
        )

    def test_cli_help_lists_out_and_seed(self) -> None:
        result = self._run_cli_module("--help")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--out", result.stdout)
        self.assertIn("--seed", result.stdout)

    def test_cli_rejects_non_integer_seed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            result = self._run_cli_module("--out", str(Path(tmp) / "out"), "--seed", "abc")
            self.assertEqual(result.returncode, 2)
            self.assertIn("--seed", result.stderr)


class NetworkCsvTests(unittest.TestCase):
    def test_network_and_complementarity_csvs_match_library(self) -> None:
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

            sys.path.insert(0, str(ROOT / "src"))
            from microbiome_time_atlas.atlas import complementarity, network_edges
            from microbiome_time_atlas.demo_data import generate

            _times, abundances = generate(seed=7)
            edges = network_edges(abundances)

            with (out_dir / "network_edges.csv").open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle)
                self.assertEqual(
                    reader.fieldnames,
                    ["taxon_a", "taxon_b", "clr_correlation", "stability", "reading"],
                )
                csv_edges = list(reader)
            self.assertEqual(len(csv_edges), len(edges))
            self.assertGreaterEqual(len(csv_edges), 1)
            self.assertEqual(csv_edges[0]["taxon_a"], edges[0]["taxon_a"])
            self.assertEqual(csv_edges[0]["taxon_b"], edges[0]["taxon_b"])
            self.assertEqual(float(csv_edges[0]["clr_correlation"]), edges[0]["clr_correlation"])

            with (out_dir / "complementarity.csv").open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle)
                self.assertEqual(
                    reader.fieldnames,
                    ["metabolite", "producer_taxon", "consumer_taxon", "reading"],
                )
                links = list(reader)
            self.assertEqual(len(links), len(complementarity()))


class CliNestedOutTests(unittest.TestCase):
    def test_cli_creates_nested_output_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "a" / "b" / "c"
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
            self.assertTrue((out_dir / "summary.md").is_file())

    def test_summary_reports_mean_volatility_from_library(self) -> None:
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
            sys.path.insert(0, str(ROOT / "src"))
            import statistics

            from microbiome_time_atlas.atlas import pathway_trajectories
            from microbiome_time_atlas.demo_data import generate

            times, abundances = generate(seed=7)
            mean_cv = statistics.mean(r["volatility_cv"] for r in pathway_trajectories(times, abundances))
            summary_text = (out_dir / "summary.md").read_text(encoding="utf-8")
            self.assertIn(f"Mean pathway volatility (CV): **{mean_cv:.2f}**", summary_text)


class StrongestAssociationLineTests(unittest.TestCase):
    def test_summary_line_matches_the_strongest_library_edge(self) -> None:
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
            sys.path.insert(0, str(ROOT / "src"))
            from microbiome_time_atlas.atlas import network_edges
            from microbiome_time_atlas.demo_data import generate

            _times, abundances = generate(seed=7)
            strongest = network_edges(abundances)[0]
            summary_text = (out_dir / "summary.md").read_text(encoding="utf-8")
            self.assertIn(
                f"Strongest stable association: {strongest['taxon_a']} with "
                f"{strongest['taxon_b']} ({strongest['reading']}, "
                f"r={strongest['clr_correlation']:+.2f}, stability "
                f"{strongest['stability']:.2f})",
                summary_text,
            )


if __name__ == "__main__":
    unittest.main()
