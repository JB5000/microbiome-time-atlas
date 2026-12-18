"""Direct tests for the synthetic demo series construction."""
from __future__ import annotations

import statistics
import unittest

from microbiome_time_atlas.demo_data import METABOLITES, PATHWAYS, TAXA, generate


class TestDemoGenerate(unittest.TestCase):
    def test_same_seed_is_deterministic(self) -> None:
        times_a, abund_a = generate(seed=3)
        times_b, abund_b = generate(seed=3)
        self.assertEqual(times_a, times_b)
        self.assertEqual(abund_a, abund_b)

    def test_different_seed_changes_noise(self) -> None:
        _, abund_a = generate(seed=3)
        _, abund_b = generate(seed=4)
        self.assertNotEqual(abund_a["TaxonA_riser"], abund_b["TaxonA_riser"])

    def test_rejects_invalid_timepoint_count(self) -> None:
        with self.assertRaises(ValueError):
            generate(n_timepoints=0)

    def test_shapes_and_normalization(self) -> None:
        times, abund = generate(n_timepoints=10)
        self.assertEqual(times, list(range(10)))
        self.assertEqual(set(abund), set(TAXA))
        for idx in range(10):
            total = sum(abund[taxon][idx] for taxon in TAXA)
            self.assertAlmostEqual(total, 1.0, places=9)

    def test_risers_rise_and_fallers_fall_after_disturbance(self) -> None:
        _, abund = generate()
        riser = abund["TaxonA_riser"]
        self.assertGreater(riser[-1], riser[0])
        faller = abund["TaxonC_faller"]
        early = statistics.mean(faller[:12])
        late = statistics.mean(faller[12:])
        self.assertLess(late, early)

    def test_traits_reference_only_known_taxa(self) -> None:
        known = set(TAXA)
        for members in PATHWAYS.values():
            self.assertTrue(members <= known)
        for producers, consumers in METABOLITES.values():
            self.assertTrue(producers <= known)
            self.assertTrue(consumers <= known)


if __name__ == "__main__":
    unittest.main()
