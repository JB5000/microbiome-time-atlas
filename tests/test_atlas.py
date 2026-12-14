import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from microbiome_time_atlas.atlas import complementarity, network_edges, pathway_trajectories
from microbiome_time_atlas.demo_data import generate


class AtlasTests(unittest.TestCase):
    def setUp(self):
        self.times, self.abundances = generate()

    def test_rising_pathway_has_positive_trend(self):
        rows = {r["pathway"]: r for r in pathway_trajectories(self.times, self.abundances)}
        self.assertGreater(rows["short_chain_fatty_acid"]["trend_spearman"], 0.7)

    def test_falling_pathway_has_negative_trend(self):
        rows = {r["pathway"]: r for r in pathway_trajectories(self.times, self.abundances)}
        self.assertLess(rows["sulfur_cycling"]["trend_spearman"], -0.5)

    def test_network_edges_carry_stability(self):
        edges = network_edges(self.abundances)
        self.assertTrue(edges)
        for edge in edges:
            self.assertGreaterEqual(edge["stability"], 0.8)
            self.assertIn("association", edge["reading"])

    def test_complementarity_links_producer_to_consumer(self):
        links = complementarity()
        self.assertTrue(any(l["producer_taxon"] == "TaxonA_riser" for l in links))
        self.assertTrue(all(l["producer_taxon"] != l["consumer_taxon"] for l in links))


if __name__ == "__main__":
    unittest.main()
