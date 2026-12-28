"""Edge-case tests for atlas correlation and CLR helpers."""
from __future__ import annotations

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from microbiome_time_atlas.atlas import (  # noqa: E402
    _clr,
    _ranks,
    complementarity,
    network_edges,
    pathway_trajectories,
    pearson,
    spearman,
)
from microbiome_time_atlas.demo_data import PATHWAYS, generate  # noqa: E402


class RanksTests(unittest.TestCase):
    def test_ties_get_average_ranks(self) -> None:
        self.assertEqual(_ranks([10.0, 10.0, 20.0]), [1.5, 1.5, 3.0])

    def test_distinct_values(self) -> None:
        self.assertEqual(_ranks([3.0, 1.0, 2.0]), [3.0, 1.0, 2.0])

    def test_empty(self) -> None:
        self.assertEqual(_ranks([]), [])


class SpearmanTests(unittest.TestCase):
    def test_too_short_and_mismatched_return_zero(self) -> None:
        self.assertEqual(spearman([1.0, 2.0], [1.0, 2.0]), 0.0)
        self.assertEqual(spearman([1.0, 2.0, 3.0], [1.0, 2.0]), 0.0)

    def test_constant_series_returns_zero(self) -> None:
        self.assertEqual(spearman([5.0, 5.0, 5.0], [1.0, 2.0, 3.0]), 0.0)

    def test_perfect_negative(self) -> None:
        self.assertAlmostEqual(spearman([1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0]), -1.0)

    def test_ties_average_rank_value(self) -> None:
        # ranks x=[1.5,1.5,3,4], y=[1,2.5,2.5,4] -> 3.75/4.5
        self.assertAlmostEqual(
            spearman([1.0, 1.0, 2.0, 3.0], [1.0, 2.0, 2.0, 3.0]), 3.75 / 4.5, places=6
        )


class PearsonTests(unittest.TestCase):
    def test_guards_return_zero(self) -> None:
        self.assertEqual(pearson([1.0, 2.0], [1.0, 2.0]), 0.0)
        self.assertEqual(pearson([1.0, 2.0, 3.0], [1.0]), 0.0)
        self.assertEqual(pearson([7.0, 7.0, 7.0], [1.0, 2.0, 3.0]), 0.0)

    def test_perfect_positive_and_known_value(self) -> None:
        self.assertAlmostEqual(pearson([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]), 1.0)
        self.assertAlmostEqual(pearson([1.0, 2.0, 3.0], [1.0, 3.0, 2.0]), 0.5)


class ClrTests(unittest.TestCase):
    def test_zero_members_floored_and_centred(self) -> None:
        out = _clr({"A": [0.0, 0.5], "B": [0.5, 0.5]})
        for series in out.values():
            for value in series:
                self.assertTrue(math.isfinite(value))
        for i in range(2):
            self.assertAlmostEqual(out["A"][i] + out["B"][i], 0.0, places=9)

    def test_single_taxon_is_all_zero(self) -> None:
        self.assertEqual(_clr({"A": [0.1, 0.9]}), {"A": [0.0, 0.0]})


class PathwayEdgeTests(unittest.TestCase):
    def test_missing_taxa_are_skipped_in_sums(self) -> None:
        times = [0, 1, 2]
        abundances = {"TaxonA_riser": [0.1, 0.2, 0.3]}
        rows = {r["pathway"]: r for r in pathway_trajectories(times, abundances)}
        # short_chain_fatty_acid = TaxonA_riser + TaxonG_stable; G absent.
        self.assertEqual(rows["short_chain_fatty_acid"]["series"], [0.1, 0.2, 0.3])

    def test_empty_abundances_give_zero_activity(self) -> None:
        rows = pathway_trajectories([0, 1, 2], {})
        self.assertEqual(len(rows), len(PATHWAYS))
        for row in rows:
            self.assertEqual(row["mean_relative_activity"], 0.0)
            self.assertEqual(row["volatility_cv"], 0.0)
            self.assertEqual(row["trend_spearman"], 0.0)


class NetworkEdgeEdgeTests(unittest.TestCase):
    def test_impossible_threshold_gives_no_edges(self) -> None:
        abundances = {"A": [0.1, 0.2, 0.3, 0.4], "B": [0.4, 0.3, 0.2, 0.1]}
        self.assertEqual(network_edges(abundances, n_boot=5, min_correlation=1.1), [])

    def test_constant_taxa_give_no_edges(self) -> None:
        abundances = {"A": [0.5] * 6, "B": [0.5] * 6}
        self.assertEqual(network_edges(abundances, n_boot=5), [])

    def test_single_taxon_gives_no_edges(self) -> None:
        self.assertEqual(network_edges({"A": [0.1, 0.5, 0.9]}, n_boot=5), [])

    def test_same_seed_is_deterministic(self) -> None:
        abundances = {
            "A": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            "B": [0.6, 0.5, 0.4, 0.3, 0.2, 0.1],
            "C": [0.3, 0.3, 0.4, 0.4, 0.3, 0.3],
        }
        first = network_edges(abundances, n_boot=10, seed=3)
        second = network_edges(abundances, n_boot=10, seed=3)
        self.assertEqual(first, second)


class ComplementarityEdgeTests(unittest.TestCase):
    def test_expected_link_count_from_synthetic_traits(self) -> None:
        links = complementarity()
        self.assertEqual(len(links), 4)
        by_metabolite = {m: sum(1 for link in links if link["metabolite"] == m) for m in ("metabolite_X", "metabolite_Y", "metabolite_Z")}
        self.assertEqual(by_metabolite, {"metabolite_X": 2, "metabolite_Y": 1, "metabolite_Z": 1})


class NegativeAssociationTests(unittest.TestCase):
    def test_two_taxa_perfectly_anticorrelated_give_negative_edge(self) -> None:
        abundances = {
            "A": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            "B": [0.6, 0.5, 0.4, 0.3, 0.2, 0.1],
        }
        edges = network_edges(abundances, n_boot=20, seed=5)
        self.assertEqual(len(edges), 1)
        self.assertEqual(edges[0]["clr_correlation"], -1.0)
        self.assertEqual(edges[0]["reading"], "negative association")
        self.assertEqual(edges[0]["stability"], 1.0)

    def test_correlation_exactly_at_threshold_is_kept(self) -> None:
        abundances = {
            "A": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            "B": [0.6, 0.5, 0.4, 0.3, 0.2, 0.1],
        }
        edges = network_edges(abundances, n_boot=20, seed=5, min_correlation=1.0)
        self.assertEqual(len(edges), 1)


class ShortSeriesPathwayTests(unittest.TestCase):
    def test_single_timepoint_has_no_trend_or_volatility(self) -> None:
        rows = {r["pathway"]: r for r in pathway_trajectories([0], {"TaxonA_riser": [0.5]})}
        row = rows["short_chain_fatty_acid"]
        self.assertEqual(row["series"], [0.5])
        self.assertEqual(row["mean_relative_activity"], 0.5)
        self.assertEqual(row["trend_spearman"], 0.0)
        self.assertEqual(row["volatility_cv"], 0.0)

    def test_two_timepoints_volatility_without_trend(self) -> None:
        rows = {r["pathway"]: r for r in pathway_trajectories([0, 1], {"TaxonA_riser": [0.2, 0.4]})}
        row = rows["short_chain_fatty_acid"]
        self.assertEqual(row["series"], [0.2, 0.4])
        self.assertEqual(row["mean_relative_activity"], 0.3)
        self.assertEqual(row["trend_spearman"], 0.0)
        self.assertEqual(row["volatility_cv"], 0.333)


class NetworkOrderingTests(unittest.TestCase):
    def test_edges_sorted_by_descending_absolute_correlation(self) -> None:
        _times, abundances = generate(24, 7)
        edges = network_edges(abundances, n_boot=20, seed=11)
        self.assertGreaterEqual(len(edges), 2)
        magnitudes = [abs(e["clr_correlation"]) for e in edges]
        self.assertEqual(magnitudes, sorted(magnitudes, reverse=True))
        for edge in edges:
            self.assertIn(edge["reading"], ("positive association", "negative association"))


class NetworkThresholdEdgeTests(unittest.TestCase):
    def test_zero_threshold_still_rejects_uncorrelated_constants(self) -> None:
        abundances = {"A": [0.5] * 6, "B": [0.5] * 6}
        self.assertEqual(network_edges(abundances, n_boot=5, min_correlation=0.0), [])

    def test_single_bootstrap_keeps_perfect_pair_at_full_stability(self) -> None:
        abundances = {"A": [0.1, 0.2, 0.3, 0.4], "B": [0.4, 0.3, 0.2, 0.1]}
        edges = network_edges(abundances, n_boot=1, seed=42)
        self.assertEqual(len(edges), 1)
        self.assertEqual(edges[0]["stability"], 1.0)
        self.assertEqual(edges[0]["clr_correlation"], -1.0)


class RoundingAndSinglePointTests(unittest.TestCase):
    def test_pathway_series_and_mean_are_rounded_to_four_places(self) -> None:
        abundances = {
            "TaxonA_riser": [0.11115, 0.22225, 0.33335],
            "TaxonG_stable": [0.1, 0.1, 0.1],
        }
        rows = {r["pathway"]: r for r in pathway_trajectories([0, 1, 2], abundances)}
        row = rows["short_chain_fatty_acid"]
        self.assertEqual(row["series"], [0.2112, 0.3223, 0.4334])
        self.assertEqual(row["mean_relative_activity"], 0.3223)

    def test_clr_with_single_timepoint_centres_the_pair(self) -> None:
        out = _clr({"A": [0.2], "B": [0.8]})
        self.assertAlmostEqual(out["A"][0], -math.log(2))
        self.assertAlmostEqual(out["B"][0], math.log(2))


class BoundaryInvariantTests(unittest.TestCase):
    def test_all_equal_values_share_the_middle_rank(self) -> None:
        self.assertEqual(_ranks([5.0, 5.0, 5.0]), [2.0, 2.0, 2.0])

    def test_spearman_at_minimum_length_three(self) -> None:
        self.assertAlmostEqual(spearman([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]), 1.0)
        self.assertAlmostEqual(spearman([1.0, 2.0, 3.0], [3.0, 2.0, 1.0]), -1.0)

    def test_complementarity_links_never_link_a_taxon_to_itself(self) -> None:
        links = complementarity()
        self.assertTrue(links)
        for link in links:
            self.assertNotEqual(link["producer_taxon"], link["consumer_taxon"])
            self.assertEqual(link["reading"], "predicted cross-feeding link (synthetic traits)")


class PathwayShapeTests(unittest.TestCase):
    def test_rows_are_sorted_by_pathway(self) -> None:
        rows = pathway_trajectories([0, 1, 2], {"TaxonA_riser": [0.1, 0.2, 0.3]})
        names = [r["pathway"] for r in rows]
        self.assertEqual(names, sorted(names))

    def test_every_series_matches_the_number_of_timepoints(self) -> None:
        rows = pathway_trajectories([0, 1, 2, 3, 4], {"TaxonA_riser": [0.1] * 5})
        for row in rows:
            self.assertEqual(len(row["series"]), 5)


class DemoEdgeReadingTests(unittest.TestCase):
    def test_demo_network_has_a_stable_positive_association(self) -> None:
        _times, abundances = generate(seed=7)
        edges = network_edges(abundances)
        self.assertTrue(edges)
        self.assertTrue(all(e["stability"] >= 0.8 for e in edges))
        self.assertTrue(any(e["reading"] == "positive association" for e in edges))


class AbsentMemberTests(unittest.TestCase):
    def test_absent_pathway_members_contribute_zero(self) -> None:
        rows = {r["pathway"]: r for r in pathway_trajectories([0, 1, 2], {"TaxonG_stable": [0.1, 0.2, 0.3]})}
        self.assertEqual(rows["short_chain_fatty_acid"]["series"], [0.1, 0.2, 0.3])

    def test_no_known_taxa_gives_zero_series_everywhere(self) -> None:
        rows = pathway_trajectories([0, 1], {"Unknown_taxon": [0.5, 0.5]})
        for row in rows:
            self.assertEqual(row["series"], [0.0, 0.0])
            self.assertEqual(row["mean_relative_activity"], 0.0)


if __name__ == "__main__":
    unittest.main()
