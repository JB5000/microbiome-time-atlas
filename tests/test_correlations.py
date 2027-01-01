import unittest

from microbiome_time_atlas.atlas import _clr, _ranks, network_edges, pathway_trajectories, pearson, spearman
from microbiome_time_atlas.demo_data import TAXA, generate


class RanksAndCorrelationsTests(unittest.TestCase):
    def test_ranks_distinct_and_ties_averaged(self) -> None:
        self.assertEqual(_ranks([30.0, 10.0, 20.0]), [3.0, 1.0, 2.0])
        self.assertEqual(_ranks([10.0, 10.0, 5.0]), [2.5, 2.5, 1.0])

    def test_spearman_perfect_and_degenerate_cases(self) -> None:
        self.assertAlmostEqual(spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(spearman([1, 2, 3, 4], [40, 30, 20, 10]), -1.0)
        self.assertEqual(spearman([1, 2], [1, 2]), 0.0)
        self.assertEqual(spearman([1, 2, 3], [1, 2]), 0.0)
        self.assertEqual(spearman([7, 7, 7, 7], [1, 2, 3, 4]), 0.0)

    def test_pearson_perfect_and_constant(self) -> None:
        self.assertAlmostEqual(pearson([1, 2, 3, 4], [2, 4, 6, 8]), 1.0)
        self.assertAlmostEqual(pearson([1, 2, 3, 4], [8, 6, 4, 2]), -1.0)
        self.assertEqual(pearson([5, 5, 5], [1, 2, 3]), 0.0)


class ClrTests(unittest.TestCase):
    def test_clr_sums_to_zero_per_timepoint(self) -> None:
        out = _clr({"a": [1.0, 4.0], "b": [2.0, 2.0], "c": [4.0, 1.0]})
        for i in range(2):
            self.assertAlmostEqual(sum(out[t][i] for t in out), 0.0, places=9)

    def test_clr_single_taxon_is_zero(self) -> None:
        self.assertEqual(_clr({"only": [3.0, 9.0]}), {"only": [0.0, 0.0]})

    def test_network_edges_empty_for_constant_series(self) -> None:
        abundances = {"a": [1.0] * 6, "b": [2.0] * 6, "c": [3.0] * 6}
        self.assertEqual(network_edges(abundances), [])


class DemoDataTests(unittest.TestCase):
    def test_generate_is_deterministic_and_shaped(self) -> None:
        times_a, abundances_a = generate(24, 7)
        times_b, abundances_b = generate(24, 7)

        self.assertEqual(times_a, list(range(24)))
        self.assertEqual(times_a, times_b)
        self.assertEqual(abundances_a, abundances_b)
        self.assertEqual(sorted(abundances_a), sorted(TAXA))
        for series in abundances_a.values():
            self.assertEqual(len(series), 24)
            self.assertTrue(all(v > 0 for v in series))

    def test_generate_rejects_nonpositive_timepoints(self) -> None:
        with self.assertRaises(ValueError):
            generate(0, 7)
        with self.assertRaises(ValueError):
            generate(-3, 7)

    def test_generate_single_timepoint_shape(self) -> None:
        times, abundances = generate(1, 7)
        self.assertEqual(times, [0])
        self.assertTrue(all(len(series) == 1 for series in abundances.values()))

    def test_generate_changes_with_seed(self) -> None:
        _times, abundances_a = generate(24, 7)
        _times, abundances_b = generate(24, 8)
        self.assertNotEqual(abundances_a["TaxonA_riser"], abundances_b["TaxonA_riser"])


class PathwayTrajectoryEdgeTests(unittest.TestCase):
    def test_all_zero_abundances_give_zero_trend_and_volatility(self) -> None:
        rows = pathway_trajectories([0, 1, 2], {taxon: [0.0, 0.0, 0.0] for taxon in TAXA})
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertEqual(row["trend_spearman"], 0.0)
            self.assertEqual(row["volatility_cv"], 0.0)
            self.assertEqual(row["mean_relative_activity"], 0.0)

    def test_missing_taxa_are_skipped_not_fatal(self) -> None:
        rows = pathway_trajectories([0, 1, 2, 3], {"TaxonA_riser": [0.1, 0.2, 0.3, 0.4]})
        by_pathway = {row["pathway"]: row for row in rows}
        self.assertAlmostEqual(by_pathway["short_chain_fatty_acid"]["mean_relative_activity"], 0.25)
        self.assertEqual(by_pathway["vitamin_production"]["mean_relative_activity"], 0.0)


class GenerateDefaultsTests(unittest.TestCase):
    def test_defaults_match_explicit_24_and_seed_7(self) -> None:
        self.assertEqual(generate(), generate(24, 7))

    def test_prefix_is_independent_of_total_length(self) -> None:
        _t3, short = generate(3, 7)
        _t24, long = generate(24, 7)
        for taxon in TAXA:
            self.assertEqual(short[taxon], long[taxon][:3])


class GenerateSeedAndFloatTimesTests(unittest.TestCase):
    def test_negative_seed_is_still_deterministic(self) -> None:
        self.assertEqual(generate(3, -1), generate(3, -1))

    def test_float_timepoints_drive_the_trend(self) -> None:
        rows = {r["pathway"]: r for r in pathway_trajectories([0.0, 0.5, 1.0], {"TaxonA_riser": [0.1, 0.2, 0.3]})}
        self.assertEqual(rows["short_chain_fatty_acid"]["trend_spearman"], 1.0)


class GenerateSeedZeroTests(unittest.TestCase):
    def test_seed_zero_is_deterministic_and_differs_from_default(self) -> None:
        self.assertEqual(generate(3, 0), generate(3, 0))
        self.assertNotEqual(generate(3, 0)[1], generate(3, 7)[1])

    def test_trend_ranks_the_timepoint_values(self) -> None:
        rows = {r["pathway"]: r for r in pathway_trajectories([2, 0, 1], {"TaxonA_riser": [0.1, 0.2, 0.3]})}
        self.assertEqual(rows["short_chain_fatty_acid"]["trend_spearman"], -0.5)


class SingleTaxonTests(unittest.TestCase):
    def test_one_taxon_has_no_edges(self) -> None:
        self.assertEqual(network_edges({"TaxonA": [0.1, 0.2, 0.3]}), [])

    def test_complementarity_rows_never_link_a_taxon_to_itself(self) -> None:
        from microbiome_time_atlas.atlas import complementarity

        rows = complementarity()
        self.assertTrue(rows)
        self.assertTrue(all(r["producer_taxon"] != r["consumer_taxon"] for r in rows))


if __name__ == "__main__":
    unittest.main()
