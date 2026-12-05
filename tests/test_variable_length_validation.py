import csv
import importlib.util
import io
import re
import sys
import unittest
from pathlib import Path

from anvaya.exact_string_graph import assemble_damage_aware_unitigs, assemble_exact_unitigs
from anvaya.damage_placements import (
    candidate_damage_placements, topology_consistent_placements,
)
from anvaya.graph_evidence import (
    call_graph_conflicts, graph_base_evidence, select_linear_paths,
    write_damage_graph, write_exact_graph,
)
from anvaya.raw_consensus import DamageProfile
from anvaya.sequences import reverse_complement


root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "experiments"))
path = root / "experiments/variable_length_validation.py"
spec = importlib.util.spec_from_file_location("variable_length_validation_test", path)
validation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validation)


class VariableLengthValidationTests(unittest.TestCase):
    def test_default_plan_is_development(self):
        self.assertEqual(
            validation.resolve_seed_plan(),
            (validation.DEVELOPMENT_SEEDS, "development"),
        )

    def test_legacy_held_out_seeds_are_consumed_diagnosis(self):
        self.assertEqual(
            validation.resolve_seed_plan(held_out=True),
            (validation.HELD_OUT_SEEDS, "consumed_validation_diagnosis"),
        )

    def test_consumed_seed_cannot_be_claimed_as_fresh_validation(self):
        for seed in (96012, 197101, 197102, 197103, 197104, 20261401, 20261402):
            with self.subTest(seed=seed), self.assertRaisesRegex(
                ValueError, "consumed validation seeds"
            ):
                validation.resolve_seed_plan([seed], seed_role="validation")

    def test_fresh_validation_requires_explicit_seeds(self):
        with self.assertRaisesRegex(ValueError, "requires explicit"):
            validation.resolve_seed_plan(seed_role="validation")

    def test_fresh_validation_requires_preregistered_seeds(self):
        with self.assertRaisesRegex(ValueError, "not preregistered"):
            validation.resolve_seed_plan([97001], seed_role="validation")

    def test_error_only_role_is_explicit(self):
        self.assertEqual(
            validation.resolve_seed_plan(
                [97001], error_only=True, seed_role="development"
            ),
            ((97001,), "development_error_only"),
        )

    def test_fixture_can_return_private_damage_and_error_truth(self):
        references, reads, origins, events, errors = validation.fixture(
            96012, "strains", .25, .002, include_events=True,
        )
        self.assertEqual(len(reads), len(origins))
        self.assertGreater(len(events), 0)
        self.assertGreater(len(errors), 0)
        for read_index, position, latent, observed in events:
            self.assertEqual(reads[read_index].sequence[position], observed)
            self.assertEqual(reads[read_index].qualities[position], 35)
            self.assertIn((latent, observed), (("C", "T"), ("G", "A")))
        self.assertEqual(len(references), 2)

    def test_fixture_coverage_controls_read_count(self):
        low = validation.fixture(199001, "unique", .25, .002, coverage=5)
        high = validation.fixture(199001, "unique", .25, .002, coverage=20)
        self.assertEqual(len(high[1]), 4 * len(low[1]))
        with self.assertRaisesRegex(ValueError, "positive"):
            validation.fixture(199001, "unique", .25, .002, coverage=0)

    def test_lost_strain_interval_remains_ambiguous_graph_evidence(self):
        references, reads, origins = validation.fixture(
            199001, "strains", .25, .002, coverage=2,
        )
        covering = [
            index for index, (reference, start, stop, _) in enumerate(origins)
            if reference == 1 and start <= 2069 < stop
        ]
        self.assertEqual(covering, [33])  # 0-based reference coordinate
        start, stop = origins[33][1:3]
        self.assertEqual((start, stop), (2069, 2120))
        self.assertEqual(references[0][start:stop], references[1][start:stop])
        self.assertEqual(
            reverse_complement(reads[33].sequence), references[1][start:stop]
        )
        graph = assemble_exact_unitigs(reads)
        graph_evidence = graph_base_evidence(graph, reads)
        self.assertIn(33, graph_evidence["unresolved_raw_indices"])
        selected = select_linear_paths(graph, reads)
        placements = [
            item for item in graph.evidence_placements if item.raw_index == 33
        ]
        self.assertEqual(len(placements), 2)
        affected_nodes = {placement.topology_node for placement in placements}
        affected_paths = {
            index for index, unitig in enumerate(graph.unitigs)
            if any(node in affected_nodes for node, _, _ in unitig.layout)
        }
        self.assertTrue(affected_paths)
        self.assertTrue(affected_paths.isdisjoint(selected["eligible_unitig_indices"]))

        gfa, provenance = io.StringIO(), io.StringIO()
        write_exact_graph(
            graph, reads, gfa, provenance, selected["eligible_unitig_indices"]
        )
        rows = list(csv.DictReader(io.StringIO(provenance.getvalue()), delimiter="\t"))
        self.assertEqual(sum(row["raw_index"] == "33" for row in rows), 2)
        self.assertEqual(selected["graph_placed_reads"], len(reads))

    def test_clean_20x_long_unitig_remains_a_supported_linear_path(self):
        _, reads, _ = validation.fixture(
            199001, "unique", 0.0, 0.0, coverage=20,
        )
        graph = assemble_exact_unitigs(reads)
        selected = select_linear_paths(graph, reads)
        longest = max(range(len(graph.unitigs)), key=lambda index: len(graph.unitigs[index].sequence))
        self.assertEqual(len(graph.unitigs[longest].sequence), 2398)
        self.assertIn(longest, selected["eligible_unitig_indices"])
        self.assertEqual(selected["graph_placed_reads"], len(reads))

    def test_damage_edges_keep_conflicting_raw_graph_bases_distinct(self):
        _, reads, _ = validation.fixture(
            199001, "strains", .25, .002, coverage=2,
        )
        rates = tuple(.25 * .65 ** position for position in range(5))
        profile = DamageProfile(rates, rates)
        graph, _ = assemble_damage_aware_unitigs(reads, profile)
        candidates = candidate_damage_placements(reads, graph.topology_sequences, profile)
        self.assertEqual(len(candidates), 3)
        self.assertEqual(topology_consistent_placements(graph, reads, candidates), ())
        evidence = graph_base_evidence(graph, reads)
        self.assertEqual(
            evidence["represented_read_bases"], sum(len(read.sequence) for read in reads)
        )
        self.assertGreater(evidence["correction_conflict_positions"], 0)
        self.assertIn(33, evidence["unresolved_raw_indices"])
        self.assertEqual(evidence["unresolved_read_base_counts"][33], 1)
        calls = call_graph_conflicts(graph, reads, profile)
        self.assertEqual(len(calls), evidence["correction_conflict_positions"])
        self.assertTrue(all(call["called_base"] in "ACGTN" for call in calls))
        gfa, placements, conflicts = io.StringIO(), io.StringIO(), io.StringIO()
        write_damage_graph(graph, reads, profile, gfa, placements, conflicts)
        self.assertNotIn("\nP\t", gfa.getvalue())
        segments = {
            fields[1]: fields[2]
            for line in gfa.getvalue().splitlines()
            if (fields := line.split("\t"))[0] == "S"
        }
        for line in gfa.getvalue().splitlines():
            fields = line.split("\t")
            if fields[0] != "L":
                continue
            source = segments[fields[1]]
            target = segments[fields[3]]
            if fields[2] == "-":
                source = reverse_complement(source)
            if fields[4] == "-":
                target = reverse_complement(target)
            operations = re.findall(r"(\d+)([=XM])", fields[5])
            overlap = sum(int(length) for length, _ in operations)
            self.assertEqual("".join(f"{length}{op}" for length, op in operations), fields[5])
            for source_base, target_base, operation in zip(
                source[-overlap:], target[:overlap],
                "".join(op * int(length) for length, op in operations),
            ):
                self.assertEqual(source_base == target_base, operation != "X")
        self.assertEqual(
            len(list(csv.DictReader(io.StringIO(conflicts.getvalue()), delimiter="\t"))),
            len(calls),
        )
        self.assertEqual(
            {int(row["raw_index"]) for row in csv.DictReader(
                io.StringIO(placements.getvalue()), delimiter="\t"
            )},
            set(range(len(reads))),
        )

    def test_case_identities_are_deterministic_and_content_sensitive(self):
        first = validation.evaluate(199001, *validation.SCENARIOS[0], coverage=2)
        second = validation.evaluate(199001, *validation.SCENARIOS[0], coverage=2)
        for field in (
            "input_sha256", "reference_sha256", "truth_sha256",
            "damage_profile_sha256",
        ):
            self.assertEqual(first[field], second[field])
            self.assertEqual(len(first[field]), 64)
        changed = validation.evaluate(199002, *validation.SCENARIOS[0], coverage=2)
        self.assertNotEqual(first["input_sha256"], changed["input_sha256"])
        self.assertNotEqual(first["reference_sha256"], changed["reference_sha256"])

    def test_manifest_declares_complete_matrix_and_source_identity(self):
        manifest = validation.experiment_manifest(
            (1, 2), "development", validation.SCENARIOS[:2], (2.0, 20.0),
        )
        self.assertEqual(manifest["schema_version"], 2)
        self.assertEqual(len(manifest["expected_cases"]), 8)
        self.assertEqual(manifest["modes"], ["exact", "damage_aware"])
        self.assertEqual(manifest["stages"], ["layout", "consensus"])
        self.assertEqual(len(manifest["generator_sha256"]), 64)
        self.assertEqual(len(manifest["evaluator_sha256"]), 64)
        self.assertEqual(manifest["generator_path"], "experiments/variable_length_validation.py")
        self.assertEqual(manifest["evaluator_path"], "experiments/controlled_assembly.py")

if __name__ == "__main__":
    unittest.main()
