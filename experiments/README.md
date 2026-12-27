# Experiments

The active assembly implementation is overlap-only. Generated data, reports
and assemblies belong in ignored `results/` or `generated/` directories.

| Entry point | Purpose |
|---|---|
| `overlap_regression.py` | Deterministic five-seed/six-scenario CLI regression with before/after FASTA hash comparison |
| `overlap_regression.json` | Versioned fixture data and recovery configuration |
| `m1_region.py`, `m1_benchmark.json` | Pinned M1 reference and 1 Mb region (0-based, half-open) with its SHA256 and rRNA operon positions; extracts the region from a local NC_000964.3 FASTA |
| `m1_reads.py`, `m1_reads.json` | M1 read matrix (3 seeds x 5/10/20x x none/moderate/heavy damage): fragSim fragments, damage from the pinned Troy-fitted profile (also written as the oracle `.prof` files), ART HS25 reads, AdapterRemoval merging; one manifest of seeds, tool versions and SHA256s |
| `comparators.py`, `comparators.json` | Frozen comparator arms for M1 and M4 (MEGAHIT, nf-core/mag freebayes recipe, BCFtools, BCFtools with damage-rescaled qualities, CarpeDeam safe): exact commands, pinned tool versions, one command per arm; needs the environments in `environment.yml` and `environment-nfcore-mag.yml` |

Run from the repository root:

```bash
PYTHONPATH=src python3 experiments/overlap_regression.py \
  --output-dir results/overlap-baseline
PYTHONPATH=src python3 experiments/overlap_regression.py \
  --output-dir results/overlap-recheck \
  --compare results/overlap-baseline/manifest.json
```

The runner reuses the deterministic simulator in `tests/helpers/simulation.py`.
Its checksums validate structural changes, not biological accuracy. It reports
contig counts and total bases for context and deliberately does not label
non-exact contigs as false. Output directories must be new.

Reference truth is used only by the external correction audit
(`19_overlap_correction_truth_audit.py`, removed; see below), never by the
assembler. The correction report uses 0-based base offsets; PAF intervals are
0-based and half-open. Resolved edit precision excludes unresolved mappings and
must be reported with its resolved fraction.

Contig merging, support-two rescue and paired scaffolding remain experimental.
See the [benchmark plan](../docs/benchmark_plan.md) for measured results,
limitations and pending gates. The [research history](archive.md) records why
earlier assembly directions were retired.

## Removed scripts

These pre-October 2026 scripts were removed on 2026-12-05 (#78) because no
active code used them. The last commit that has them, with their tests, is
`08cbb77`:

```bash
git show 08cbb77:experiments/<file>
git ls-tree --name-only 08cbb77 tests/   # their tests, e.g. test_paired_coordinate_gate.py
```

- `19_overlap_correction_truth_audit.py`: reference-assisted, one-edit-at-a-time
  audit of accepted polishing corrections
- `20_restore_unpolished_overlap.py`: restore an exact topology-matched
  pre-polish FASTA from its correction report
- `raw_consensus_audit.py`, `raw_consensus_audit.sh`
  ([raw consensus](../docs/raw_consensus.md))
- `linked_guard_validation.py` ([raw consensus](../docs/raw_consensus.md))
- `overlap_opportunity.py` ([overlap opportunity](../docs/overlap_opportunity.md))
- `extension_candidate_recall.py`
  ([extension diagnostics](../docs/extension_diagnostics.md))
- `branch_transition_opportunity.py`, `compare_containment_failure.py`,
  `containment_failure_trace.py`, `layout_loss_trace.py`,
  `paired_branch_opportunity.py`, `paired_coordinate_gate.py`,
  `phase_component_diagnosis.py`, `post_layout_link_opportunity.py`,
  `review_20260920.py`, `split_assembled_output.py`
