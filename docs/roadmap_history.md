# Evidence and implementation priorities (history to 2026-10-15)

Historical record, superseded by the [current roadmap](roadmap.md). Headings
below such as "Active checklist" and "sole active contract" describe the state
at the time they were written; none of them is active now. Experiment scripts for stopped or negative results that no
active code uses were removed after commit `9fb0786`; recover one with
`git show 9fb0786:experiments/<name>.py`.

## Active scope: single-species ancient bacterial assembly (2026-10-01)

### Active checklist — 2026-10-15 — repeat-recovery regression and evaluator audit

The user authorizes the proposed repeat-recovery investigation and a fix for its
confirmed cause. This is the sole active contract. Both failed assembly routes
remain frozen; no threshold, seed, containment or damage variant is authorized.
Confirmed review decision: the 772-state failure contains a 652-base copy-switch
sequence with no exact forward/reverse reference occurrence, not an evaluator
artifact. Exact containment after base calling does not certify interchangeable
graph entrances/exits. Implement one isolated structural fix: a contained node
can be contracted only when every original incident edge is already represented
at the parent's matching coordinate/orientation, for every possible parent.
Keep uncertified nodes and their separate ports. Reindexing must not introduce
new edges; project only the already accepted graph edges, verify literal spelling
and perform the unchanged transitive reduction. This fixes the confirmed loss
of graph transitions; it is not permission for additional call/threshold variants.
The old normalizer and proposal source remain intact as negative controls.
The red regression also demonstrates that incident-edge substitution alone is
insufficient: parallel states retain origin ambiguity even when they spell equal
walks. The structural certificate must preserve branching at neighboring ports.
With the current certificate, a connected redundant node cannot be retired just
because its possible walks are covered by the parent. This is a deliberate
correctness rollback of unsafe compaction, not a claimed new contiguity benefit.
Outcome: the repeat-regression repair passed. The broader contiguity/accuracy
checkpoint did not pass; the implementation remains isolated from production.

- [x] Reproduce the exact 199001/repeat/2x/error .002 case using generated reads.
  Attribute each of the 772 lost-correct coordinate states to sequence changes,
  topology/provenance changes, origin ambiguity or evaluator behavior. Compare
  against an independent small exhaustive sequence-placement oracle.
- [x] Add a regression before fixing the confirmed evaluator/graph defect.
  Preserve genuine ambiguous-origin cases, opposing alleles and all old seeds.
- [x] Verify the structural fix on small exhaustive path controls and the same
  repeat case before the unchanged full development matrix. Zero incremental
  losses versus raw-exact/quality-exact/supported joins at both stages, plus
  >=20% N50 and longer exact-origin output versus supported joins in at least
  one unchanged error-only case, remain required before a FASTQ checkpoint.
- [ ] If scoring changes, re-evaluate every affected frozen case and baseline
  with the same assembly outputs and the same revised scorer. Preserve historical
  reports and record an explicit erratum; do not compare old and new score scales.
  Not required: scorer unchanged; its frozen SHA256 is verified by the runner.
- [x] Reassess the unchanged safety/benefit gates. Fixing an evaluator does not
  itself establish better assembly, safe ownership or permission to promote.
- [ ] Only after a specific successful review decision, address missing-call
  opportunities separately on the stronger quality-exact/supported-joins baseline.
  No automatic additional candidate if this increment's verification fails.

All coordinates are 0-based, half-open. No actual cohort FASTQ execution. The
previous full clean checkpoint remains contingent on the declared quality gates.

### Implementer findings — Codex — 2026-10-15 — repeat-copy regression repaired

Reproduced the unchanged 199001/repeat/2x/error .002 generated fixture: 42 reads,
all 42 IDs present and every original raw interval complete in all four routes.
`experiments/repeat_recovery_audit.py` records every lost coordinate, whole-sequence
exact matches on both strands of the small 2,400-base reference, the contraction
relation and the single model cell against private truth. Truth is used only in
evaluation. No actual FASTQ or cohort reference was opened or assembled.

The failed normalizer's 652-base contig is a genuine repeat-copy switch. It equals
reference `[1173,1700)` followed by `[700,825)` on the forward strand; its exact
prefix/suffix contexts share the 300-base repeat. There is no whole-contig exact
occurrence anywhere on either strand. The two ancestry-derived placements have
173 and 89 mismatches; these are not claimed to be the global best alignment.
All 772 lost correct coordinate states become absent because the evaluator
withholds projection of that incompatible whole contig. This is not 772 deleted
reads, 772 new substitutions, or a demonstrated evaluator artifact. The old
cross-reference mosaic counter does not diagnose this same-reference copy switch;
zero diagnostic mosaics is not proof of no misassembly.

The single changed cell (node 23, canonical position 50, original read 40) calls
T and agrees with the private generating truth. It makes unchanged node 6 an
exact substring of node 23 at reverse offset 50. Both are in the same consistent
graph-coordinate component. Thus a correct base, matching coordinate frame and
unchanged ancestry are insufficient reasons to erase that separate graph state.
The old normalizer removes it and converts an ambiguous route into an unbranched
cross-copy contig. This narrows the failure to graph reduction and ownership,
not damage calibration or absence of raw reads.

Added an isolated structural fix in `experiments/port_preserving_topology.py`:
retain a containable state unless every possible parent preserves its existing
entrances/exits at the same displacement AND contraction preserves branching at
neighboring states. Reuse only already accepted edges that literally match the
retained view, then run the unchanged transitive reduction. Never discover new
edges merely because corrected strings now match. Preserve every original raw
placement through the existing composition operator and keep voting raw-only.
Connected redundant states currently cannot be retired using these local
certificates alone; safe isolated compaction remains possible. This conservative
rule does not claim general haplotype identification or biological uniqueness.

Verification was red first: a wrapper around the frozen failed normalizer loses
exactly 772 coordinate states. An initial edge-substitution-only implementation
also fails at 772; retaining parallel branch multiplicity makes the same test
pass. This was a correctness implementation loop before the frozen matrix, with
no threshold, evaluator, fixture or seed change. Five new tests cover that case,
missing-port copy bridging, parallel branches with matching ports, isolated view
compaction with full ancestry, exhaustive small spelled-walk preservation,
supported extension, reversed inputs and duplicate molecule IDs. Together with
the previous topology/evidence and evaluator controls, 91 targeted tests pass.

The final independent oracle verifies that all 772 formerly lost coordinates
are again covered by exact complete output sequences. At layout and consensus,
the four safety deltas against raw-exact are all zero. Longest output returns
from the invalid 652-base sequence to 360; N50 is 328 versus the failed
normalizer's 353 and raw-exact's 318. This is a real error repair, not an N50 win
obtained by keeping the chimera. All historical reports/failed implementations
remain intact; the scorer and all production sources are unchanged.

The full fixed matrix completes with exit status zero. All 72 saved case checks
match every historical arm output and audit, including both failed routes.
Candidate scope remains 48 clean cases and zero damaged cases.

| Gate/comparator | Passing cases |
|---|---:|
| Raw-exact | 48/48 |
| Quality-exact | 30/48 |
| Supported joins | 30/48 |
| Production alone | 24/48 |
| All three experimental baselines | 30/48 |
| Required N50 plus longer exact-origin benefit | 0/24 error-only |

The repeat-correctness milestone passes; the full quality checkpoint fails.
Independent validation, actual FASTQ evaluation, damage integration and promotion
remain unperformed. No FASTQ worker arm was added. The next separate review
decision should assess missing-call coverage and the stronger quality-exact/
supported-joins baseline; do not restart this failed compaction search or combine
a new call policy with another graph-reduction variant. The existing proposal's
non-dovetail exclusions are still a code-level limitation, not a quantified
explanation of all remaining losses. No further variant is automatic here.

Commands run (WSL repository root; generated reads only):

```bash
PYTHONPATH=src:experiments:tests python3 -m unittest test_port_preserving_topology -v
PYTHONPATH=src:experiments:tests python3 -m unittest test_port_preserving_topology test_evidence_topology_normalization test_quality_overlap_graph test_exact_string_graph test_unitig_provenance test_evaluation_provenance test_variable_length_validation test_quality_pre_layout test_supported_unitig_joins test_joint_frontier_consensus test_controlled_assembly -q
PYTHONPATH=src:experiments python3 experiments/port_preserving_validation.py > results/port-preserving-frozen-20261015-v1.jsonl
PYTHONPATH=src:experiments python3 experiments/repeat_recovery_audit.py > results/repeat-recovery-audit-20261015-final.json
```

Source/artifact SHA256 identities:

- Structural fix: `8f086d58c868b981d304b79b034d3a59c447082bbdb5a725888a99caa402396a`.
- Fixed runner: `5bcc46a457203be5a3373989d9711bfccd2aaf96f8cc457794710385369a5878`.
- Shared evaluator harness: `22f77460ce5bc5925bc5429c419e78a15900dfbe5066c6d65e3ed805d6b7e42c`.
- New tests: `e078b0be27cab90022fa88466f65937094335dce190d82508389f26487e3d71f`.
- Audit source: `b3ae266e8c358bcc7d7ac2af34d6a36fa73354bbc3db93c953059f71be8ff373`.
- Final audit: `948feec5c1a357904b2013943dce7a6be17025c94ea312763f5b7ad8edfb058f`.
- Frozen matrix: `fe65c0308b46d82dfe14d6a1626c9e1ab0032c53f579de50adb29f09dd782ee8`.
- Scorer unchanged: `3170b3e0be5d8d158011425f86d69498cf748c11d86d9e2b19dafc34ad1e41c9`.
- Failed proposal unchanged: `a815e1cd13a1663f4baeb2b02b6293888ad6e868d2e2cb669c2748e269e42cd5`.
- Failed normalizer unchanged: `ff78a736914392afeb54dbfee1a9c2fc9b983572d9e94d225c01a9fd714652f3`.

### Historical checklist — 2026-10-13 — evidence-preserving topology normalization

The user authorizes a new review/implementation decision after the failed quality
overlap checkpoint. This is the sole active contract. The 2026-10-12 route stays
frozen as a source of proposals and a negative comparator; its thresholds,
candidate selection, raw voting and previous results must not change.
Outcome: the representation fix is implemented and verified, but the frozen
assembly gate failed. This candidate is stopped; no FASTQ arm, threshold variant,
damage integration or promotion is authorized by this contract.

- [x] Review the saved topology/strain failures and primary overlap literature.
- [x] Implement a consistent graph view from already certified cells, separating
  raw records from topology and composing every original placement through exact
  duplicate/containment normalization. No raw record or alternative is retired.
- [x] Veto proposed cell changes in any coordinate-inconsistent component or
  component with opposing Q20 original alleles at any aligned position, including
  contained raw evidence. This conservatively withholds augmentation; it does
  not classify strain origins. No reference or simulator truth enters the route.
- [x] Test reverse geometry, raw identity, ambiguous parent composition,
  high-quality strain alternatives, unitig reproducibility and the retained
  unique/5x failure. Keep old regression fixtures unchanged.
- [x] Run the identical 48 clean cases and recheck all historical baseline
  cases, including the unchanged quality-overlap outputs/audits. Declare zero
  lost-correct/new-wrong/new-discordant/extra-mosaic at both stages versus
  raw-exact, quality-exact and supported joins; report production separately.
  Benefit requires >=20% overall N50 and longer exact-origin output versus
  supported joins in at least one unchanged error-only case. Failure stops this
  candidate; no tuning, seed substitution or new containment/phase variants.
- [ ] Only if that gate passes, verify an isolated clean FASTQ arm and give the
  user the full matched command. No actual FASTQ execution by the agent.
- [ ] Damage integration and production promotion remain later decisions after
  matched full-cohort benefit (>=20% N50/NGA50 with preserved accuracy/recovery)
  and independent validation. No damaged candidate evaluation in this increment.

This normalization changes graph representation, not the base-call thresholds.
Exact indexing runs on the frozen rendered topology view, and all raw placements
are composed algebraically through the resulting view-to-parent relations.
Uncertain/multiple parents remain alternatives; only globally unique original
placements can vote during unchanged raw polishing. Reconstructed unitigs must
spell directly from the returned topology; the former mixed raw/rendered graph
representation must not be carried into this candidate.

Design references: [SGA](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/)
separates correction from topology construction;
[coverage-preserving overlap sparsification](https://doi.org/10.1093/bioinformatics/btad124)
and its [containX implementation](https://github.com/at-cg/containX) explain why
contained-read deletion needs haplotype/repeat constraints;
[RAFT](https://genome.cshlp.org/content/34/11/1908) demonstrates connectivity
loss from deleting contained reads. These long-read results do not validate
short-aDNA thresholds or copying their fragmentation/coverage heuristics. No
external assembly engine is used. The graphify index points to older containment
audit wrappers and is stale for this exact-view route; live sources are decisive.
All intervals and composed placement offsets are 0-based, half-open.

### Implementer findings — Codex — 2026-10-13 — topology normalization stopped

Added `experiments/evidence_topology_normalization.py`. It obtains certified
cells from the unchanged 2026-10-12 overlap implementation, vetoes calls in
coordinate-conflicting or opposing-Q20 raw contexts, rebuilds exact topology
from the retained view cells, and composes every original placement through all
view-to-parent relations. No original read, quality, molecule ID or uncertain
parent alternative is discarded. Equivalent composed relations may deduplicate;
this is not evidence that the physical read's genomic origin became unique.
The returned topology now directly spells its unitigs, without an external raw
versus rendered overlay. Final consensus still votes from original molecules.
Production sources and default benchmark arms are unchanged.

Seven new tests and all 65 selected previous tests passed (72 distinct tests).
Controls cover reverse/internal offset composition, duplicate molecule IDs,
high-quality variants, ambiguous containment parents with no extra votes,
contained opposing alleles, direct topology spelling, and the retained first
unique/5x failure. The latter retains nine cells and contracts 55 to 49 topology
nodes; every original full raw interval remains in ancestry. Original generated
fixtures and all previous validation seeds were preserved.

The fixed runner `experiments/evidence_topology_validation.py` completed with
exit status zero. All 72 saved baseline case outputs/join audits matched the
previous artifact, including all 48 unchanged overlap outputs/audits on clean
cases. Candidate evaluation: 48 clean cases; damaged candidate cases: zero.
Baseline equality verifies regression identity, not assembly correctness.

| Gate / comparator | Cases passing |
|---|---:|
| All three experimental comparators | 29/48 |
| Raw-exact | 47/48 |
| Quality-exact | 29/48 |
| Supported joins | 29/48 |
| Production alone | 23/48 |
| Required >=20% N50 plus longer exact-origin benefit | 0/24 error-only |

All 24 zero-error cases pass and have unchanged N50. Only five of 24 error-only
cases pass the all-three safety criterion. On error-only cases, N50 exceeds the
stopped overlap route in 13/24 cases; versus supported joins it increases in four,
is unchanged in five and decreases in 15. Local improvement versus a failed
candidate is not the declared quality milestone.

| Retained error-only case | Stopped overlap N50 | Normalized N50 | Supported-joins N50 |
|---|---:|---:|---:|
| Unique, 199001, 5x | 234 | 364 | 445 |
| Unique, 199002, 20x | 207 | 339 | 247 |

In the first case, contigs decrease 39 to 17; all nine retained calls still come
from the frozen proposal. Longest exact-origin output stays 704, versus 785 for
supported joins; eight coordinate states correct in the stronger baseline become
discordant. The second case has higher N50 than supported joins, but longest
exact-origin output is 825 versus 1,024, and ten baseline-correct coordinates
become discordant. Neither meets the compound benefit/accuracy rule.

The raw-allele veto removes all four previous strain regressions relative to
raw-exact on the identical fixtures. It withholds calls rather than resolving
strain ancestry; those cases still do not pass every stronger comparator.
A repeat/2x case (199001, error .002) now fails against raw-exact: N50 increases
318 to 353 while 772 previously concordant-correct coordinate states cease to be
correct, at layout and consensus. The resolved unique-reference metric falls
1,724 to 1,289. No new wrong coordinate or diagnostic mosaic is reported there;
the correct-coordinate recovery gate still fails. These evaluator counts must
not be described as deleted reads, an equivalent number of physical missing
bases, or proof of biological assembly impossibility. All original IDs remain.
Opposing-allele checks do not establish origin uniqueness in identical repeats.

Interpretation: representation consistency and ancestry retention address the
specific redundant-node bug; they do not guarantee sequence-origin recovery.
The unchanged proposal generator also withholds mismatch calls on non-dovetails
and in coordinate-conflicting graph contexts. This is a code-level limitation,
not a measured attribution of every missed correction. Changing that policy
would be another candidate requiring a new review decision, not an allowed
post-failure adjustment. Do not claim the variable-length/topology or strain
assembly problem is solved by these partial improvements.

Sources consulted: indexed primary methods for SGA, coverage-preserving
sparsification and RAFT, plus the official containX README linked above. Some
full-text endpoints returned CAPTCHA/403; no claim of a complete paper read.
containX assumes error-free reads and uses haplotype/repeat information to decide
which contained reads may be removed. Its heuristic and RAFT's long-read
fragmentation thresholds were not copied into short-aDNA assembly.

Permitted next step: keep the candidate stopped and use the preserved repeat
failure and missing-call limitations for a new architectural review decision.
No further normalization, containment-retirement, overlap-threshold or seed
variants; no full FASTQ test or production promotion under this failed gate.
Independent validation, damage integration and actual FASTQ evaluation skipped.
The user retains control over any future explicit isolated evaluation decision.

Commands run (WSL repository root; generated fixtures/saved JSON only):

```bash
PYTHONPATH=src:experiments:tests python3 -m unittest test_evidence_topology_normalization test_quality_overlap_graph test_exact_string_graph test_unitig_provenance test_evaluation_provenance test_variable_length_validation test_quality_pre_layout test_supported_unitig_joins test_joint_frontier_consensus -v
PYTHONPATH=src:experiments python3 experiments/evidence_topology_validation.py > results/evidence-topology-frozen-20261013-v1.jsonl
PYTHONPATH=src:experiments python3 results/evidence-topology-review-20261013.py > results/evidence-topology-review-20261013-v1.json
```

Source/artifact SHA256 identities:

- Normalization route: `ff78a736914392afeb54dbfee1a9c2fc9b983572d9e94d225c01a9fd714652f3`.
- Validation runner: `49fb1ca87f2d828fa8ee9f59221c7517166e3149fb371eb2b1568c1efe9a9d16`.
- Shared validation integration: `48ede2a900ded1cfd28e96519cc372070f1a28e1e1b018eb3355dce5e0771c7b`.
- New tests: `1b4f0d31493a23ddd7eee9e956bc2d17eb5d13990a627e1e9b619c1283af4713`.
- Frozen matrix: `6bb6fe273f77f26fbaecc1784a93b5d09de4aadfa754659d439ad544df186d6a`.
- Saved-result reviewer: `6ecfad6ede57abf89b4801f507447c41dadaca2910bdae66622665a69af5b131`.
- Saved review JSON: `8e8061819ff0c6a7c236e352737c38cba1a89bf295d8b4039f5749177804ac42`.
- Frozen proposal remains `a815e1cd13a1663f4baeb2b02b6293888ad6e868d2e2cb669c2748e269e42cd5`.
- Exact core remains `576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e`.
- Production graph remains `26232f4c0e3b1268ce7e94eca498a6eb8466f6c454bc7e8b41b006bf81a8f891`.

### Historical checklist — 2026-10-12 — quality-aware read overlaps, clean first

The user authorizes this new review/implementation decision after the stopped
frontier checkpoint. This is the sole active contract; earlier stopped contracts
remain historical. Implement overlap validation before contig extraction on
immutable raw reads, not another pre-correction/derived-contig joining pass.
Outcome: implemented and evaluated; the clean correctness/benefit gate failed.
This candidate is stopped. No full FASTQ arm, damage integration, threshold
variants or production promotion is permitted by this contract.

- [x] Read previous failures and [CAP3's quality-based overlap validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC310812/).
- [x] Implement indexed provisional placements and exhaustive generated oracle.
- [x] Confirm ordinary-error overlap calls from joint original raw evidence.
- [x] Integrate into existing exact topology with unchanged containment handling,
  transitive geometry, all ancestry and conflicting-path abstention.
- [x] Verify generated error/variant/repeat/reverse/independence controls.
- [x] Recheck the historical 48-case baselines; evaluate the new clean route on
  their 24 zero-error cases plus 24 error-only cases using the same consumed
  seeds 199001/199002, panels unique/repeat/strains, depths 2/5/10/20, error .002.
- [ ] If the clean gate passes, prepare and verify one matched clean FASTQ arm;
  user runs the full cohort, then we assess overall N50/NGA50/recovery/accuracy.
- [ ] Add damage weighting only after the full clean checkpoint succeeds.

Frozen prototype rules: minimum overlap 30; at most one ordinary mismatch per
provisional overlap; low side Q<=15, other side Q>=30 and conditional pair-base
posterior >=.99. Dense canonical 15-mer indexing retains every occurrence/offset;
with at most one mismatch, a >=30-base overlap contains an exact 15-mer. Cap 100
occurrences; capped queries abstain from augmentation and are reported, not
claimed complete. Pair confidence is conditional on a shared latent base, not
proof of shared genomic origin. Every alternative passing placement stays visible.
High-quality/high-quality variants cannot become ordinary-error edges.

An ordinary mismatch cannot become a called layout base from its pair alone:
require >=3 independent original IDs and >=3 distinct raw strings with Q30
support for the proposed allele, posterior >=.999 under the existing Phred model,
and no opposing Q20 allele. Multi-placement witnesses abstain. Aggregate maximum
qualities within sequence-identical topology groups prevent low-Q copies from
concealing a high-Q variant. No raw rewriting, corrected votes, new containment
retirement or iterative correction. Conflicting offsets/path corrections must
fall back to original exact edges rather than overwrite a prior called allele.
All raw ancestry stays present; final raw polishing rules stay unchanged.

The new route is ordinary-error only and receives no damage profile or reference.
Historical damaged cases reverify existing baselines; the new route is explicitly
not evaluated/promoted for those 24 cases in this increment. No damaged FASTQ
checkpoint or damage integration is authorized yet. Clean eligibility gate:
zero incremental lost-correct/new-wrong/new-discordant/extra-mosaic coordinates
at layout and consensus versus raw-exact, quality-exact and supported joins in
all 48 clean cases; disclose production comparisons and inherited failures.
Require >=20% N50 gain plus longer exact-origin output versus supported joins
in at least one unmodified error-only development case before a clean cohort
checkpoint. Failure stops this candidate without threshold/seed variants.
Full matched target remains >=20% overall N50/NGA50 with preserved recovery and
accuracy. Generated qualities are idealized, so development success is not
real-library calibration. CAP3 is a design precedent, not evidence that these
Anvaya-specific bounds/thresholds improve short ancient-read assembly.

### Implementer findings — Codex — 2026-10-12 — quality-overlap clean gate failed

Implemented `experiments/quality_overlap_graph.py` as an isolated read-overlap
route. It indexes every canonical 15-mer occurrence, retains all passing raw
offsets, separates proper dovetails from containment, and certifies each proposed
ordinary-error allele using original molecule evidence. Geometry and allele
conflicts remove only proposed augmentation in the whole conflicting context.
Exact raw topology, containment ancestry, raw bases/qualities and final polishing
remain unchanged. Certified cells are rendered once for unitig spelling; rendered
strings never feed discovery or votes. `layout_calls` records canonical topology
positions (0-based); an experimental graph's rendered unitigs must not be
reconstructed by treating its original topology strings as already corrected.
No production source, default benchmark arm or CLI route was changed.

CAP3 supplies the quality-aware overlap design precedent cited above. Its Sanger
assembly context does not validate this prototype's one-error bound, three-string
support rule, uniform latent-base prior or short ancient-read performance.
Likelihoods assume conditional observation independence; distinct IDs/strings
reduce duplicate votes but do not prove shared genomic origin or strain ownership.

Verification: 14 new generated controls passed, including independent exhaustive
offset enumeration, fixed-seed randomized oracle comparisons, the 30-base overlap
seed boundary, reverse geometry, transitive reduction, coordinate/call conflicts,
duplicate IDs/strings, opposing high-quality alleles, ambiguous witnesses and caps.
The generated supported-error control extends the correct sequence from 100 to
150 bases and retains all four original full read intervals. Another 51 existing
exact-graph/provenance/quality/join/frontier tests passed: 65 distinct tests total.
An initial empty-input test incorrectly assumed success; corrected it to verify
the unchanged exact core's documented rejection. No seed or threshold changed.

The frozen runner `experiments/quality_overlap_validation.py` rechecked all 48
historical baseline cases, then evaluated this candidate on 24 zero-error and
24 error-only cases. All 48 saved baseline outputs and join audits matched.
Candidate damage cases: zero, explicitly skipped; no damage safety claim.

| Clean development cases | Safety versus all three experimental baselines | N50 up / unchanged / down versus supported joins |
|---|---:|---:|
| Zero error | 24/24 | 0 / 24 / 0 |
| Ordinary error .002 | 6/24 | 3 / 3 / 18 |
| Total | 30/48 | 3 / 27 / 18 |

No error-only case met the declared >=20% N50 plus longer exact-origin criterion.
Across the clean matrix, safety versus raw-exact alone was 44/48, versus
quality-exact and supported joins 30/48 each, and versus production alone 24/48.
Safety across all four comparators was 13/48. Added ordinary physical edges:
1,723. Unit-test success and overlap activation did not pass assembly validation.

The four incremental failures versus raw-exact are all strain controls, at both
layout and consensus: seed 199001/10x lost 145 correct coordinates;
199002/5x added one diagnostic mosaic; 199002/10x added one wrong coordinate;
199002/20x lost one correct coordinate, added one discordant coordinate and three
diagnostic mosaics. These are not merely inherited production failures.
Coordinate counts are evaluator outcomes; they are not independent replicates.

Root-cause check retained the first fixed failure (199001, unique, 5x, error .002).
All nine certified calls agree with the simulator origin; none are wrong or
ambiguous in this example. Yet reduced-graph branch nodes increase 16 to 20,
contigs 33 to 39, and N50 238 to 234 versus raw-exact. Six rendered topology
nodes become exactly containable, while original exact topology had none.
Versus supported joins, N50 is 234 versus 445 and longest exact-origin output
704 versus 785. Keeping those original nodes and adding edges leaves redundant
branches; correct local base calls do not imply globally better unitigs.
This identifies a failure mode in one retained case, not a complete explanation
of every dataset or proof that ancient DNA cannot assemble.

Permitted next step: keep this route stopped and use these preserved failures
for a new review decision about evidence-preserving topology normalization and
strain-safe ancestry. Do not revive earlier rejected containment retirement,
rebuild corrected-read voting, tune bounds, or run a cohort to bypass this gate.
The known quality-exact/supported-joins results remain the comparison baseline.

Commands run (synthetic only, from the WSL repository root):

```bash
PYTHONPATH=src:experiments python3 -m unittest discover -s tests -p test_quality_overlap_graph.py -v
PYTHONPATH=src:experiments:tests python3 -m unittest test_exact_string_graph test_unitig_provenance test_evaluation_provenance test_variable_length_validation test_quality_pre_layout test_supported_unitig_joins test_joint_frontier_consensus -v
PYTHONPATH=src:experiments python3 experiments/quality_overlap_validation.py > results/quality-overlap-frozen-20261012-v2.jsonl
PYTHONPATH=src:experiments python3 results/quality-overlap-failure-review-20261012.py > results/quality-overlap-failure-review-20261012-v1.json
```

The first matrix artifact (v1) mislabeled the all-four-comparator counter as a
production-only counter. The runner fixes that reporting bug and repeats the
identical matrix in v2; no algorithm, threshold, input or gate changed. The v1
root-cause review computes individual baseline counts directly from comparisons.
All 72 case rows match between v1 and v2; only manifest and final summary differ.
Both versions are retained. Actual FASTQ runs, independent validation, damage
integration and production promotion were skipped because this gate failed.

Source identities (SHA256):

- Overlap route: `a815e1cd13a1663f4baeb2b02b6293888ad6e868d2e2cb669c2748e269e42cd5`.
- Frozen runner: `3b16f11d5ecbc6061834b9abfd75cfd2fae9d7d8f3be68fb497f68bfee51768b`.
- Shared validation integration: `bbfbc4ec49d765a5d5b9b10170228f9fa15ab1a46617bba9eb75f4b6d9678ef4`.
- New tests: `ce0e872c3d196cced6117b1682c27cea946f4138eb4616e5b4ad0319892775e2`.
- Frozen matrix v1: `d7b95c461562037cefd3afaf7a8d5c5e12ff02f2cc59e431dab9b5d6d326e1cc`.
- Frozen matrix v2: `df52b1643264ba2ef309fed59d11dcae20d03e8bcc636c7a340e50c368d1349d`.
- Failure-review script: `4e5f9b48d34fa1f681989c8ce1ade473fddd9fff9d58ff2aad49428612bd2225`.
- Failure-review JSON: `35d0834779612546816f6b58dd07e5a447ca9a05d0085d702a950208db112ffa`.
- Unchanged exact core: `576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e`.
- Unchanged production graph: `26232f4c0e3b1268ce7e94eca498a6eb8466f6c454bc7e8b41b006bf81a8f891`.

### Historical phase checklist — 2026-10-12 — recoverable-break investigation

This checklist supersedes the stopped experimental contracts below. The user
authorizes one bounded investigation of saved pilot outputs, then an
outcome-dependent implementation decision. No further ordering/branch variants.
Current outcome: full checkpoint completed; substantial contiguity gate failed.
Joint frontier is parked. Completed implementation contracts below are historical;
no further variant, rerun or production promotion is currently authorized.

- [x] Read repository instructions and previous failure/benefit results.
- [x] Freeze the saved `supported_joins` clean/damaged v1 outputs as the current
  stopped-end baseline; retain quality-exact as the earlier comparator.
- [x] Freeze sampling before inspecting outcomes: smallest SHA256 values of
  `break-review-20261012-v1|condition|contig|side`, 64 ends per condition/output
  partition (supported / unresolved), 256 ends total. Include both physical ends,
  all lengths; no truth-based filtering or replacement of unresolved cases.
- [x] Verify saved FASTA/provenance/eligible-placement joins and source hashes.
- [x] Trace sampled ends with the existing frozen end-anchor candidate index.
- [x] Label expected continuations with private origins for evaluation only;
  retain ambiguous origins, missing candidates and exclusions in denominators.
- [x] Measure shared extension sequence and independent raw evidence; record
  failures as well as potential opportunities. Do not call opportunity a safe join.
- [x] Preserve representative cases and add generated positive/negative controls
  for the investigator, including reverse geometry and duplicate evidence.
- [x] Record measured findings and one permitted implementation/stop decision.
- [x] Implement one justified extension mechanism and run declared development
  correctness/benefit checks (conditional; investigation alone does not pass it).
  - [x] Implement joint raw consensus and one-owner context coalescence.
  - [x] Verify generated geometry, molecule, allele and ownership controls.
  - [x] Run all 48 frozen regression cases and record incremental/promotion gates.
- [x] Give the user verified full matched FASTQ commands and await results.
  - [x] Expose the opt-in arm; verify generated worker output and shell/tool paths.
  - [x] User completes clean/damaged full pilot; assess contiguity and accuracy proxies.
- [ ] Evaluate independent validation and decide production integration.

All intervals are 0-based, half-open. Saved output inspection may stream assembly
FASTA/TSV and simulation metadata; it must not open the cohort FASTQs or rerun an
assembler. The reference/origins/events can reconstruct selected simulated raw
observations for evaluation, with that dependency disclosed, but cannot select
sample ends, candidate alignments or extension bases. The saved 4.2 Mb reference
and assembly sequences are confirmed bounded; large provenance tables stream.
Strata have different sizes: report per-stratum denominators and weighted end
fractions, not a pooled 256-end percentage. Ends can be correlated; these are
descriptive estimates, not independent biological replicates or validation.

Joint frontier consensus is now an isolated research implementation (Phase 2
findings below). Its full cohort failed the substantial benefit target. Candidate shared
prefixes and likelihood support alone do not
establish repeat-origin uniqueness, safe ownership or an N50 increase. Existing
safety thresholds remain fixed. Any candidate must separately pass accuracy and
benefit checks before the user-run FASTQ checkpoint. Target: >=20% overall N50
and NGA50 gain without lost correctly recovered sequence/new truth-supported
errors. Existing 48 cases are consumed development/regression evidence; future
independent validation must be preregistered before outcomes are inspected.

### Implementer findings — Codex — 2026-10-12 — full frontier checkpoint stopped

The user completed both full controlled single-species cohorts and QUAST. This
is the same consumed simulated 5x *B. subtilis* pilot, not empirical ancient DNA
or independent validation. All four arm runs and both reference evaluations have
exit status zero. Overall wrapper wall time reported by the user: 19:02.31;
peak RSS 3,751,920 KiB. Execution success does not establish assembly benefit.

| Condition / metric | Supported joins | Joint frontier |
|---|---:|---:|
| Clean overall N50 | 214 | 214 |
| Clean supported N50 | 295 | 295 |
| Clean NGA50 | 333 | 333 |
| Clean longest | 1,543 | 1,543 |
| Damaged overall N50 | 139 | 139 |
| Damaged supported N50 | 193 | 198 |
| Damaged NGA50 | 212 | 215 |
| Damaged longest | 870 | 870 |
| Damaged bases >=500 bp | 40,369 | 75,204 |
| Damaged bases >=1,000 bp | 0 | 0 |
| Damaged contigs | 110,257 | 107,286 |
| Damaged total output bases | 13,411,991 | 13,115,570 |
| Damaged genome fraction (%) | 98.221 | 98.232 |
| Damaged duplication ratio | 2.918 | 2.850 |
| Damaged mismatches / 100 kb | 137.56 | 140.77 |

The clean route coalesces no contexts. Damaged coalesces 918, resolves 2,191
conflicting derived columns and removes 2,971 output records / 296,421 duplicate
output bases. This does not imply that the removed bases all came from correctly
resolved biological contexts. Bases >=500 bp rise ~86.3% and supported N50 ~2.6%,
but overall N50 is unchanged and NGA50 rises ~1.4%; no damaged contig reaches
1 kb. The frozen >=20% overall N50/NGA50 goal fails. This is a small secondary
benefit, not a no-op on damaged reads and not the requested contiguity milestone.

The higher mismatch rate is a reference-mapping proxy warning, not proof of
new editing errors: aligned output/duplication and denominators changed. Full
origin/event coordinate safety on this cohort has not been evaluated, and zero
QUAST misassemblies does not prove it. No accuracy improvement or production
safety is claimed. The substantial benefit gate already fails independently
of that unresolved accuracy question, so do not launch another assembly or
extend this candidate's thresholds merely to pursue promotion.

Read-only saved-output audit completed in
`results/review-joint-frontier-checkpoint-20261012.py`; report
`results/joint-frontier-checkpoint-review-20261012-v1.json`. It reads bounded
assembly FASTAs, streams provenance/voting TSVs and private interval metadata,
and checks manifests/QUAST reports. It opens no original cohort FASTQ and invokes
no assembler. Positions are 0-based; intervals half-open. All input/profile/
reference/tool fingerprints match the original pilot manifests. Current recorded
code fingerprints match the run, and frozen frontier settings are unchanged.
The shared helper/harness hashes differ from the historical comparator as
previously documented; all six saved supported-join output/evidence files match
the prior cohort run byte for byte in both conditions.

Every arm retains all 270,348 raw IDs and full physical read intervals, with no
missing ancestry, duplicate provenance rows or missing output contigs. Supported
and unresolved IDs/sequences partition the complete output. Eligible votes match
their unique ancestry offsets/orientations exactly. Clean retains 240,235 unique
and 30,113 ambiguous raw reads. Damaged unique votes rise 195,573->198,555;
ambiguous IDs fall 74,775->71,793. Provenance rows fall 445,541->439,565 after
coalescence/deduplication; raw IDs remain complete. These are output-contract
checks, not an origin-resolution correctness proof. Final raw polishing changes
zero bases in every arm; the 2,191 calls occur in joint topology reconciliation.

Clean context counts: 3,059 internal/non-directional rejections, 1,724 insufficient/
multiallelic, 2 inconsistent and 1 size/span limit. Damaged: 4,100 insufficient/
multiallelic, 3,091 internal/non-directional, 357 unsupported frontiers, 3
inconsistent, 4 limits, 9 no-fork and 4 uncertain-profile. Most other components
have fewer than three parents (17,828 clean / 28,687 damaged). These are
correlated context decisions, not distinct biological causes. Only 1 clean and
4 damaged size/span rejections were observed; increasing the fixed bounds does
not address the much larger allele/evidence rejection counts. Joint consensus
within these complete components is too limited to solve the observed contiguity
gap; this is not evidence that longer assembly is biologically impossible.

Arm wall times: clean 191.04 s baseline / 225.73 s candidate; damaged 230.89 s /
317.16 s. The added work produces no substantial cohort N50 gain. All results,
including the passed 48-case incremental development gate, remain recorded.
No validation seed was replaced, no gate changed and no losses were hidden by
an output partition. The opt-in arm remains for reproducibility; it is parked
and should not be rerun/promoted as the active improvement route.

Audit script SHA256:
`92c470bfc15e33921565cac1cee4d2c7225e7cc5d8f58d53adad63e8759413a4`.
Report SHA256:
`8de71334ecb235103aa112d6d82b7494fcc9fb310fe66f5f6da620f4453d2fcd`.
Command actually executed (saved output only):

```bash
PYTHONPATH=src:experiments python3 results/review-joint-frontier-checkpoint-20261012.py > results/joint-frontier-checkpoint-review-20261012-v1.json
```

**Decision:** checklist checkpoint complete, substantial contiguity gate failed;
independent validation and production integration stay unchecked. No more
iterations, bounds/support relaxation or another diagnostic phase is authorized
by this result. A new review decision is required before a different layout/
error-model mechanism. No assembly code changed, no actual dataset run by the
agent, and nothing staged/committed/pushed.

### Phase 2 implementation contract — 2026-10-12 — joint frontier contexts

The user authorizes implementation after the completed break review. Apply one
new discovery/consensus pass to the existing supported-join output (the measured
baseline). Keep all provisional competitors, including failed pair-level damage
gates and alternative offsets. Connected candidate neighborhoods must satisfy
all bidirected coordinate constraints; cap at 64 physical parents and 10,000
spelled bases. Capped anchor searches veto their neighborhood. No parameter sweep.

Call conflicting derived bases jointly from original globally eligible raw
observations, retaining the existing terminal-directionality rule, Q20, three
molecule IDs/three distinct raw strings and posterior >=0.99. Same-molecule
duplicate/conflicting observations cannot add support. Require a supported
shared frontier at every multi-candidate physical end. An unresolved geometry,
allele or frontier rejects the entire neighborhood; do not select a favorite
candidate or clip/delete competing tails. Whole candidate sequences are
coalesced only after full union consistency: each old parent has exactly one
output owner, including all its ancestry. Unanimous existing tails are retained;
they are not represented as newly called three-molecule consensus. No copied
prefix outputs, raw editing, tip deletion, extra ordering pass or iteration.

This is a conservative joint-context implementation of the measured opportunity,
not CarpeDeam's algorithm. Its per-position likelihood is conditional on fixed
placements, independent molecules and supplied damage probabilities. Neither
indexed uniqueness nor consistent coordinates prove repeat-origin uniqueness;
the frozen adversarial safety gate must test that limitation. A designed control
alone is insufficient. Require zero incremental losses/new wrong or discordant
coordinates/extra mosaics versus supported joins at layout and consensus, and
continuity benefit on an unchanged damaged ladder case. Preserve all other
baseline comparisons. Failure stops this candidate without changing bounds,
seeds or gates. Only a pass permits the isolated user-run matched FASTQ arm.

### Implementer findings — Codex — 2026-10-12 — joint frontier gate passed

Implemented `experiments/joint_frontier_consensus.py`, applied once after the
existing supported-join route. It retains every provisional candidate offset
and solves all bidirected neighborhood constraints. Conflicting derived bases
are called position by position with joint original eligible raw evidence, the
existing terminal-directionality and posterior gate, and three independent
molecule IDs/distinct raw strings. Duplicate/conflicting observations abstain.
Every fork needs a supported common frontier. Failed neighborhoods retain all
parents; successful neighborhoods replace their complete consistent union with
one canonical output, assigning each parent exactly one owner. All ancestry,
including nonvoting alternatives, projects through the union. Raw records are
unchanged and output base totals cannot increase through copied prefixes.

The mechanism retains existing unanimous tails. It does not claim three-molecule
support for every tail base or discard a tail beyond the supported frontier.
Any conflicting/unexplained tail blocks the whole neighborhood. This avoids
partial clipping/ownership rules and deliberately limits sensitivity. Capped
queries, alternative coordinate constraints, internal alleles and the frozen
64-node/10,000-base bounds can all veto a context. No bounds, thresholds or seeds
were changed after evaluation. Literature motivation remains
[multi-candidate extension consensus](https://link.springer.com/article/10.1186/s13059-025-03839-5);
this implementation uses original physical molecule evidence and whole-union
ownership rather than porting CarpeDeam's engine or five-candidate threshold.

**Frozen development result:** 48 cases completed and all historical
production/raw-exact/quality-exact/supported-join compact outputs and join audits
match their saved results. Incremental coordinate safety passes **48/48** at
layout and final consensus. Two contexts coalesce, 46 cases are unchanged, and
one unchanged damaged case gains compatible-origin continuity. The declared
incremental gate is **true**; promotion gate remains **false** (10/48 pass all
baseline comparisons, with inherited failures retained).

| Damaged seed 199001 / 5x | Overall N50 before -> after | Longest compatible-origin before -> after | Contigs before -> after | Output bases before -> after |
|---|---:|---:|---:|---:|
| Unique panel | 226 -> 229 | 330 -> 445 | 55 -> 51 | 10,261 -> 9,604 |
| Strains adversarial panel | 226 -> 227 | 333 -> 333 | 57 -> 55 | 10,498 -> 10,361 |

The unique context has five parents, span 445 and two corrected columns. The
strain context has three parents, span 353 and two corrected columns. Neither
adds wrong/discordant coordinates, loses correct coordinates or adds mosaics
relative to supported joins in either stage. Unique resolved reference bases
remain 2,268; discordant bases decrease 44->42. Strain resolved bases remain
3,081; discordant bases decrease 38->36. N50 changes are small (~1.3% and ~0.4%),
not achievement of the >=20% matched-data milestone. The compatibility metric is
the existing private-origin/event evaluator, not QUAST NGA50.

Across the ladder, other context decisions are 290 too-few-node, 21 insufficient/
multiallelic, 12 internal/non-directional, 9 inconsistent, 9 bounded-span/size,
and 1 unsupported-frontier rejection. These are correlated context counts, not
an independent biological bottleneck census. Do not relax these gates or restart
another mechanism before the actual matched checkpoint.

Verification: **72 distinct tests passed** across the executed suites: 9 new
joint-context controls, 53 other investigator/join/exact-core/ancestry/quality/
controlled-evaluation regressions, and 10 matched-harness tests. The indexed
damage fixture recovers one correct 160-base contig, all five raw molecules and
two supported terminal corrections; reverse complements/input order agree.
A generated clean topology snapshot verifies single ownership and decreasing
duplicate output. It is a primitive control; its full exact graph may already
collapse it. The first clean snapshot lacked a third independent donor at one
frontier and correctly abstained; the positive fixture now explicitly supplies
contained donor evidence without changing the algorithm. Zero profile,
low quality, duplicate IDs/strings/mirrors, internal variants, divergent tails,
alternate offsets, capped queries and span bounds all preserve rejected parents.

The actual benchmark worker is tested on a generated five-read positive FASTQ,
including its quality stage, prior join stage, frontier stage, raw provenance,
balanced output partitions, module fingerprint and expected final sequence.
Existing default arms retain their behavior. `bash -n` passed for the new runner;
the user Python/QUAST executables and CLI help were checked. No actual cohort
FASTQ was opened or executed by the agent. Production/exact-core hashes remain
unchanged. No staging, commits or pushes.

Final result: `results/joint-frontier-frozen-20261012-v1.jsonl`. Every current
implementation/evaluator dependency in its manifest still matches its SHA256.
Source/artifact hashes:

- Joint implementation: `426a80f8194945a54ded0d8654ba3990a42a20c3769f5156cb611d1b8f2686a5`.
- Runner: `4db9e8a7bcd91cc323def5ca388550b98d3f8777b56c1a061d537aad92379b20`.
- Shared validator: `54b744feff90596bb897de5a90213d61fd215144eb24bd159553a8e9d4b51adf`.
- Joint tests: `25dcc4b72db8ec80566297ff30efde5b0e2a06e71d9c75a54d039daaa0633316`.
- Gate result: `619a8f38de777db2f64c9b459a52c718117637af5e61b5c648995cf4b90eb24e`.
- Matched harness: `a3732cf88840cb3cf28a072be46763370210fd3b031bb048e70cc339715cc251`.
- Full pilot wrapper: `ac20a4f6326a41cddc5268c161b0998739868e96a58e5c2c923e320b6ac9ded1`.

Commands executed in WSL (generated cases only):

```bash
PYTHONPATH=src:experiments:tests python3 -m unittest test_joint_frontier_consensus test_supported_unitig_joins test_saved_break_review test_exact_string_graph test_evaluation_provenance test_unitig_provenance test_quality_pre_layout test_controlled_assembly -v
PYTHONPATH=src:experiments python3 experiments/joint_frontier_validation.py > results/joint-frontier-frozen-20261012-v1.jsonl
PYTHONPATH=src:experiments:tests python3 -m unittest test_joint_frontier_consensus -v
PYTHONPATH=src:experiments:tests python3 -m unittest test_matched_fastq_benchmark -v
bash -n experiments/run_bsub_joint_frontier.sh
```

**Current checkpoint: await the user-run full clean/damaged pilot.** The opt-in
`joint_frontier` arm is isolated from production. The runner compares fresh
supported-join and joint-frontier arms on identical 270,348-read inputs/profiles,
with the same QUAST reference/options, resource limits and complete partitions:

```bash
cd /mnt/e/Projects/anvaya
/usr/bin/time -v bash experiments/run_bsub_joint_frontier.sh
```

Outputs: `results/bsub168-5x-joint-frontier-{clean,damaged}-v1`. Those directories
were absent during verification; the wrapper refuses reuse. Inspect overall
N50/NGA50, >=1 kb bases, recovered reference sequence, duplication, accuracy and
raw ancestry together; supported-only N50 and zero QUAST misassemblies cannot
establish success. Retain the private-origin/event audit for changed outputs.
Do not declare a substantial benefit or production readiness from this small
development activation. Full checkpoint, independent validation and integration
remain unchecked; do not open another algorithm variant while waiting.

### Implementer findings — Codex — 2026-10-12 — bounded break review completed

Implemented `experiments/saved_break_review.py` and 10 generated controls in
`tests/test_saved_break_review.py`. Executed the fixed 256-end sample on saved
post-join outputs only. Original FASTQs were not opened and no assembler was
executed. The existing end-anchor index/identity rules and damage overlap gate
are reused. Source/profile/reference hashes match the saved run manifests;
origins/events match the generation manifest. Full ancestry retains all 270,348
raw IDs in both arms. Globally unique eligible counts are 240,235 clean and
195,573 damaged, matching saved provenance; every eligible offset/orientation
matches its unique ancestry row. Saved partitions have disjoint, complete IDs
and sequences matching the saved pre-consensus output.

| Condition / sampled stratum | All population ends | Sample ends | Indexed competitors share a prefix | Prefix has >=3 distinct raw Q20 observations and posterior >=0.99 | All pair overlap gates pass among these opportunities | All aggregate overlap gates pass among these opportunities |
|---|---:|---:|---:|---:|---:|---:|
| Clean / supported | 39,936 | 64 | 12 | 8 | 8 | 8 |
| Clean / unresolved | 42,258 | 64 | 10 | 7 | 6 | 6 |
| Damaged / supported | 56,342 | 64 | 28 | 18 | 10 | 16 |
| Damaged / unresolved | 164,172 | 64 | 25 | 14 | 4 | 5 |

Weighted by actual stratum sizes, raw-supported shared-prefix opportunities occur
at 11.70% of clean ends and 23.47% of damaged ends in this descriptive sample.
Clean prefixes span 2–35 bases (205 summed sampled prefix bases); damaged prefixes
span 1–53 (644 summed bases). These sums include correlated ends and possible
duplicate reference coverage: they are not new assembled bases or N50 predictions.
The first-base divergence case remains a negative result. No sampled source
query hits the occurrence cap. The single-origin proxy leaves three damaged
sample ends unresolved; none is replaced. Across entire saved output, 791 clean
and 2,308 damaged contigs lack a single valid unanimous ancestry transform.
This restriction is an evaluation limitation, not proof that those contigs are
wrong; the full ancestry/event evaluator is still required for assembly gates.

There are 98 clean expected directed coordinate pairs: 75 selected by the index,
16 RY-rejected and 7 with no anchor vote. Damaged has 198: 170 selected,
17 RY-rejected and 11 with no anchor vote. Source ends with a proxy continuation
but no indexed proper dovetail number 15 clean / 14 damaged. Other source ends
have no qualifying continuation in this restricted proxy; do not infer biological
impossibility or lack of coverage. Candidate decisions are correlated: the
265 damaged provisional pairs include 152 `insufficient_molecules`, 97 exact,
12 damage-compatible, 3 low-quality and 1 internal/non-directional rejections.
These are local trace counts, not a complete global bottleneck decomposition.

All 15 clean opportunity prefixes match their unique-origin expected extension.
Of 32 damaged opportunities, 29 match and 3 have unresolved source origins.
No known-origin prefix disagrees in this small sample. This apparent agreement
is not 100% assembly accuracy: origins/qualities are idealized, contexts are
conditional, most extension lengths are short, and no join/ownership decision
has been validated. Some existing source sequences contain errors; copying a
correct extending prefix does not repair them or demonstrate a correct contig.

Seven damaged opportunities with at least one failed pair overlap pass all
overlap gates when raw observations from the candidate neighborhood are combined.
The same Q20/three-ID/three-distinct-string/posterior rules are retained. This
does not discard a competing sequence or change its offset. Conversely, combined
evidence leaves other overlaps unresolved or contradicts a pair-level call;
there is no universal rescue. Fourteen damaged opportunities pass all pairwise
gates already, yet their multiple successor proposals prevent unique-end joining.
This is direct evidence for testing a local multi-candidate mechanism, rather
than another ordering variant. It does not authorize weakening support gates.

Representative traces are preserved in
`results/saved-break-review-cases-20261012-v1.json` (8 cases, selected by first
matching type within the already frozen sample; no denominator replacement).
Clean `unitig_3726` left has 13 supported prefix bases despite two exact candidate
overlaps; its source itself is not exact. Damaged `unitig_5424` right has 30
supported prefix bases: one pair is insufficient, aggregate evidence accepts
its damage-compatible overlap, and the source/prefix agree with private truth.
Negative representatives retain unsupported prefixes, missed coordinate
continuations and unresolved origins. They are consumed development artifacts.
Candidate sequences and original physical observation coordinates are included.

Final report: `results/saved-break-review-20261012-v3.json`. Earlier `-v1` is the
failed initial header-parsing run; `-v2` has the same corrected sample but omits
the later origin/aggregate labels. No sample/threshold changes followed results.
The report contains every sampled end, candidate/gate outcome, source hashes and
limitations. Hashes:

- Investigator: `9cc89ac4291736da777b085ae487b25280676a24e6a2c83dabc2c21f56c9ba02`.
- Tests: `6369a31616929168a6a91c0396ece085fefd76983628df7b43cb1ad24e92dd95`.
- Final report: `a3e8d42d63cca0a153c457d35939d657fbb30dde3f92defcc1aedb090b2aedb9`.
- Representative artifact: `18f7c0c4a68788f2941a9f2c6a055114f0edca8a3cf6889b4dbd4c3026e2969c`.

Verification: **16 tests passed** (10 new investigator controls + 6 existing
supported-join tests). New generated seeds 2026101202–2026101204 are consumed
development, not independent validation. A three-candidate control supplies a
30-base shared prefix with three distinct raw observations, and loses support
when one original observation is removed. Combined overlap evidence recovers
a generated terminal-damage pair while an opposing internal donor still vetoes
it. Reverse geometry, containment exclusion, duplicate/ambiguous votes, Q10
exclusion, frozen sampling, private error reconstruction and origin ambiguity
are tested. Two initial issues were corrected: an opposing-allele control
accidentally used reverse-complement duplicate strings, and FASTA descriptions
were mistakenly included in IDs. Correcting these did not alter thresholds.
Streaming CSV uses the standard library; bounded assembly FASTA uses the repo's
existing reader. Biopython is absent from system WSL Python; no dependency was
installed and no new FASTA parser was invented. `git diff --check` passed.

Commands actually executed, in WSL from `/mnt/e/Projects/anvaya`:

```bash
PYTHONPATH=src:experiments:tests python3 -m unittest test_saved_break_review test_supported_unitig_joins -v
PYTHONPATH=src:experiments python3 experiments/saved_break_review.py > results/saved-break-review-20261012-v3.json
PYTHONPATH=src:experiments python3 results/export-break-review-cases-20261012.py
```

**Phase 1 gate:** investigation and investigator verification complete; recurring
opportunities exist in both conditions. **Assembly safety/benefit gate:** not
tested by this review; N50 is unchanged. Production, the previous join rule and
cohort outputs were not modified; nothing staged/committed/pushed.

**Next permitted phase:** one isolated context-aware, multi-candidate extension
implementation using joint immutable raw evidence. Start with clean-read shared
frontiers, then terminal damage through the existing likelihood/gates. A candidate
must keep alternatives visible, reject incompatible placement/allele contexts,
count each molecule once, and stop where support/divergence becomes unresolved.
Whole-layout geometry, source corrections, all ancestry and output ownership
must be checked together. Merely appending copied prefixes to many overlapping
parents is insufficient: duplication, correctly recovered coordinates and all
output partitions must be evaluated alongside N50/NGA50. Never use private
origins/reference or these reconstruction artifacts inside assembly.

Use generated controls for the measured failure types and adversarial contexts,
then the consumed 48-case regression ladder with complete ancestry/event scoring.
Require zero incremental lost-correct/new-wrong/new-discordant/extra-mosaic
coordinates at layout and consensus plus a real continuity benefit on unmodified
damaged development cases. Preserve and disclose inherited promotion failures.
If this gate passes, expose exactly one isolated matched arm and provide verified
clean/damaged full FASTQ commands to the user; await those results before another
mechanism. Failed safety or absent benefit stops this candidate. Do not restart
the two stopped ordering/branch experiments or open another diagnostic phase.
Independent validation and production integration remain unchecked.

### Active experiment contract — 2026-10-12 — supported open-fork ordering

The user authorizes a new review/implementation decision after the stopped exact
branch trial. Test open forks where several candidates describe one ordered
extension path. Discover candidates with the existing frozen DNA/RY index and
raw-molecule damage gate. A supported direct edge stops competing only if a
supported two-edge path has identical endpoints, total displacement and whole
corrected spelling. Unsupported or sequence/offset-disagreeing alternatives stay
competitors. Only single-offset, uncapped proposals can justify ordering; never
discard competing placements. Bounds: 100 two-step comparisons per edge and
10,000 spelled bases. One discovery/order/assembly pass; no iterative correction,
tip deletion, containment patch, reference-guided joining or production change.

Reuse existing whole-component allele/coordinate checks and ancestry projection.
Extract helpers from the prior join implementation solely to share those gates;
verify that prior join behavior is unchanged against its saved 48-case results.
Test indexed synthetic open forks, reverse complements/order, distinct molecules,
zero profiles, internal variants and divergent extensions. Then run the same
48 consumed cases, retaining quality-exact/production/raw-exact comparisons.
The incremental comparator is the existing supported-join route. Require zero
lost-correct, new wrong/discordant coordinates or extra mosaics at layout and
consensus, plus exact-origin continuity benefit in an unmodified damaged ladder
case. A designed positive fixture alone is insufficient. Failed safety or absent
benefit stops the rule without threshold/seed variants. Only after an incremental
pass expose an isolated matched FASTQ arm for the user; inherited promotion
failures remain disclosed and block production. Real-data target is >=20% gains
in overall N50/NGA50 with preserved recovery/accuracy, not a guaranteed result.

Literature: [CarpeDeam's multi-candidate extension consensus](https://link.springer.com/article/10.1186/s13059-025-03839-5)
motivates distinguishing redundant candidates from divergent extensions. This
trial uses exact path equivalence after independently supported damage calls;
it does not copy CarpeDeam's engine or consensus thresholds. It is an Anvaya
hypothesis. The original exact core already reduces exact read-level edges;
the new operation acts on subsequently discovered damage-compatible unitig
proposals, before the prior strict unique-end selection.

### Implementer findings — Codex — 2026-10-12 — open-fork ordering stopped

Implemented the isolated ordering primitive in
`experiments/ordered_unitig_extensions.py`. It reuses frozen candidate discovery,
the raw-position damage likelihood, independent-ID/distinct-sequence support,
strict unique-end selection, whole-component validation and raw projection.
`supported_unitig_joins.py` exposes discovery/assembly helpers for this reuse;
the default `join()` route retains its original behavior. Ordering removes a
competitor only if a supported two-edge path matches the direct path's complete
corrected sequence and displacement. Every endpoint correction is explicitly
checked for consistency; unsupported alternatives, alternate offsets, capped
searches and different flanks stay visible. No iterative pass, reference input,
read retirement or confidence-threshold adjustment. This is path ordering,
not a new per-base frontier-consensus implementation.

The indexed designed control exposes a genuine difference from the prior
closed-branch trial: five raw molecules produce three exact unitigs; terminal
damage creates A->B, A->C and B->C supported proposals. The previous join selects
zero edges because of the fork. Ordering proves A->C redundant and selects two
joins, recovering the correct 160 bp sequence with all five raw molecules and
physical placements retained. The control's N50 is 90->160. Reverse complements
and reversed input order recover identical sequence. This deliberately designed
fixture is consumed development evidence, not validation of a cohort gain.

The unchanged 48-case ladder does **not** reproduce a benefit. Across the ladder,
2,424 physical redundant proposals are proven (224 clean / 2,200 damaged), yet
accepted joins, N50, contig counts and longest exact-origin output all remain
unchanged. There are 342 clean and 2,976 damaged residual competing-end decisions
after ordering. These are correlated search counts; they do not prove biological
ambiguity, absent coverage or independence of candidates. They demonstrate that
this bounded ordering rule alone does not clear the extension gates in these
cases. Do not increase the path length/bounds or prune unsupported alternatives
to manufacture activation.

Both full layout and full consensus evaluation results, including ancestry
evidence and coordinate states, equal the prior supported-join route in all
48 cases. Incremental safety conditions pass 48/48, historical baseline checks
pass 48/48, but benefit cases are zero. Both declared incremental and promotion
gates are false. Inherited promotion failures remain (10/48 pass all baseline
comparisons). The rule is stopped; no public FASTQ benchmark arm is added and
no full dataset run is requested. This null is specific to the bounded rule and
fixed development cases, not proof of a biological assembly limit.

Results: `results/ordered-extensions-frozen-20261012-v1.jsonl` and final `-v2.jsonl`.
The runner fingerprints the historical `supported-unitig-joins-frozen-20261002-v3`
artifact and asserts that production/raw-exact/quality-exact/supported-join
outputs and the old join audit match it case by case. Final source hashes are
in the manifest. Source SHA256: ordering
`b0d11f919d097bd05925d0f35fad684bb95bdbf875ae4f1e7352c96932539648`;
runner `0bd9a2e7bd35a1dcba73d604024c971c2df3894c695523146757ba82325c1f7d`;
shared join `47338d9a381709e07cf242c2ab44098bb387304f7850d19277e5fd22fa77f2bd`;
shared validation `424e4be2cf92b6521650b3e101fa85c757545e1efb43400b8948b042825ed794`;
new tests `8f41e417cb45124b3817bbb508a451fe3de63609bcfde3555994565889eb9b27`.
The old join source hash was `40493e4934b26db6e49425ba6ba13f702b4d0a0f36c29f739cbb13443254440d`;
behavioral equality is checked rather than silently treating the hashes as equal.

Verification: 58 tests passed (6 new ordering tests, 6 previous join controls,
13 exact-core, 3 evaluation-ancestry, 3 provenance, 4 quality, 14 controlled
evaluation and 9 matched-harness tests). Controls cover indexed damage-fork
recovery, immutable evidence, geometry/order, zero profile, insufficient distinct
molecules, unsupported internal variants, divergent tails and contradictory
correction histories. Harness tests execute only small generated FASTQs.
`git diff --check` passed. Exact-core and production source hashes remain
`576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e` and
`26232f4c0e3b1268ce7e94eca498a6eb8466f6c454bc7e8b41b006bf81a8f891`.

Commands executed in WSL:

```bash
PYTHONPATH=src:experiments:tests python3 -m unittest test_ordered_unitig_extensions test_supported_unitig_joins test_exact_string_graph test_evaluation_provenance test_unitig_provenance test_quality_pre_layout test_controlled_assembly test_matched_fastq_benchmark -v
PYTHONPATH=src:experiments python3 experiments/ordered_extension_validation.py > results/ordered-extensions-frozen-20261012-v2.jsonl
```

Next permitted action is a new review decision about the raw evidence needed
to resolve remaining extension competitors. These results rule out exact-path
deduplication and this two-step ordering rule as sufficient N50 solutions on
the ladder. They do not authorize another ordering variant, deletion of evidence,
weaker uniqueness/molecule gates, or another correction loop. A per-base
extension-consensus mechanism would be a separate design and must preserve
alternative contexts and pass explicit accuracy/benefit checks. Nothing staged,
committed or pushed; unrelated workspace changes are preserved. The prototype's
substantial N50 milestone remains unachieved.

### Active experiment contract — 2026-10-02 — exact branch reconciliation

The user's subsequent approval authorizes the proposed bounded branch trial;
the supported-join contract and checkpoint below are historical evidence, not
permission for more join passes. First finish the two saved repeat-context
reviews with the existing complete-ancestry/event evaluator. Then implement one
isolated contraction of closed, coordinate-consistent branches spelling exactly
the same sequence, before unitig extraction. Bounds are 64 oriented nodes and
5000 spelled bases per branch. Outside connections at interior nodes or at the
exit's incoming side abstain; cycles, differing coordinates or differing bases
abstain. Keep immutable raw records and project every ancestry placement through
the contraction, including reverse complements. No allele correction, tip
deletion, containment change, support-threshold change or production integration.

Run generated positive/negative geometry and evidence tests, then the fixed
48-case ladder (199001/199002; unique/repeat/strains; depths 2/5/10/20;
clean 0/0 and damaged 0.25/0.002). Compare layout and raw consensus against
quality-exact using the repaired evaluator. Require zero lost-correct, new
incorrect/discordant coordinates or extra mosaics. Retain production/raw-exact
comparisons and their inherited failures. Require an exact-origin continuity
gain in at least one unmodified clean ladder case before a FASTQ checkpoint;
a handcrafted positive test alone does not meet the benefit gate. If clean
benefit is absent, stop this mechanism and do not add a damage variant or
benchmark a known no-op. The proposed matched-data target remains >=20% gains
in overall N50 and NGA50 with preserved recovery/accuracy; it is an engineering
target, not a literature prediction. User alone runs full FASTQs when warranted.

Literature basis: [SGA's closed branch processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/)
motivates the region boundary checks. Its 95% sequence-similarity bubble rule
is not adopted. Anvaya's exact spelling/coordinate test and immutable ancestry
projection are an unvalidated conservative adaptation. Existing exact
containment removal and transitive reduction may already remove every eligible
branch; measure this possibility rather than promise an N50 improvement.

### Implementer findings — Codex — 2026-10-02 — branch trial stopped

The declared clean-benefit gate failed. This exact-only mechanism is parked;
there is no active permission to add a damage variant, increase bounds or run
the full FASTQ checkpoint for it. The earlier recommendation was premature:
existing containment removal/transitive reduction already resolves the indexed
positive example, and the frozen ladder supplies no eligible identical branch.
This is a null for this rule and these fixtures, not a biological assembly limit.

First completed the outstanding saved-context review using
`results/review-supported-joins-context-20261002.py` and
`results/review-supported-joins-context-20261002-v2.json`. The script streams
saved output/provenance, origins and events; it never opens FASTQ or executes
assembly. It reconstructs only the selected pilot observations for the existing
evaluator. All physical/contig/reference positions are 0-based and intervals
half-open. The reference is a confirmed 4.2 Mb single record. Event recovery
undoes the generator's known shared sequencing-error shift before reconstructing
injected damage; these remain private evaluation data.

Both changed outputs match one damage-event-compatible candidate origin:
`unitig_87705` has one residual damage-supported mismatch and `unitig_108664`
has two. Comparing each with its two saved pre-join parents yields zero
lost-correct, new-incorrect/discordant coordinates or extra diagnostic mosaics
under the existing evaluator. The three changed bases all gain reference
agreement: position 69 T->C in 87705, and positions 167 T->C / 201 A->G in
108664 (contig-local offsets). The joins introduce no unsupported mismatch in
this bounded review. Competing ancestry remains visible; unique compatible
sequence is not proof of unique biological provenance. This does not complete
a truth audit of all 3,085 joins or promote the existing candidate. The previous
restricted-coordinate flags must not be presented as proven new editing errors.

Implemented `experiments/exact_branch_reconciliation.py`: one bounded scan of
closed exact branches, whole-region coordinate/base consistency, immutable raw
evidence remapping, reverse-complement exterior-edge composition and unitig
re-extraction. No sequence is corrected. Closed regions contract only when
every path has compatible spelling and no interior/exit incoming edge leads
from outside. All original ancestry maps onto the derived region; mirror
geometry and all exterior overlaps are checked. No containment changes or
production calls. This is an isolated tested experiment, not a CLI feature.

`experiments/exact_branch_validation.py` evaluates the same 48 consumed cases,
clean first, at layout and raw consensus. Results are retained in
`results/exact-branches-frozen-20261002-v1.jsonl` and final `-v2.jsonl`.
Zero contractions, zero continuity benefit cases, and unchanged N50 in all
48. Incremental safety conditions pass 48/48 because the graph is unchanged;
the final runner explicitly checks object identity and equality of the full
evaluation results, including coordinate states, in these no-op cases.
Only 10/48 pass all baseline comparisons, reflecting inherited failures.
Both incremental benefit/safety gate and promotion gate are **false**.
Clean scans report 47 dead ends, 102 outside-predecessor-or-cycle abstentions
and one node-limit abstention. Damaged scans report 430 dead ends, 589
outside-predecessor-or-cycle, one outside-predecessor and two sequence
disagreements. These correlated local scans are not distinct biological causes.
No bounds were changed to obtain activation.

Verification: 43 tests passed (6 new branch controls, 13 exact-core tests,
3 evaluation-ancestry, 3 unitig-provenance, 4 quality-correction and 14
controlled-evaluation tests). The artificial closed-diamond control contracts
and extends a correct 280 bp region with all raw molecules retained. The same
reads through the complete indexed graph already form one unitig, so that
manufactured control cannot establish assembly benefit. Controls also preserve
real alternative alleles, abstain on outside predecessors/dead ends and
inconsistent coordinates, and check reverse complements/input order.
Two initial negative controls failed because one allowed a larger legitimate
closed region and the other altered only one orientation of a bidirected edge.
The fixtures were corrected to express the intended invalid contexts; the
contraction algorithm and frozen thresholds were unchanged.

Executed commands (WSL, small generated tests / saved metadata only):

```bash
PYTHONPATH=src:experiments python3 results/review-supported-joins-context-20261002.py > results/review-supported-joins-context-20261002-v2.json
PYTHONPATH=src:experiments:tests python3 -m unittest test_exact_branch_reconciliation test_exact_string_graph test_evaluation_provenance test_unitig_provenance test_quality_pre_layout test_controlled_assembly -v
PYTHONPATH=src:experiments python3 experiments/exact_branch_validation.py > results/exact-branches-frozen-20261002-v2.jsonl
```

Source SHA256: reconciliation
`2cf2250606224322ee4671d9318a331481702691e4b7d5b6880d1827904b5b50`;
validation `c6ff10f24a8218449660b6440091b4c8f05e45828b2fd11702f100bf56703aea`;
tests `8fd2cb1363bdc6872f326c1f172d8c6155068ab4dd28c3ca5c8aa3bc7b32577d`;
saved-context review `82fd5f7d4fe7e71dfafc3ecc67a72562a898ce09c32678eab99d69bce5b06667`.
The manifest records all source fingerprints. Exact-core and production hashes
remain respectively `576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e`
and `26232f4c0e3b1268ce7e94eca498a6eb8466f6c454bc7e8b41b006bf81a8f891`.
No full FASTQ execution, public benchmark-arm addition, staging or commit.

Next review must address genuinely different/open extension contexts rather
than duplicate exact paths. SGA's sequence-similarity rule and CarpeDeam's
multi-candidate extension consensus are literature context, not authorization
to delete tips, collapse variants, weaken gates or start another correction
pass. A new review decision and explicit accuracy/benefit criteria are required
before another mechanism. No user dataset command is needed for this stopped
trial. The measured supported-join checkpoint remains the current research
baseline; the substantial N50 milestone is still unachieved.

### Active experiment contract — 2026-10-02 — supported unitig joins

One isolated pass after quality-supported exact layout: propose proper unitig
dovetails, require a unique eligible option at both physical ends, and score
terminal mismatches from uniquely placed immutable raw molecules. At least three
distinct molecule IDs and distinct raw sequences must support each changed site;
all high-quality observations must fit one supplied damage direction, with
conditional posterior >=0.99. Internal conflicting alleles veto a join. Capped
searches, alternate offsets, inconsistent coordinates and cycles abstain. Verify
all overlaps again after composing proposed corrections across each whole path.
Preserve full raw ancestry separately from consensus eligibility; no read
retirement, iterative normalization, comparator engine or production changes.

Frozen incremental gate: no lost correct coordinate, new incorrect/discordant
coordinate or extra diagnostic mosaic versus quality-exact at either layout or
consensus; at least one increased exact-origin continuity in a damaged case.
Also report the unchanged production/raw-exact promotion comparisons on all 48
consumed cases, with the repaired ancestry evaluator. Inherited failures still
block promotion. One matched user-run FASTQ checkpoint follows operational
verification; any failed synthetic gates must be disclosed. No seed replacement,
threshold sweep or second mechanism before review of those results.

### Implementer findings — Codex — 2026-10-02 — supported joins matched checkpoint

The matched checkpoint above is complete; do not rerun it or begin an iterative
join/threshold variant. Both user-run assembly workers and QUAST evaluations
returned zero. Input/profile/reference/tool hashes and the quality-correction,
exact-core and production source hashes match the saved quality-exact baselines.
The shared harness hash changed to expose the new opt-in worker. The join source
hash matches the frozen ladder:
`40493e4934b26db6e49425ba6ba13f702b4d0a0f36c29f739cbb13443254440d`.

| Condition / arm | All N50 | Supported N50 | NGA50 | Longest | Bases >=1000 | Genome fraction (%) | Mismatches / 100 kbp |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Clean / quality exact | 214 | 295 | 333 | 1543 | 56320 | 97.932 | 174.05 |
| Clean / supported joins | 214 | 295 | 333 | 1543 | 56344 | 97.934 | 174.12 |
| Damaged / quality exact | 137 | 183 | 202 | 664 | 0 | 98.188 | 135.74 |
| Damaged / supported joins | 139 | 193 | 212 | 870 | 0 | 98.221 | 137.56 |

Damaged all-output N50 improves 1.46%, supported N50 5.46%, longest 31.02%,
and bases >=500 increase 18,662->40,369. Duplication decreases 2.954->2.918.
These are modest connectivity gains, not the substantial N50 milestone. There
are still no damaged contigs >=1000 bp. Clean contiguity is effectively unchanged.
The higher QUAST mismatch rate does not prove new incorrect corrections: aligned
sequence sets and duplication differ. Zero detected misassemblies in both runs
does not certify accuracy. This remains an idealized simulated pilot, not an
empirical ancient library or independent biological replicate.

Clean accepts 24 physical joins and reduces 41,121->41,097 outputs. Damaged
accepts 3,085 and reduces 113,342->110,257. Count changes match joins exactly.
Damaged supported/unresolved outputs contain 5,055,706 + 8,356,285 = 13,411,991
bases; clean 5,009,976 + 2,056,733 = 7,066,709. Both partition counts also sum
to all outputs. Raw ancestry accounts for every one of the 270,348 reads;
damaged unique/ambiguous placements are 195,573/74,775, versus 194,902/75,446.
Both consensus stages change zero additional bases. Search diagnostics report
179,467 insufficient-molecule decisions and 82,441 competing-end abstentions
in damaged input. These correlated candidate counts do not measure distinct
biological barriers or establish which gate should change.

Saved-output audit: `results/supported-joins-saved-output-audit-20261002.py`
streams output FASTA/provenance and private origin metadata, without opening
FASTQ or running assembly. Intervals are 0-based and half-open. It verifies raw
IDs, placement bounds, output membership, counts and fingerprints. The 4.2 Mb
reference and fixed origin metadata are explicitly loaded; output/provenance
records are streamed. The audit stays ignored alongside its results.
Using only unanimous ancestry transforms, clean has no coordinate changes;
damaged has 3,473 newly concordant-correct coordinates, 280 formerly correct
coordinates becoming unresolved, and six previously discordant coordinates
becoming concordant-incorrect. No formerly concordant-correct coordinate becomes
incorrect in this restricted audit. Do not call the 280 positions sequence
deletions or the six positions newly introduced erroneous edits.

The longest damaged output, `unitig_57247`, has one mismatch at its unanimous
origin; longest exact unanimous-origin output improves 664->744 bp. Seven changed
outputs have multiple ancestry transforms. Five match one of their candidate
reference sequences exactly; the remaining two are `unitig_87705` (170 bp,
candidate mismatch counts 1/83) and `unitig_108664` (301 bp, 2/105). Therefore
withholding all ambiguous ancestry from coordinate evaluation would repeat the
previous accounting mistake. This restricted audit cannot replace the repaired
frozen evaluator or establish loss of a correct sequence.

Cross-checking with the existing evaluator's single-exact-candidate origin rule
reduces those damaged flags to 61 formerly correct coordinates losing that
status, two newly concordant-incorrect and one newly discordant, alongside 3,526
newly concordant-correct. Clean deltas remain zero. This second audit still omits
the evaluator's injected-damage-event origin resolution, so these are review
flags, not a full-cohort promotion verdict. Final artifact:
`results/supported-joins-saved-output-audit-20261002-v4.json`; audit source SHA256
`b75aa570dbbefd8581ae3cd0f29809e68a89a6cc7da893c8d9b7f78b8e378d47`.

Decision / permitted next increment: retain the fixed joining candidate as
research-only because the matched cohort shows a modest damaged connectivity
benefit. Perform one bounded correctness review of `unitig_87705` and
`unitig_108664` using saved ancestry and private event evidence, including their
pre-join contexts and the repaired evaluator's origin-resolution rules. First
distinguish ambiguous origin accounting, inherited raw errors and an actual
incorrect join/correction. If this reveals a new algorithm error, preserve it
as a small generated regression before making one surgical fix and rerun the
unchanged frozen gate. If it is accounting only, fix evaluation without claiming
an assembly gain. Do not loosen support/uniqueness gates, add iterative joining,
hide unresolved output or start another correction variant. No new user FASTQ
command is required before that review. Overall promotion remains blocked by
the inherited synthetic failures regardless of these modest gains.

Production remains unchanged; inherited synthetic promotion failures remain.
No new algorithm, full FASTQ execution by the agent, staging or commit. No unit
tests were rerun for this results-only review; saved-output audit assertions
were actually executed. Existing 48/48 incremental and 10/48 overall synthetic
results remain separate from this full-cohort checkpoint.

### Implementer findings — Codex — 2026-10-02 — supported unitig joins

Implemented `experiments/supported_unitig_joins.py`, one pass on completed
quality-exact unitigs. End anchors discover proper dovetails; every reported
eligible candidate remains a competitor, including candidates whose allele gate
fails. Only mutually unique ends can join. Occurrence-capped searches abstain.
The existing raw-position damage likelihood and three-molecule posterior gate
are reused without changing their thresholds. Sequence-identical votes cannot
supply three distinct sequences. Raw observations and qualities are retained.

Corrections are composed onto derived unitig bases, then every selected overlap
is verified across the whole linear component. Conflicting assignments,
inconsistent coordinates and cycles are rejected. All raw ancestry placements
are composed through reverse complements and offsets into the merged layout;
only a globally unique placement supplies a consensus vote. Unjoined sequences
remain in output. Neither original string graph nor production was modified.
The bounded index cannot certify repeat-origin uniqueness, distinct FASTQ IDs
do not establish PCR independence, and likelihood posteriors remain conditional
on the supplied damage/error model. These are prototype safeguards, not proofs
that repeats or strain mixtures are solved.

The incremental frozen gate passes: 48/48 cases introduce no lost-correct,
new-incorrect, new-discordant coordinate or extra diagnostic mosaic versus
quality-exact at both stages. Four physical joins were accepted across the
ladder. Seed 199001, strain panel, depth 20, damage 0.25/error 0.002 improves
longest exact-origin contig 339->539 bp and discordant coordinates 111->110;
N50 remains 208. Only one case improves longest exact-origin continuity. This
does not establish substantial N50 improvement. **Promotion still fails**:
10/48 pass all baseline comparisons; inherited raw-exact/production failures
remain visible. No thresholds, seeds or evaluation rules changed.

Results are preserved in `results/supported-unitig-joins-frozen-20261002-v1.jsonl`
and subsequent source-hash runs, with `-v3` recording the final code. The validation runner adds an explicit
`quality_exact` incremental comparison while retaining production/raw-exact
promotion criteria. It reuses the corrected complete-ancestry evaluator. The
matched harness exposes an opt-in `--arms supported_joins` worker, fingerprints
the new module, and writes joins/abstentions and placement diagnostics. Existing
default arms retain their previous meaning. No hidden comparator execution.
Query IDs are allocated once and accepted links are indexed by source, avoiding
quadratic bookkeeping across many isolated unitigs; search limits remain frozen.

Verification: 54 tests passed: 6 join controls, 9 matched harness tests,
13 exact-core tests, 3 evaluation ancestry tests, 3 provenance tests, 4 quality
controls, 2 historical production recovery tests and 14 controlled-evaluation
tests. Tests cover a terminal-damage join, two joins on one path, reverse
complements, input order, immutable raw evidence, duplicate molecule/sequence
support, zero profiles, internal substitutions and competing target contexts.
The 48-case ladder completed. No full FASTQ was run by the agent. No staging,
commit or production integration.

Literature: [CarpeDeam's peer-reviewed assembly method](https://pmc.ncbi.nlm.nih.gov/articles/PMC12557918/)
uses damage-aware overlap extension. This experiment tests explicit raw molecule
coordinates, mutually unique unitig ends and whole-path consistency, with Anvaya
performing its own assembly. It does not copy comparator output or assume that
CarpeDeam's benchmark performance proves the candidate's benefit.

Permitted next step: matched user-run checkpoint on the same frozen clean and
damaged FASTQs, with the inherited failures disclosed. Compare every output
partition and reference metric with the completed quality-exact runs. Do not
start another mechanism before reviewing this checkpoint. Run in WSL:

```bash
cd /mnt/e/Projects/anvaya
for condition in clean damaged; do
  PYTHONPATH=src:experiments /usr/bin/time -v python3 experiments/matched_fastq_benchmark.py \
    --input "results/bsub168-5x-pilot-v1/input/$condition/reads.fq.gz" \
    --profile-prefix "results/bsub168-5x-pilot-v1/input/$condition/profile" \
    --output "results/bsub168-5x-supported-joins-$condition-v1" \
    --max-reads 270348 --arms supported_joins \
    --reference data/single-species/NC_000964.3.fasta \
    --metaquast /root/miniforge3/envs/quast/bin/quast.py || break
done
```

If real-data gains are absent, park the candidate without weakening the gate.
If gains appear alongside recovery losses, retain research-only status and
review their origin. A positive longest contig or aligned subset cannot override
the inherited failed promotion gate. Do not describe a heuristic null as a
biological limit or hide losses by dropping unresolved contigs.

### Implementer findings — Codex — 2026-10-02 — ancestry accounting repair

Correction to the previous interpretation: the traced unique-sequence failure
was not removal of a correct base by the graph. Seed 199001, unique panel, depth
5, damage 0.25/error 0.002, reference coordinate 1702 (0-based) remains represented
by correct output in both routes. Unchanged read 76 carries a terminal damage
observation at that coordinate. Its raw-layout ancestry spans two unitigs, making
it ineligible for a unique consensus vote. The evaluator ignored those retained
ancestry placements and marked both unitigs `missing_provenance`. After ordinary
error correction changes adjacent topology, the damaged read is a standalone
unitig and becomes evaluable. Its pre-existing alternative base makes the
coordinate discordant. This looked like new damage because the baseline evaluator
had hidden it. The trace is preserved under
`results/trace-quality-recovery-20261002.{py,jsonl}`.

`experiments/controlled_assembly.py::score` now uses the existing complete
`provenance_placements` when the pool supplies it, independently of consensus
eligibility. Candidate origins, alternate alleles and injected damage evidence
are evaluated with that ancestry. Pools without separate ancestry retain their
existing behavior. Mismatched ancestry membership is rejected. No ambiguous
placement becomes a consensus vote, no origin is selected arbitrarily, and no
reference or simulator truth enters assembly. This fixes evidence accounting;
it is not an assembly quality improvement. The new tests failed before the
repair and pass after it, including withholding every consensus vote while
keeping evaluation ancestry unchanged.

The same 48 cases and gate criteria were rerun, retaining all previous outputs.
Current results are `results/quality-pre-layout-ancestry-gate-20261002-v2.jsonl`;
the preceding run is retained, and the final manifest records the explicit
origin-accounting policy and current source hashes.
Against raw exact, 37/48 cases pass, including all 16 unique-sequence cases and
all 24 clean cases. Eleven damaged repeat/strain cases still fail. At each stage,
their summed deltas are 179 lost-correct coordinates, 43 new discordant, one new
incorrect and two extra diagnostic mosaic contigs. Compared with production,
only 10/48 pass; the complete ancestry also exposes conflicts in the exact
routes that the earlier evaluation did not resolve. Six cases improve
exact-origin continuity. **Overall promotion gate still fails.** Do not count
changes in evaluator accounting as algorithm improvements, or erase old failed
gates. Old synthetic summaries used incomplete exact-unitig origin accounting;
the historical QUAST reports are unaffected and their measured recovery deficit
remains unresolved.

Verification: 39 tests passed: 3 new ancestry regressions, 14 existing controlled
evaluation tests, 2 frozen production containment regressions, 3 provenance
tests, 4 quality candidate controls and 13 variable-length validation tests.
The 48-case ladder completed. No full FASTQ, parameter changes, graph algorithm
changes, production integration, staging or commit. Source hashes are recorded
in the new ladder manifest; its origin-accounting policy is now explicit.

This review supersedes the assumption that the selected unique failure required
a graph-retirement patch. Do not revive containment or normalization variants to
fix that accounting artifact. For the next assembly change, the unresolved
targets are repeat/allele-context safety and high-quality terminal-damage
connectivity. It must preserve competing raw evidence and pass the corrected
frozen evaluator. The quality candidate stays research-only. An empirical
damage-aware checkpoint is still needed; no N50 gain was produced by this repair
and no FASTQ rerun is required to verify it.

Literature cross-check: [Myers' string graph formulation](https://academic.oup.com/bioinformatics/article/21/suppl_2/ii79/227189)
and [FM-index string graphs](https://pmc.ncbi.nlm.nih.gov/articles/PMC2881401/)
describe containment-free topology, which does not make discarded topology nodes
independent or nonexistent biological evidence. [QUAST](https://pmc.ncbi.nlm.nih.gov/articles/PMC3624806/)
defines genome fraction through contig/reference alignments; those reports must
remain separate from private-origin coordinate accounting. These sources provide
context, not proof that Anvaya's remaining repeat/damage issues are solved.

### Implementer findings — Codex — 2026-10-02 — matched quality checkpoint

Both user-run `quality_exact` assemblies and QUAST evaluations completed. Saved
manifest hashes match the baseline FASTQs, profiles, reference and QUAST entry
point, with 270,348 reads / 21,078,051 input bases per condition. Resource and
evaluation settings match. The clean raw-exact baseline uses the identical exact
core hash `576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e`.
The historical damaged raw-exact run uses the earlier core hash
`9caf056a34e73f049d4df97671658c505deeae968a15a41ce5f3de20e5a23536`;
its comparison is historical, not an isolated causal estimate of correction.
Do not silently rerun or replace it.

| Condition / arm | All N50 | Supported N50 | NGA50 | Longest | Bases >=1000 | Genome fraction (%) | Duplication | Mismatches / 100 kbp |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Clean / raw exact | 166 | 227 | 259 | 1100 | 4117 | 98.354 | 2.286 | 319.58 |
| Clean / quality exact | 214 | 295 | 333 | 1543 | 56320 | 97.932 | 1.608 | 174.05 |
| Damaged / historical raw exact | 137 | 177 | 198 | 664 | 0 | 98.203 | 3.276 | 227.71 |
| Damaged / quality exact | 137 | 183 | 202 | 664 | 0 | 98.188 | 2.954 | 135.74 |

Clean N50 increases 28.9%, with 50 >=1000 bp contigs instead of four, but genome
fraction falls by 0.422 percentage points. Lower mismatch rates are accompanied
by different aligned sequence sets and duplication, so they do not demonstrate
paired per-site correction accuracy. All four QUAST reports have zero detected
misassemblies; this does not override missing recovery or the frozen synthetic
coordinate failures. The damaged arm shows no all-output N50 or longest-contig
gain and still produces zero >=1000 bp contigs. Neither condition passes the
declared promotion gate. The fixed, idealized pilot is not empirical aDNA
validation or an independent statistical replicate.

The candidate changes 20,284 sites in 19,225 clean reads and 14,537 sites in
13,838 damaged reads. These are audit counts, not truth-verified correction
accuracy on the full cohorts. Clean unique/ambiguous placements are
240,235 / 30,113; damaged are 194,902 / 75,446. Both sum to all input reads,
with zero missing graph placements. Unique provenance does not imply unique
biological origin or preserved reference recovery. Output partitions account for
all reported bases: clean 5,009,066 supported + 2,059,252 unresolved; damaged
5,130,123 supported + 8,456,847 unresolved. Neither partition was discarded.
Raw consensus changes zero bases in both runs.

Damaged provisional search rejects 50,717 high-quality-conflicting overlaps,
versus 1,898 in clean input. These are correlated overlap counts, not independent
biological events or proof of a unique cause. The candidate intentionally leaves
high-quality terminal damage unchanged; quality correction alone has not solved
damage-aware connectivity. Peak total-run RSS is 3,530,728 KiB clean and
3,751,288 KiB damaged; wall times 4:08.87 and 3:57.82 include evaluation.

Decision: retain this as a research candidate, leave production unchanged, and
stop correction-threshold variants. There is a measured clean-contiguity benefit,
but it comes with recovery loss, consistent with the frozen ladder where correct
repairs still cause downstream losses. The next review should authorize a bounded
graph/evidence-preservation repair using an existing failing case, first locating
the stage that loses a formerly correct coordinate. Preserve raw alternative
alleles and contexts during topology consolidation; do not restore failed
containment patches or hide losses in unresolved output. Require the same frozen
safety gate before claiming improvement. Damage-aware connectivity remains the
subsequent assembly mechanism to address, with explicit competing-allele and
repeat controls; loosening mismatch thresholds is not authorized by these results.
No new algorithm, full FASTQ execution, staging or commit was performed during
this review. No additional dataset command is needed for this checkpoint.

### Implementer findings — Codex — 2026-10-01 — quality pre-layout

`experiments/quality_pre_layout.py` implements one pass over immutable raw
observations. Only Q<=15 interior target bases can change; three distinct
canonical donor sequences with Q>=30 must agree, with conditional posterior
>=0.999 under the existing observation likelihood. Physical positions within
five bases of either end, or within the supplied profile array widths, are
withheld. Conflicting donor alleles and high-quality overlap disagreements
abstain. Duplicate sequences count once; reported alternative donor placements
are excluded. The bounded anchor sketch is not exhaustive and cannot establish
repeat-origin uniqueness or PCR independence. Uniform base prior and conditional
independence of donors are modeling assumptions; these posteriors are not
empirically calibrated confidence guarantees. Low-quality genuine variants can
still be mistaken for error when alternative supporting evidence is absent.

This follows the stage separation in [SGA](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/),
without borrowing its modern-read k-mer settings. [mapDamage2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3694634/)
supports keeping physical-end damage distinct from ordinary sequencing quality.
The candidate leaves high-quality damage untouched and supplies original
observations to raw consensus after corrected topology is constructed. Production
is unchanged. The matched harness exposes it only through `--arms quality_exact`;
defaults retain their previous meaning. Corrections, settings, donor indices,
raw placements and source hashes are written into benchmark artifacts.

Frozen gate declared before the ladder: no lost correct coordinates, new
incorrect/discordant coordinates or extra mosaics at layout or consensus against
either production or raw exact; at least one increase in exact-origin continuity.
Both consumed seeds 199001/199002, all three panels and depths 2/5/10/20 were
retained. Outputs are preserved in
`results/quality-pre-layout-frozen-20261001.jsonl` and its `-v2` truth-audit rerun.
The rerun adds evaluation-only physical-origin truth; no algorithm settings changed.

**Promotion gate failed.** Exact-origin continuity improved in 7/48 cases, but
only 15/48 passed against both baselines. Relative to raw exact, 14 cases fail:
444 lost-correct coordinates, 119 new discordant and 5 new incorrect coordinates,
summed across cases at each stage; zero extra mosaic contigs. Layout and consensus
have the same losses. Production comparisons fail in 33 cases and also include
inherited differences between the exact and production routes. Do not describe
these losses as an error-correction accuracy pass or count the two stages as
independent replicates. Unique-sequence panels also fail, so repeats are not the
only explanation.

All 748 changed observations match simulator truth; zero changed bases lose
reference agreement in this ladder. This unusually clean correction result is
explained by the fixture's idealized Q10 error labels, not independent accuracy
validation. Correct base repairs still produce downstream layout/evidence losses.
This isolates an important gap: accurate local correction alone does not ensure
safe assembly recovery. No failed seed, threshold or output partition was replaced.

Verification: 30 unit tests passed (4 candidate controls, 8 benchmark tests,
13 exact-core tests, 2 historical containment recovery tests, 3 provenance tests).
Mixed donor strands, reversed input order, immutable raw qualities, conflicting
alleles, sequence-duplicate support and low-Q terminal C>T are covered. The
historical recovery tests exercise unchanged production; the 48-case differential
ladder evaluates the candidate's additional losses. No full FASTQ was run by the
agent. No staging, commits or production integration.

Permitted next step: one isolated matched user-run checkpoint on both frozen
single-species FASTQs, preserving this failed gate. No additional algorithm
variant or threshold sweep before those results. Run in WSL:

```bash
cd /mnt/e/Projects/anvaya
for condition in clean damaged; do
  PYTHONPATH=src:experiments /usr/bin/time -v python3 experiments/matched_fastq_benchmark.py \
    --input "results/bsub168-5x-pilot-v1/input/$condition/reads.fq.gz" \
    --profile-prefix "results/bsub168-5x-pilot-v1/input/$condition/profile" \
    --output "results/bsub168-5x-quality-exact-$condition-v1" \
    --max-reads 270348 --arms quality_exact \
    --reference data/single-species/NC_000964.3.fasta \
    --metaquast /root/miniforge3/envs/quast/bin/quast.py || break
done
```

Compare with the completed raw-exact and production baselines, using NGA50,
accurate recovery, misassemblies, mismatch denominators, duplication and every
output partition. N50 alone cannot pass. If no accurate continuity benefit appears,
park this candidate. If continuity improves but recovery/accuracy losses persist,
require a new review focused on graph/evidence preservation before another
mechanism; do not relax correction or damage gates. Even positive FASTQ results
cannot override the failed synthetic promotion gate.

### Ready checkpoint: controlled single-species pilot

Clean raw-exact rerun reviewed: assembly and QUAST completed. Input, zero-damage
profiles, reference and resource/evaluation settings match the saved clean
condition. The unitig-cycle crash fix is therefore verified operationally on the
full user-run cohort. No dataset was run by the agent.

| Clean arm | All-record N50 | Supported N50 | Longest | NGA50 | Genome fraction (%) | Duplication | Mismatches / 100 kbp |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Production | 108 | 131 | 614 | 163 | 98.298 | 2.539 | 234.18 |
| Raw exact, fixed | 166 | 227 | 1100 | 259 | 98.354 | 2.286 | 319.58 |
| CarpeDeam | 699 | unavailable | 5245 | 720 | 97.469 | 1.066 | 123.17 |

Raw exact produces four >=1000 bp contigs totaling 4,117 bp, compared with
production's zero and CarpeDeam's 1,386,355 bp in that size class. Its QUAST report
contains zero detected misassemblies; CarpeDeam has 17. Different aligned subsets
and duplication preclude treating the mismatch-rate difference as a paired causal
correction result. Longer exact output does not authorize a production replacement.

Raw exact finishes in 134.54 seconds with peak RSS 3,726,460 KiB. No reads lack
graph placements, but 53,992 of 270,348 have ambiguous placements. This is not
unique recovery of every input molecule. Final raw consensus changes zero bases
and sees zero allele-conflict sites. Exact sequence agreement is required before
reads reach a shared layout, so a conflicting ordinary sequencing observation
cannot simply be recovered by repeating this consensus pass.

Decision for the next candidate: address **ordinary sequencing-error disagreement
before graph layout**, using read qualities and independent raw-molecule support.
The undamaged input still includes 0.002 substitution probability. Evidence
supports a clean-layout limitation and an inactive error-correction stage, not a
proof that ordinary errors explain the entire contiguity gap. The peer-reviewed
[SGA pipeline](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/) provides precedent
for separating error handling from subsequent string-graph assembly. Its modern
read settings or k-mer cutoffs are not calibrated for our short damaged fragments.

The proposed experiment is one immutable-raw-evidence, quality-supported pass
before topology construction, not iterative polishing, blanket mismatch tolerance,
read filtering or a revival of the rejected normalization/containment candidates.
It must abstain at unsupported or conflicting alleles, preserve repeat/molecule
contexts, and distinguish terminal damage from ordinary error. First verify it
on tiny clean/error/damage/repeat fixtures, including the frozen recovery losses;
then schedule the same frozen user-run clean/damaged FASTQs in isolated output.
Declare benefit and stop gates before implementing: improve accurate continuity
without losing previously correct/recoverable sequence or adding false joins.
Report unresolved output and known failures; no threshold tuning to these consumed
inputs or promotion based only on N50. The pilot's Q10 labels expose simulated
error positions, so success here still needs independent quality-model validation.

No further baseline/depth/comparator rerun is needed now. Production remains
unchanged; the completed exact rerun and previous failures stay intact. Nothing
was staged or committed.

User-run full pilot reviewed: all 270,348 fragments and 21,078,051 bp per
condition match the frozen generation manifest (actual depth 5.000005x).
Reference, generator and both FASTQ hashes were checked. Production and
CarpeDeam completed in both conditions; QUAST completed in both. Clean raw
exact failed with an `IndexError` in `_unitigs`, not a resource timeout. Preserve
that failure and the overall exit status 1. Damaged raw exact completed.

| Condition / arm | All-record N50 | Longest | Bases >=1000 bp | Genome fraction (%) | Duplication | Reported misassemblies |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Clean / production | 108 | 614 | 0 | 98.298 | 2.539 | 0 |
| Clean / CarpeDeam | 699 | 5245 | 1386355 | 97.469 | 1.066 | 17 |
| Damaged / production | 104 | 551 | 0 | 98.126 | 2.768 | 0 |
| Damaged / raw exact | 137 | 664 | 0 | 98.203 | 3.276 | 0 |
| Damaged / CarpeDeam | 464 | 4783 | 580870 | 96.637 | 1.128 | 12 |

Production supported-contig N50 is 131 clean and 126 damaged. QUAST NGA50 is
163/147 for production and 720/502 for CarpeDeam, respectively. Thus the
continuity gap survives reference alignment; it is not solely singleton
filtering. CarpeDeam's reported misassemblies and slightly lower genome recovery
remain costs. Zero reported misassemblies on short Anvaya outputs does not prove
safe long assembly. Reported mismatch rates (234.18/211.84 production versus
123.17/160.91 CarpeDeam per 100 kbp) cover different aligned/duplicated subsets;
do not interpret them as paired causal accuracy gains. All values come from
saved reports, not a new agent-run cohort.

The clean arm retains sequencing substitutions, but has no imposed terminal
damage. Its large gap rules out damage as the sole cause. Production records
128,474 branch-rejected physical edges out of 194,477 reduced edges, and 62,889
ambiguous containments in that condition. These point to layout/containment as
investigation targets; counts alone do not establish a globally dominant cause.
Do not start another damage correction or depth variant from these results.

Crash fix: a tiny independent three-read graph reproduces a loop returning to a
branch with a tip. The old traversal leaves its closing edge unvisited, then
incorrectly treats it as an isolated cycle and may walk into a sink. The fix
marks/spells the closing edge as part of the branch-ended unitig. The regression
checks exact sequence, all reduced-edge coverage, raw layout geometry, reversed
input order and reverse complements. Before the fix it reproduces the same
`IndexError`; afterward it passes. Thirteen exact-graph tests, three provenance
tests, two frozen containment recovery tests and seven matched-harness tests
pass (25 total). The production damage-assembly route is unchanged; no production
N50 improvement is claimed. Fixed exact-core SHA-256:
`576364ca6c3f561ff7760137d42b88dcf18b39c8c4124174c0022f8ed81e663e`.

Next user-run step is **only the missing clean raw-exact arm**, with the same
FASTQ, zero-damage profile and QUAST settings, in a fresh directory:

```bash
cd /mnt/e/Projects/anvaya
PYTHONPATH=src:experiments python3 experiments/matched_fastq_benchmark.py \
  --input results/bsub168-5x-pilot-v1/input/clean/reads.fq.gz \
  --profile-prefix results/bsub168-5x-pilot-v1/input/clean/profile \
  --output results/bsub168-5x-clean-exact-v2 \
  --max-reads 270348 --arms raw_exact \
  --reference data/single-species/NC_000964.3.fasta \
  --metaquast /root/miniforge3/envs/quast/bin/quast.py
```

Do not regenerate input or rerun successful assembly arms. Inspect the new clean
exact result against saved production and CarpeDeam before selecting a growth
change. If exact assembly extends accurately where production does not, trace
the production layout at fixed joins. If exact also fragments, inspect clean
overlap/unitig extraction and ordinary-error handling. Retain all failed
repeat-safety cases and comparator misassemblies. No full-genome FASTQ was run
by the agent, and nothing was staged or committed.

The user authorized baseline testing before further algorithm changes. The
runner is now `experiments/single_species_benchmark.py`, wrapped by
`experiments/run_single_species_benchmark.sh`. It reuses the matched harness
with explicit arm selection: production, raw exact and CarpeDeam; the rejected
constrained candidate is not run. Existing harness defaults remain compatible.

Tool inventory in the checked WSL environment: CarpeDeam and QUAST are available;
gargammel/fragSim/deamSim and SPAdes are not on the executable search path. To
avoid making dependency setup another diagnostic phase, the first checkpoint
uses a small explicit simulator adapted from the repository's existing controlled
fixtures. It is **not** a gargammel simulation, empirical aDNA dataset or biological
validation. A later independent realistic challenge still needs the published
framework or a verified empirical single-species input.

Frozen pilot: NC_000964.3, 4,215,606 bp; seed 2026100101 (development); one
linearized chromosome; independent uniform lengths 31--125 bp and starts; nominal
5x retained-fragment coverage. Arms share molecule IDs, intervals, orientation,
lengths, sequencing-error positions/substitution shifts and qualities. Damage
is imposed as C>T at the first five physical 5' positions and G>A at the last
five physical 3' positions, with rates `0.25 * 0.65**distance`. The undamaged arm
uses a zero profile. Both have ordinary substitution probability 0.002; most
bases have Q35 and simulated error positions Q10. Exposing error positions this
way is idealized and does not establish likelihood calibration. No adapters,
indels, duplicates, contamination, strains or circular-origin-spanning fragments
are simulated. All private source intervals are 0-based, half-open.

Generation streams deterministic gzip FASTQs, origins and base-event truth.
The complete versioned reference is checked by accession and length, then its
SHA-256 and all generated inputs/profiles are recorded. The reference (about
4.2 MB) is the only sequence file loaded during generation. Truth is not supplied
to assembly. Evaluation uses QUAST sequence alignments, not the private origin
table: repeat placement/short unaligned output remain limitations. Full runs
refuse to omit accuracy evaluation. Every arm retains resource limits, stderr,
exit status and source/input/tool hashes. Failed arms remain failures, and the
runner returns nonzero; no replacement seed or output-directory reuse is allowed.

Verified on generated tiny references only: four new runner tests and seven
matched-harness tests pass. They cover molecule/truth joins, reverse geometry,
reproducible gzip hashes, ordinary-error and damage events, wrong reference,
ambiguous/multiple source records, selected arms, output reuse and missing
accuracy evaluation. Both conditions additionally completed all three assembly
arms and QUAST using installed tools on a generated 2,400 bp/151-fragment fixture.
Those toy metrics are integration results, not a bacterial quality milestone.
Shell syntax passes `bash -n`. No downloaded bacterial reference or full-genome
FASTQ was executed by the agent, and production assembly code is unchanged.

Run this full checkpoint in WSL (one fresh output directory):

```bash
cd /mnt/e/Projects/anvaya
/usr/bin/time -v bash experiments/run_single_species_benchmark.sh cohort results/bsub168-5x-pilot-v1
```

The wrapper fetches the pinned reference from NCBI if absent. The full inputs
contain approximately 270,000 fragments per condition; actual counts/depth are
written in `input/generation.json`. Each assembly/evaluation process has an
1,800-second wall limit and 8,192 MiB per-process address-space limit. The latter
is not a measurement of peak RSS or an aggregate memory cap. Check each arm's
`time.txt`; no completion time or contiguity gain is promised.

Inspect `metrics.tsv`, `clean/metaquast-results/report.tsv`,
`damaged/metaquast-results/report.tsv` and the per-condition `summary.json` files.
Use N50 alongside genome recovery, aligned continuity, mismatch/indel counts,
misassemblies, duplication and unaligned output. CarpeDeam lacks an equivalent
raw-placement support partition. QUAST's minimum alignment length can leave
short output unaligned; those records remain in length/retention accounting.

Do not modify the algorithm before these user-run results arrive. If clean
Anvaya already fragments while the comparator recovers accurate long sequence,
trace clean layout/discovery first. If clean assembly works and only damage
causes the gap, trace accepted overlaps and consensus at fixed loci. If all
arms are fragmented, inspect measured overlap coverage before proposing a new
depth. Any selected change needs a declared benefit and stop gate, preserves
repeat recovery tests and is retested on this same frozen input. Prior failed
synthetic mechanisms remain rejected. No stage or commit is requested.

The user narrowed the product goal from metagenome assembly to assembly of one
bacterial species. This decision supersedes the community-wide implementation
priorities below. Earlier experiments remain historical evidence, including
their failures; narrowing scope is not a successful algorithm change.

Initial scope: one predominant strain, untreated double-stranded fragment data,
preselected single-organism input, reference-free overlap layout, and supplied
damage-profile likelihoods with immutable raw molecule evidence. Single-species
does not imply repeat-free or error-free. Community assembly, taxonomic read
recruitment, multi-strain separation, scaffolding and empirical profile inference
are deferred. Do not replace Anvaya's engine with an external assembler.

### First validation organism and source decision

Use **Bacillus subtilis subsp. subtilis strain 168**, reference accession
**NC_000964.3**, as the first benchmark organism. It is a well-characterized model
with a complete reference, rather than a fragmented community reference whose
assembly boundaries constrain evaluation. The genome supplies simulation and
evaluation truth only; Anvaya must not use it to fill gaps, order contigs or choose
overlaps. The software remains applicable to other bacterial species.
[Reference record](https://www.ncbi.nlm.nih.gov/nuccore/NC_000964.3),
[reference-genome study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2885750/).

Local inventory: the CarpeDeam archive's inspected paths contain renamed mixed
EMN001/GDN001 simulation reads and assembly outputs. The extracted EMN001
reference index contains many taxa; no verified pure-species cohort or explicit
read-origin truth table was identified. Selecting reads by mapping would add
recruitment bias and uncertainty before testing the assembler. Therefore the
first benchmark will be a defined single-organism simulation, not a relabeled
subset of the old 97,964-read community cohort. The B. subtilis reference has
not been downloaded and no new FASTQ has been generated or assembled in this
scope-setting increment.

Use the published [gargammel framework](https://pmc.ncbi.nlm.nih.gov/articles/PMC5408798/)
for realistic fragmentation/damage/sequencing challenges. Pin its version and
source genome hash before generation. CarpeDeam's published simulation methods
remain useful comparators, not evidence that a damage profile belongs to
B. subtilis: any adopted profile is an explicitly imposed synthetic condition.
An empirical single-species cohort is a later independent checkpoint, not a
claim established by simulated damage.

### Next implementation and user-run checkpoints

1. **Prepare one reproducible matched benchmark.** Freeze reference version/hash,
   seeds, fragment-length distribution, sequencing-error model and damage
   probabilities. Generate one fragment set at a nominal 5x full-genome depth;
   derive clean and damaged arms from the same molecules, positions and lengths.
   Keep origin/event truth private to evaluation with 0-based half-open genomic
   intervals. Record actual retained bases and depth after preprocessing. Preserve
   source IDs and qualities; do not count paired ends as independent molecules.
   No parameter tuning on the benchmark or replacement of failing seeds.
2. **Run the baseline before another algorithm.** The agent verifies the harness
   using tiny generated fixtures. The user runs the full FASTQ benchmark with
   production Anvaya, raw exact assembly, CarpeDeam and a conventional bacterial
   assembler where available, on identical inputs. External tools remain
   comparators. Report supported and all-record N50/auN, longest contig, bases
   >=500/1000 bp, unique recovery, errors, false joins, ambiguous repeat recovery,
   retained molecules, wall time and RSS. A 1k smoke checks execution only.
3. **Choose one measured bottleneck.** Poor clean assembly points to overlap
   discovery/layout; a clear damaged-arm deficit with a working clean baseline
   points to damage-aware edge admission or consensus. If every arm is fragmented,
   check measured overlap coverage before authorizing one nested depth increase.
   Do not infer an intrinsic contiguity limit from a null result. A benefit must
   improve accurate continuity while preserving recovery, not merely remove short
   outputs. Freeze the benefit/stop criterion before implementing the selected fix.

The existing unique/repeat clean/damaged regressions remain safety checks. In
particular, the 36-coordinate repeat loss still blocks the September 30 candidate;
single-species scope does not solve it. Multi-strain tests remain recorded as
limitations, while strain separation is not a v1 deliverable. Do not claim those
tests passed or remove their historical failures. Synthetic safety results must
accompany isolated FASTQ evaluation; a real-data gain cannot erase a known loss.

The immediate next deliverable is the pinned single-species generation and
benchmark runner, verified on small synthetic fixtures, followed by exact user-run
commands. No algorithm, runtime improvement or assembly-quality gain is claimed
by this scope decision. The older TAF016/profile and containment-guard variants
remain parked. No files were staged or committed.

## Containment design review and guarded trial (2026-09-30)

The user authorized one follow-up to the failed September 28 containment trial.
TAF016 profile acquisition is parked: only 25 deduplicated eligible molecules
survived reference mapping, insufficient for the proposed profile export. Do not
transfer EMN001's profile or lower that evidence gate.

Reproduction identified the clean-strain failure: the shared 51 bp read from
minor-strain reference 1 at **[2069, 2120)** survives as raw evidence, but its
standalone output is absorbed into a 374 bp major-strain path. That path exactly
matches reference 0 and differs from reference 1 at five sites outside the short
read. Its minor-strain recovery is therefore lost under the unchanged evaluator.
The short node has an accepted alternative overlap that the maximal parent lacks.
This is a context/ancestry loss, not deletion of the raw read or a reason to waive
the coordinate gate. All intervals here are 0-based, half-open.

The isolated candidate composes equivalent exact containment chains, then checks
each newly retired child's outgoing overlaps in both orientations. A maximal
parent must represent their target, shifted coordinates and corrected overlap
alleles; otherwise the child stays active. Existing single-placement retirement
and damage/molecule support thresholds remain unchanged. This tests a necessary
condition for containment simplification, not a proof of safety. The published
[string-graph construction method](https://pmc.ncbi.nlm.nih.gov/articles/PMC2881401/)
motivates read/overlap preservation for mixed-length inputs; our extra condition
is an Anvaya-specific hypothesis, not a published guarantee for damaged mixtures.

Measured results on the unchanged 48-case consumed-development ladder:

- Correct 129 bp terminal-damage extension recovered in both orientations;
  raw reads unchanged. The production regression remains an expected failure.
- 46 cases pass the paired coordinate gate at both layout and consensus stages.
  The clean-strain 51-base loss and the previously newly discordant bases are
  prevented. No candidate case adds incorrect coordinates or mosaic contigs.
- Two cases still fail: seed 199002, repeat panel, depth 5, damage 0 and 0.25.
  Each loses 36 previously correct coordinates at **reference 0 [1599, 1635)**.
  Clean N50 increases 167 to 173; damaged N50 stays 161. These are not acceptable
  gains. No fresh validation or actual FASTQ run was performed.

The remaining clean loss is independently reproduced: the baseline 113 bp node
has one recorded origin at [1566, 1679). Absorption into a 158 bp parent combines
raw evidence from repeat copies at [535, 693) and [1535, 1693). Both parent
placements match exactly, leaving origin unresolved. Preserving incident edges
does not preserve distinguishable molecule ancestry through a shared sequence.
The evaluator is unchanged; retention of ambiguous placements is not a recovery
pass. An overlap-preservation rule alone therefore cannot authorize retirement.

**Decision: reject the guarded candidate; production remains byte-identical to
the pre-trial snapshot.** Do not iterate this guard, tune thresholds or claim a
real-data improvement. Any next mechanism needs an explicit design decision
about retaining separate molecule/path contexts for shared nodes before output
extraction, rather than another containment-retirement condition. A real-FASTQ
test of this failed candidate would be isolated research only, requiring a new
review decision and disclosure of these failures; it cannot justify promotion.

Two new production regression tests cover the frozen minor-strain interval and
both clean/damaged repeat intervals, at layout and consensus. They pass. The 27
existing string-layout tests and two terminal-overlap controls pass; the terminal
extension requirement remains one expected failure. Nothing was staged or
committed. Local generated-input review scripts and rejected code stay ignored
under `results/`, alongside the intact historical probe.

Reproducibility hashes (SHA-256): production
`26232f4c0e3b1268ce7e94eca498a6eb8466f6c454bc7e8b41b006bf81a8f891`;
isolated candidate `results/containment-parent-guard-20260930.py`
`e3a71f3a2bcb78807a11652db86bcf766f4bf2ff1fff4ba2a94bb4438d039844`;
48-row `results/containment-parent-guard-differential-20260930.jsonl`
`ae949f3aa1afcbec167c5c7b78defa3d499dd41b607cc8cc103a9e0b5db2855a`.
Synthetic commands used, from the repository root in WSL:

```bash
PYTHONPATH=src:experiments python3 results/containment-parent-guard-validation-20260930.py
PYTHONPATH=src:experiments python3 -m unittest discover -s tests -p test_containment_recovery.py
PYTHONPATH=src:experiments python3 -m unittest discover -s tests -p test_string_layout.py
PYTHONPATH=src:experiments python3 -m unittest discover -s tests -p test_terminal_parent_overlap.py
```

The local ladder runner refuses to overwrite its existing output. Its inputs,
seeds, scorer and baseline snapshot match the September 28 runner; only the
candidate import and fresh output filename differ. These are consumed cases,
not independent validation.

## Historical decision: matched FASTQ checkpoint before further algorithms (2026-09-28)

This decision supersedes earlier blanket prohibitions on actual-FASTQ candidate
evaluation, but not the production integration gate. The user runs the datasets.
Known-failing candidates may be measured in isolated research outputs once basic
geometry/provenance unit tests pass; every report must retain their failed
synthetic results. Real-data improvement cannot erase a known synthetic failure.

Pause new correction, filtering, threshold and graph variants. Prepare one
reproducible benchmark runner with input/source/profile/tool hashes and a fresh
output directory per run. Use the existing EMN001 50k cohort first (simulated
FASTQ, matched saved comparator), followed by empirical TAF016 paired data.
Verify molecule IDs and preprocessing before choosing the empirical cohort;
sample mates together, preserve unmerged mates, and never reuse EMN001's profile
as a TAF016 estimate. No mapping-based selection may define the assembly input.

Compare input-read lengths, current production, raw exact graph, the existing
normalized plus constrained candidate, and CarpeDeam as an external comparator.
Use identical source molecules and a fixed reporting length threshold. Separate
all-record and supported-contig metrics for every applicable output; report
retained bases, singleton fraction and duplication so filtering cannot masquerade
as assembly. Reuse historical outputs only when input/configuration provenance
matches. First run a bounded operational smoke for the research runner, then
the matched cohort; do not interpret smoke N50 as an assembly-quality result.

Report N50, auN, longest contig, bases in contigs >=500 and >=1000 bp, total
output, input/read retention, runtime and memory. Where suitable references
exist, additionally report aligned-block continuity, unique recovery, mismatch
counts with denominators, indels, misassemblies and ambiguous alignments.
Empirical references are evaluation proxies, not true read origins. Without a
suitable reference, accuracy remains partially unresolved; remapping alone is
not independent proof. Hold preprocessing and profile constant within the first
comparison. A depth-response experiment is conditional on both assemblers being
fragmented, not an automatic new sweep.

Outcome decisions:

- Comparator extends accurately but Anvaya does not: inspect the read support
  for a fixed sample of comparator joins, distinguish candidate-discovery loss
  from path/extraction loss, and implement only the dominant measured cause.
- Both remain fragmented: assess overlap connectivity and a nested, molecule-
  preserving depth increase. Do not assert biological impossibility from this.
- Anvaya grows but accuracy/recovery deteriorates: reject that change; keep its
  failing cases and do not compensate by excluding singletons or unresolved bases.
- A matched candidate improves accurate continuity without recovery loss:
  repeat on the second dataset and fresh independent synthetic validation before
  considering integration. Evaluate performance per dataset, not pooled totals.

One baseline checkpoint, one evidence-backed mechanism, one matched retest.
A failed retest triggers an explicit design review, not another threshold sweep.
The next deliverable is the verified user-run benchmark harness and commands,
not another assembler algorithm. No new FASTQ run occurred during this planning
review, and no stage/commit was requested.

The runner is now `experiments/matched_fastq_benchmark.py`; the exact EMN001
commands and output interpretation are documented in
[the matched FASTQ checkpoint](matched_fastq_benchmark.md). First request the
user-run 1k operational smoke and review its results before the matched 50k
reference comparison. TAF016 remains the subsequent empirical checkpoint after
its molecule/preprocessing/profile provenance is established.

User-run EMN001 1k smoke reviewed: all four arms completed. Input N50 was 64 bp;
all three Anvaya arms emitted 994 records/59,146 bp with N50 64 bp and longest
133 bp. Their canonical sequence multisets are identical, although production
FASTA ordering/orientation differs. Each Anvaya arm has six supported contigs
(501 bp; N50 84 bp) and 988 unresolved records. The candidate detected zero
markers/links, corrected zero bases, and split zero paths; all 1,000 raw reads
retain graph placements. CarpeDeam emitted four contigs/336 bp with N50 84 bp
and longest 133 bp. Its higher all-output N50 is therefore not evidence of more
extension than Anvaya's supported subset. Accuracy was not evaluated in this
operational smoke. Proceed with the matched 50k cohort and its reference reports;
do not change thresholds or infer a biological contiguity limit from this prefix.

User-run matched 50k checkpoint reviewed: production/raw exact/constrained all
have N50 65 bp, longest 287 bp and zero bases in contigs >=500 bp. CarpeDeam has
N50 112 bp, longest 346 bp and also zero >=500 bp contigs. Supported Anvaya N50
is 101/101/102 bp, showing that much of the all-output difference reflects
record retention; CarpeDeam retains 510,650 bp versus production's 2,636,221 bp.
The constrained arm changes 911 bases during normalization, detects 326 local
phase links and projects 1,284 topology conflicts, but splits zero paths. Thus
cumulative conflict extraction is inactive on this real cohort's emitted paths.
It does not establish a growth mechanism or improved accuracy.

All four assembly arms completed. MetaQUAST's combined-reference analysis
finished and wrote its full report; the 1,800-second timeout occurred during
later contig partitioning. Preserve the incomplete overall evaluator status;
the combined-reference report remains usable. Reported mismatches/100 kbp are
749.46/762.07/777.07/1,066.74 for production/raw exact/constrained/CarpeDeam.
Aligned lengths are 1,155,232/1,167,347/1,167,456/455,125 bp. These rates apply
to different aligned subsets and do not certify causal correction accuracy.
Zero detected misassemblies on such short sequences is not a strain-safety pass.

Outcome decision: both assemblers are fragmented, activating the previously
conditional depth checkpoint. Use the existing ~100k min31 cohort once, with
unchanged algorithms, thresholds and profile, and require every current 50k
read ID, sequence and quality to survive unchanged. The benchmark now validates
this nesting before starting any arm. Six harness tests pass, including altered
bases/qualities/membership rejection and nested end-to-end synthetic execution.
The user-run `depth` mode is assembly-only: record retention and length response
are the question, while new-cohort accuracy remains explicitly unevaluated.
Do not spend another evaluator run until the depth response is inspected. Nested
cohorts are correlated and can change taxon composition; this is not a controlled
uniform per-genome coverage increase or independent validation. No further depth
sweep or correction variant is authorized by a null response. After this one
checkpoint, decide between an evidenced missed-extension mechanism and the
planned empirical TAF016 checkpoint.

User-run nested 97,964-read checkpoint reviewed (2026-09-28): all four arms
completed, and the manifest confirms unchanged IDs, sequences and qualities for
all 50,000 previous reads. All-record N50 is 70/73/75 bp for production/raw
exact/constrained; supported N50 is 107/110/112 bp. Longest sequences are
386/660/583 bp. Raw exact and constrained each emit one >=500 bp contig;
CarpeDeam emits four (564, 660, 536 and 583 bp), totaling 2,343 bp, with N50
134 bp. No arm reaches 1,000 bp. The two research-arm >=500 bp sequences have
no exact sequence or reverse-complement match among those four comparator
sequences; equal lengths do not establish the same assembly or correctness.

This is a modest input-size response, not a passing quality gate. The candidate
normalizes 5,455 bases, detects 2,362 phase links and splits four paths. It retains
graph placements for every input record, but 4,528 have ambiguous placements;
placement retention is not unique reference recovery. Its final raw consensus
changes zero bases. Normalization and extraction both differ from raw exact, so
the longest-contig reduction cannot be assigned to path splitting alone.
Assembly elapsed times are approximately 72/33/367/79 seconds for production,
raw exact, constrained and CarpeDeam. The constrained candidate remains outside
production because its synthetic coordinate-safety gate still fails.

Next decision: evaluate these saved complete outputs against the same combined
reference with QUAST, avoiding MetaQUAST's later per-reference partitioning.
Do not rerun assembly or introduce another depth/correction sweep. The verified
command is in the matched-checkpoint document. Keep the previous alignment
settings, including the 65 bp minimum alignment; short unaligned records remain
in output/recovery accounting. New-cohort accuracy is unevaluated until this
user-run evaluation completes. Then inspect the fixed four comparator contigs
>=500 bp and their raw support, using 0-based half-open placement intervals.
If they align credibly, trace missing extensions to discovery, graph reduction
or path extraction before selecting one change. If support/alignment is
ambiguous, record that outcome and move to the planned empirical checkpoint;
do not tune thresholds to force a gain. A reference alignment does not establish
strain-safe joins, and gains on this cohort cannot waive synthetic failures.

Saved-output QUAST checkpoint completed (2026-09-28): QUAST 5.3.0 finished in
17:59; zero nonfatal errors and one fragmented-reference warning. NA50 is
unavailable/69/71/133 bp for production/raw exact/constrained/CarpeDeam. Reported
mismatches per 100 kbp are 340.58/358.84/374.42/342.62, with aligned lengths
2,272,570/2,378,761/2,359,943/1,431,338 bp. Covered reference bases are
1,958,251/1,976,608/1,978,048/1,370,327. The constrained candidate adds only
1,440 covered reference bases over raw exact, loses 18,818 aligned bases and
has 300 more reported SNPs on its different aligned subset. This does not
demonstrate the required joint benefit; production promotion remains blocked.
Zero detected misassemblies does not waive the failed synthetic strain gate.

Correction to the previous evaluator description: the default QUAST ambiguity
policy here is `one`; the earlier MetaQUAST combined-reference policy was `all`.
Length and identity thresholds match, but not the full evaluation configuration.
Do not interpret between-run mismatch/coverage changes as a depth-only benefit.
All four arms within the present run share the same policy; alternative loci
still limit claims about true molecule origin.

The fixed four comparator targets have now been inspected in saved alignments.
Raw exact unitig_11791 already spans the 657 bp aligned interval of comparator
3504, with 99.85% versus 99.70% identity. Comparator 3676 aligns at only 95.30%;
5514 has two significant alternative alignments. Select 1477 as the first
bounded extension trace: it has one reported 564 bp, 100% identity alignment
to GCF_001815865.1__seq-24 at 0-based half-open [233039,233603), while Anvaya
emits shorter overlapping fragments. Identical aligned intersections of 69 and
30 bp coexist with terminal clipping in the full fragment sequences. A later
94 bp intersection has one mismatch and a 25 bp intersection falls below the
fixed overlap threshold. These are distinct possible breaks, not a demonstrated
single cause. Full measurements and coordinate cautions are recorded in the
matched-checkpoint document. The 65 bp alignment cutoff also omits short reads
that may bridge breaks; reference colocation is not an assembly instruction.

Permitted next increment: trace raw molecule support and discovery/reduction/path
decisions at this fixed locus, then select one demonstrated loss mechanism and
reproduce it synthetically before implementation. Any graph execution on actual
reads remains user-run. Do not automatically merge reference-colocated contigs,
clip terminals, reduce minimum overlap or restart a normalization sweep. Keep
all raw evidence and existing safety gates; no new algorithm is authorized just
by these mapped intersections. The empirical checkpoint remains next if the
bounded trace cannot establish an actionable supported extension.

Targeted extension increment (2026-09-28): the unchanged-graph trace is now
`experiments/trace_exact_extensions.py`. It reports the five saved raw-exact
fragments at comparator 1477, comprising 27 distinct raw records from complete
provenance. All cohort records build the graph; focus selection only restricts
reporting. Input/source hashes, every saved `before.fasta` sequence and focused
provenance must reproduce before a trace is accepted. Original sequences,
qualities, alternative containment placements, incident edges and global branch
degrees remain available. A small exhaustive raw-overlap oracle distinguishes
parent sequence disagreement from a genuinely absent exact parent candidate,
transitive removal and spelling. Oriented mismatch positions are 0-based.

Seven new synthetic tests and the twelve existing exact-graph plus three
provenance tests passed (22 total). A synthetic regression reproduces an exact
35 bp child overlap whose maximal parents disagree at one base over 40 bp, in
both orientations. This explains a possible containment-mediated break without
claiming an index bug or identifying damage versus a strain allele. It does not
prove the mechanism at the real locus or pass the wider failed safety matrix.
No assembler algorithm was changed and no actual cohort was executed by the
agent. Current assembly source hashes match the saved benchmark.

The next required user run is the single 180-second bounded trace command in
the matched-checkpoint document. Inspect its exported graph stages before
choosing a targeted fix; preserve the current thresholds and raw evidence.
This is the permitted fixed-locus investigation, not a new depth/correction
variant or production promotion. No stage, commit or push is requested.

Fixed-locus trace reviewed and trial stopped (2026-09-28): the user-run trace
reproduces all 97,964-read pre-consensus sequences and focused provenance.
Input/source/trace hashes were checked. The 54 directed raw-overlap projections
comprise 34 spelled, two transitively removed, eight within one topology node,
and ten parent-sequence disagreements. There is no reported absent exact parent
candidate or unexplained unspelled reduced edge. These counts include correlated
reverse-complement mirrors and are not cohort-wide recall estimates. All ten
disagreements involve the same parent node 29941; its raw record 33573 has T at
0-based position 0 (Q34), compatible with C>T damage relative to the other
observations. Compatibility is not proof of that molecule's original allele.

An independent six-read synthetic reproduction exposed a separate production
layout failure. Damage-compatible edges are accepted, but an exact child contained
in both a parent and its nested child is treated as multiply placed. Those
chains resolve to the same maximal parent/orientation/offset, yet retaining the
child creates a branch. This reproduction uses generated sequences, not a
subset of the actual FASTQ or its reference. Composing equivalent exact chains
recovers the correct 129 bp synthetic extension in both orientations without
relaxing damage or independent-molecule gates; an internal-allele control and
a two-molecule control still abstain.

That trial **failed the frozen safety comparison and was reverted**. On the
48 consumed development cases (seeds 199001/199002; unique/repeat/strain panels;
depths 2/5/10/20; clean and damage/error scenarios), 44 pass and four fail in
both layout and consensus. No fresh independent-validation or actual-FASTQ run
of the trial was performed. Failures:

| Seed / panel / depth / damage | N50 before→after | Previously correct coordinates no longer correct | Newly discordant coordinates |
| --- | ---: | ---: | ---: |
| 199001 / unique / 10 / 0.25 | 145→145 | 1 | 1 |
| 199001 / strains / 2 / 0 | 228→243 | 51 | 0 |
| 199002 / repeat / 5 / 0 | 167→173 | 36 | 0 |
| 199002 / repeat / 5 / 0.25 | 161→162 | 37 | 1 |

These are evaluator coordinate-state losses, not counts of deleted input reads;
raw molecules remain retained. Do not dismiss unresolved ancestry as preserved
correct recovery or promote the N50 increases. The local success does not waive
these losses. Full paired results, source hashes and before/candidate snapshots
remain in local `results/terminal-parent-differential-20260928*` and
`results/terminal-parent-production-{before,candidate}-20260928.py`.
Production was restored byte-for-byte to its pre-trial source, including existing
workspace changes. No failed containment rule remains active.

The generated regression is retained in `tests/test_terminal_parent_overlap.py`.
Its unresolved extension requirement is explicitly an expected failure, not a
passing test. After restoration, 36 tests pass (27 string-layout, seven trace,
two terminal-overlap controls), with one expected failure. No runtime or
assembly-quality gate is claimed. Nothing was staged or committed.

Stop this containment mechanism: no threshold adjustment, filtered recovery
accounting or new variant is authorized by its local success. Any replacement
requires an explicit design review addressing shared-read ancestry/provenance
through alternative paths. The next existing roadmap checkpoint is empirical
TAF016, beginning with verification of paired molecule identity, preprocessing
and a dataset-specific damage profile before prescribing an assembly run.

TAF016 provenance increment (2026-09-29): local metadata identifies ERR3579811
as TAF016.B; exact library/treatment metadata is not yet verified. The saved
fastp report records 24,608 merged records from 100,000 pairs and 6,347 corrected
bases, so its output is not unchanged raw evidence. No verified TAF016 damage
profile was found. The user-run `experiments/run_taf016_preflight.sh` verifies
source download checksums, unchanged paired subset membership and processed
molecule accounting without selecting or assembling reads. Six synthetic tests
pass; command syntax is verified, empirical counts remain pending. See the
[paired checkpoint](matched_fastq_benchmark.md#taf016-paired-provenance-checkpoint-2026-09-29).
Review its result and library/profile provenance before a matched assembly run;
the rejected containment trial stays reverted. No assembly-quality gate passed
in this increment, and no new algorithm variant is authorized.

User-run TAF016 preflight reviewed (2026-09-29): exit zero, 84.51 seconds wall
time and 68,012 KiB peak RSS. Both original archive MD5/size checks pass. The
6,018,075 source pairs contain all 100,000 subset pairs unchanged in sequence
and quality. Processed partitions account for 24,608 merged and 75,392 unmerged
molecules without overlap or missing IDs. The report's preflight source hash
matches the current script. Among the 200,000 source records, 70,836 are shorter
than 31 bp; this is a read count, not a count of excluded molecules or a damage
measurement. No N50/accuracy gain follows from this provenance check.

The comparator supplementary metadata now resolves ERR3579811 to library
TAF016.B0101, double-stranded, treatment `none` (source
`data/carpedeam_p0/tools/CarpeDeamAnalysis/01documentation/empirical_reads_info.csv`).
The published study repository at commit
`e8e75a695dae148866e3ce496a4efd893c45ec72` was also inspected. Its collated
DamageProfiler table contains 175 TAF016 rows, all zero, without counts to
distinguish no supporting observations from true zero frequency. Do not turn
these entries into an empirical zero-damage profile. In the separate MaltExtract
default/ancient damage summaries, only `uncultured_bacterium` has nonzero support
(9,670/333 considered matches). Per-position opportunity counts are absent;
the ancient subset is selected for damage and is not an unbiased whole-library
estimate. Neither summary supplies the verified profile required by this guide.

Paired-input accounting gate: passed. Profile/preprocessing suitability gate:
unresolved. The next required work is a traceable library-specific profile
estimate using established mapping/damage tools and verified physical fragment
ends, with library/preprocessing provenance and supporting counts. Mapping may
inform the profile but must not select the assembly cohort. Do not substitute
the EMN001 profile, average unsupported zeros, or use the damage-selected subset
to start an empirical damage-aware benchmark. Preserve unmerged mates and report
the selected fraction if a merged-fragment checkpoint is used. The failed
containment mechanism remains stopped; production source was not changed.

Profile acquisition prepared (2026-09-29): the follow-up local/published-file
search found no usable TAF016 profile. A user-run AdapterRemoval/BWA/samtools/
mapDamage count workflow is now `experiments/run_taf016_damage_counts.sh`.
It retains original and unmerged reads, verifies merged IDs, reports mapping
selection/duplicate counts and raw end-specific substitution opportunities,
and refuses to manufacture a profile from absent support. Its reference is the
existing broad EMN001 panel, declared only as a mapping proxy; it never selects
assembly inputs. Four generated-fixture tests pass, including forward/reverse
end-coordinate counts and the zero-support stop. The next request is one actual
100k paired count run, then review of denominators, background, reference
heterogeneity and preprocessing before profile export/fitting. No `.prof` is
automatically generated from empirical mismatch frequencies, no assembly run
is yet prescribed, and no production code was changed. Full command and scope
are in [the count workflow](matched_fastq_benchmark.md#taf016-damage-count-workflow-2026-09-29).

TAF016 count run reviewed (2026-09-29): workflow exit zero; wall 1,093.05 s,
peak RSS 1,978,864 KiB. Source/output hashes match. Of 100,000 source pairs,
38,815 merged fragments contain 2,597,437 bases; 29,995 are at least 31 bp.
These counts describe a different merging arm from saved fastp; they are not
contiguity or correctness gains. Mapping accounts for every merged primary:
31,938 unmapped (82.28%), 6,638 low MAPQ, 207 clipped/gapped, 32 eligible before
duplicate removal and 25 after (0.0644% of merged fragments). Supported end
counts span 21 reference sequences. At raw distance zero, 5p C>T is 0/7 and
3p G>A is 0/5; other end positions have only 2–11 opportunities. Zero terminal
mismatches in this sparse selected set do not establish zero damage.

Operational count gate passed; usable empirical profile gate failed for
inadequate and unrepresentative support. No TAF016 `.prof` may be exported or
used from these counts. Stop this proxy-panel acquisition attempt. The next
decision is a reference/profile acquisition review: establish a defensible
sample-relevant panel or independent library-specific profile before prescribing
another mapping run. Do not lower mapping gates, reuse EMN001 damage, or repeat
the same panel on 500k/full data merely to obtain a nonzero estimate. Mapping
ambiguity, panel mismatch and library composition remain separate unresolved
causes; this result does not prove assembly or damage inference impossible.
No N50/accuracy improvement is measured, production code remains unchanged,
and the rejected containment trial remains stopped.

Review date: 2026-09-06. Scope: reference-free assembly of short ancient bacterial
and archaeal fragments, initially untreated double-stranded libraries with merged
reads. References are permitted for evaluation, not for directing assembly.
The objectives are unique aligned recovery, accurate sequence, preservation of
low-abundance strain alleles, and practical resource use. N50 alone is not success.

## Current assembly gate (2026-09-22)

### Current priority: contiguity and accuracy (2026-09-26)

#### Cumulative phase-path implementation (2026-09-28)

`experiments/phase_constrained_paths.py` now retains incompatible molecule pairs
from complete, unambiguous local phase blocks before correction. Conflicts span
linked marker positions, rather than only reads covering the same marker.
The optional collector leaves normalization output and diagnostics unchanged.
Unique containment placements project these identities to topology nodes.
Alternative offsets/orientations remain unresolved even on the same node;
opposing evidence collapsed into one node explicitly fails the candidate.

Extraction checks the complete path, including conflicts separated by conserved
nodes, and retains every maximal conflict-free contiguous subpath. Original raw
identities and the complete provenance ledger survive; shared context does not
supply duplicate consensus votes. It introduces neither correction thresholds
nor new graph edges, and does not claim that the absence of a detected conflict
proves a join correct. This implements the negative-constraint part of the
literature contract; positive linkage for extending across forks is not yet
implemented. Consequently this operation can cut paths, not create longer ones.

The synthetic comparison is `experiments/phase_constrained_validation.py`.
It compares production, raw exact, normalized exact, and constrained extraction
on the same consumed 48-case ladder, retaining layout/consensus coordinate gates
and supplemental complete-provenance scores. Assembly-only timings are reported;
they are not a claim that the end-to-end runtime gate passed. Production remains
unchanged and the candidate is unavailable from its CLI.

Verification: 28 unit tests passed (phase-first 8, constrained paths 5, exact
graph 12, provenance 3). The interval extractor agrees with an exhaustive
oracle on 180 small graphs. A new two-offset/same-node regression first failed,
then passed after correcting placement uniqueness to include orientation and
offset. Initial synthetic results are retained in
`results/phase-constrained-development-20260928.jsonl`; the corrected rerun and
its source hashes are in `results/phase-constrained-development-20260928-v2.jsonl`.
All 48 distinct cases completed; 22 pass the frozen coordinate-safety comparison.
Eight cases change extraction. No case gains a passing coordinate gate; no
runtime or overall assembly-quality gate is claimed. Recorded source hashes
match the tested implementation.

The new extraction reduces diagnosed strain mosaics, but does not provide new
N50 gains. On damaged 20x strain data, complete-provenance mosaic counts change
46→29 and 26→13, while all-record N50 changes 233→221 and 231→225 bp relative
to normalization alone. The frozen normalized-baseline coordinate comparisons
remain unchanged. The earlier unique-template N50 benefits remain 637/1,226 bp
(production 135/139 bp); these are retained benefits, not gains caused by the
new extractor. Remaining mosaics, repeat misjoins and production/raw-exact
coordinate losses still prevent integration. This is partial accuracy progress,
not completion of the assembly milestone or evidence of a biological limit.

Do not promote this candidate or tune the correction/phase thresholds. Any next
growth mechanism requires a distinct reviewed design for positive molecule
linkage across alternative paths; conflict absence alone cannot justify it.
The present negative constraints cannot supply that evidence, and another round
of filtering would not implement an extension mechanism. No real FASTQ test is
authorized by these results. Nothing was staged or committed.

The [peer-reviewed literature review](assembly_literature_review.md) supports the
next design decision and distinguishes published results from Anvaya inferences.
It recommends first tracing the unchanged clean-case output/evidence losses,
then retaining phase constraints through graph transformations. Safe-context
extraction is a later controlled comparison, not authorization to bypass the
failed candidate gate. No algorithm changed during the literature review.

#### Clean-case provenance increment (2026-09-26)

Implemented complete raw-to-unitig `provenance_placements` separately from
consensus-eligible `raw_placements` in the research exact graph. Shared branch
representations and alternative containments retain their raw identities,
orientations and 0-based offsets; equivalent mappings into the same unitig are
deduplicated. None become additional consensus votes. The production route,
unitig strings, correction rules and frozen scorer are unchanged.

`experiments/clean_graph_trace.py` evaluates both the frozen pool and an explicitly
evaluation-only complete-provenance view of the same consensus strings. All 24
clean cases completed (consumed seeds 199001/199002, three panels, four depths).
Local results and source hashes are in
`results/clean-graph-trace-20260926.jsonl`. The supplemental view is not a new
passing gate: some apparent unique-origin assignments become ambiguous, and
some previously missed mosaics become visible.

Concrete findings:

- Seed 199001, repeat, 2x: all 42 reads have unique output placements, yet a
  652 bp contig matches neither repeat-origin transform. The 283 lost correct
  coordinates persist with complete provenance. This is a real repeat-flank
  misjoin, not a missing-placement bookkeeping error.
- Seed 199002, strains, 5x: complete provenance reveals six diagnostic mosaics
  where the frozen view reported zero. At 20x, the two strain seeds reveal
  23/16 mosaics. Excluding shared branch reads from consensus also excluded
  their ancestry alternatives from the old evaluation; a unique remaining
  origin did not establish ancestry of the whole contig.
- Seed 199001, strains, 2x: conserved minority interval [2069, 2120) is present
  in a majority-compatible contig but lacks resolved minority attribution.
  This does not authorize duplicating the raw read to recover the score.

Verification: 38 tests passed across unitig provenance (3), clean trace (2),
exact graph (12), variable-length validation (13), and phase-first templates
(8). The historical merging and ambiguous-evidence regressions remain intact.
The added failure-characterization tests pass by detecting the failures; they
do not certify safe assembly. No real FASTQ run, staging or commit was performed.

Outcome: provenance preservation passes its unit tests; the assembly-quality
gate still fails. This increment does not improve N50. The next implementation
must retain supported competing paths/phase constraints through graph extraction
and demonstrate fewer true incompatible contigs without losing accurate sequence.
Keep the complete-provenance check alongside the frozen gate; do not substitute
it, tune correction thresholds, or promote the failed normalization candidate.
The low-depth repeat has no certified phase solution merely because its graph
is unbranched. Safe-context extension remains deferred until these failures are
addressed; actual FASTQ testing remains deferred as well.

The user-run 50k runtime checkpoint completed in 33.43 seconds at 335,116 KiB
RSS. SHA-256 comparisons of all four FASTA files and both evidence TSVs match
the saved output-contract baseline. This closes the runtime increment; it does
not pass a contiguity gate or authorize more performance-only phases.

The candidate tested below uses local haplotype inference **before** compatible-
read grouping or correction. Existing super-read grouping removed conflicting
alleles before phase detection, so the later zero-link result cannot evaluate
this ordering. Retain competing observations in coordinate-validated overlap
neighborhoods, identify linked alternatives from distinct raw molecules, then
form consensus only within supported paths. Uninformative conserved overlaps
cannot license switching between paths. Raw observations, unresolved placements
and original qualities must remain available; provenance membership alone does
not demonstrate sequence retention. This is a new design decision, not approval
to tune or promote the rejected group-first candidate.

The evaluation contract was the smallest end-to-end synthetic candidate, including a conserved
bridge between two incompatible haplotypes and a damaged single-template control.
Then use the existing unique/repeat/strain coverage ladder with paired baseline
outputs. Require useful damaged-data contiguity gains alongside the unchanged
coordinate, allele, accuracy and runtime gates. Report all-record N50, longest
correctly aligned span, unique correct recovery, discordant bases and mosaic
contigs together. Do not claim improvement from singleton exclusion or move lost
sequence to an unresolved sidecar. A failed gate ends this candidate without
threshold sweeps; no actual FASTQ candidate command is warranted before passing.

The design principle is informed by haplotype-aware correction before phased
graph construction in [hifiasm](https://pmc.ncbi.nlm.nih.gov/articles/PMC7961889/).
That work uses long accurate reads; its performance does not establish that
31–200 bp ancient fragments contain sufficient phasing information. Short-read
linkage and damage-aware discrimination must be tested here, not assumed.

#### Phase-first implementation outcome (2026-09-26)

`experiments/phase_first_templates.py` retains provisional DNA/RY >=0.9
neighborhoods rather than applying the previous RY >=0.99 and pairwise
single-template filter before phase detection. These are discovery placements,
not accepted graph edges or certified repeat coordinates. Existing robust marker
and complete one-to-one link rules partition the observations before correction.
Independent marker blocks, incomplete links, unassigned conserved seeds and
ambiguous placements cause abstention. Seeds are corrected once from immutable
observations with the existing local-template gates; corrected votes are never
fed back. The exact graph then uses normalized strings for topology and original
reads for final raw-evidence consensus. Local labels are not propagated into
global graph path states: this is a tested limitation, not a phased assembler.

Eight new tests cover damage correction, transversion marker retention, conserved
bridges, unlinked markers, reverse geometry, duplicate molecules, ambiguous
placements and coordinate-loss accounting. Together with phase-block, local-
template and exact-graph suites, 40 tests passed. The frozen synthetic script
`experiments/phase_first_validation.py` completed all 48 distinct cases: consumed
seeds 199001/199002; unique/repeat/80:20-strain panels; 2x/5x/10x/20x; clean or
25% terminal damage plus 0.2% sequencing errors. No seeds or thresholds changed.
The manifest records source SHA-256 values. Results are local at
`results/phase-first-development-v1/results.jsonl`.

Post-consensus results on damaged 20x unique fixtures, comparing unchanged exact
graph with phase-first normalization plus exact graph:

| Seed | N50 before → after | Longest exactly correct contig | Discordant reference bases |
| --- | --- | --- | --- |
| 199001 | 214 → 637 bp | 263 → 966 bp | 114 → 7 |
| 199002 | 217 → 1,226 bp | 272 → 1,335 bp | 126 → 3 |

Both cases lose zero correct coordinates and add zero incorrect or discordant
coordinates relative to either comparator. Each still has one concordant
incorrect reference coordinate. These are useful unique-template gains, not
evidence that phasing caused the gain: both have zero variable markers.
The broadened correction neighborhoods also differ from the older candidate.
The simulator assigns ordinary errors Q10, an optimistic quality separation;
these consumed development fixtures are not independent real-data validation.

**Overall gate failed.** Only 22/48 cases pass the coordinate-safety comparison
against both production and raw exact graphs; 4/48 pass the <=2x runtime gate,
and only 3 pass both. At damaged 20x strain coverage, phase detection now reports
388/356 neighborhood links (correlated repeated local observations), but correct
coordinates lost relative to raw exact remain 237/105, with 3/5 new incorrect
coordinates and 10/17 new discordant coordinates. Zero reported mosaic contigs
does not excuse these losses. Repeat cases lose 61/7 correct coordinates versus
raw exact. Nine clean cases fail against production despite zero normalization
changes, exposing an inherited exact-graph/evidence-projection blocker as well.
Do not attribute every failure to normalization or claim a biological ceiling.

Reproduction, synthetic only:

```bash
PYTHONPATH=src:experiments python3 -m unittest discover -s tests -p test_phase_first_templates.py -v
PYTHONPATH=src:experiments python3 experiments/phase_first_validation.py
```

Keep this candidate outside the CLI. No actual FASTQ run, fresh-seed promotion,
threshold sweep or another correction variant is authorized by these results.
A new review decision must address globally consistent path state and complete
raw-base representation across ambiguous unitigs before reusing this correction
stage. The successful unique cases are retained as benefit regressions; they
must not be selected at runtime using simulator truth.

### Completed runtime increment (2026-09-26)

Review found two avoidable quadratic operations in the production route:
`assemble` constructed full read/node ID lists inside its target loop, and
`graph_component_coordinates` rescanned all unseen nodes for each component.
The IDs are now constructed once; component roots are visited in one sorted
pass, preserving the previous root order. No overlap, damage or ownership
threshold changes. This is a runtime improvement, not a contiguity claim.

Before/after synthetic comparisons use snapshots of the dirty pre-edit source
in local `results/scaling-review-20260926/`. All component coordinates and
conflicts match at 2k/10k/20k nodes. At 20k nodes the component routine took
25.96 versus 0.30 seconds. Complete production layout outputs, raw provenance
and diagnostics match on six damaged unique/repeat/strain fixtures (consumed
seeds 199001/199002) and independent synthetic overlap-pair fixtures at 2k/10k
reads. The 10k full layout took 13.70 versus 6.98 seconds. These are single-run
wall times on synthetic inputs, not statistical estimates or FASTQ speedups;
the final CLI consensus was not included in those layout timings. The 65 tests
in phase-graph, CLI, string-layout and variable-length suites passed.

The permitted real-data checkpoint is the unchanged existing 50k cohort:
`bash experiments/verify_scaling_50k.sh`. The user runs it. It verifies all four
FASTA outputs and both evidence TSVs byte-for-byte against the saved baseline,
captures source/input hashes and timing, and stops after 120 seconds. Any output
difference requires investigation; do not accept it as an optimization. Compare
RSS against the existing 1,048,576-KiB limit. No larger run is authorized by this
increment, and unchanged N50 is expected.

The next continuity decision remains blocked by altered-read branching at adequate
depth, not by a demonstrated global absence of overlap. Any new topology candidate
must explicitly explain how it differs from rejected read filtering and superread
replacement, preserve raw molecule evidence, and satisfy the existing coordinate
and allele gates. Do not spend another phase tuning the optional posterior veto.
Efficient string-graph representation is an established separate engineering
objective ([Readjoiner](https://pmc.ncbi.nlm.nih.gov/articles/PMC3507659/)); these
changes remove Python bookkeeping costs and do not copy its assembler algorithm.

### Previously measured assembly behavior

The production `damage-assemble` route remains conservative. On the EMN001 50k
ordered prefix, all-record N50 rose from 62 to 65 bp; this is not a useful
contiguity result. The exact string-graph research core recovered a clean unique
20x synthetic sequence with N50 2,398 bp versus 132 bp for the baseline, but its
damage-aware integration failed the frozen coordinate gate in 140 of 192 main
mode/stage rows and 80 of 96 error-only rows. It remains outside the CLI.

### Contig-growth bottleneck audit (2026-09-23)

`experiments/contig_growth_audit.py` compares known 0-based, half-open read
origins with the research graph on the two consumed development seeds. At 2x
coverage in seed 199001, 42 clean reads have 59 physical >=30-bp overlap pairs
in seven disconnected components; the exact graph reproduces all seven and its
500-bp N50 equals the component-span N50. This is a physical coverage limit.
On the 20x unique panel, the same 416 read origins form one component spanning
2,398 bp. Clean reads yield one unitig. With 25% terminal damage and 0.2%
ordinary error, the graph has 355 unitigs and N50 203 bp (seed 199001), or
389 unitigs and N50 207 bp (seed 199002). All 368 and 394 reduced physical
links respectively agree with recorded read-origin coordinates on this unique
panel, yet 543/594 and 621/672 directed branch edges touch a read with a
recorded damage or error event. Directed edges include reverse-complement
mirrors and are not independent replicates. The dominant high-depth failure is
branch fragmentation from altered reads, not obviously false-coordinate joins.

A diagnostic k=15 rule retaining only reads whose every k-mer recurs in another
molecule raises the 20x unique damaged/error unitig N50 from 203 to 833 bp and
from 207 to 1,834 bp on those seeds. It is not a safe assembler: on the 2x
unique fixture, N50 falls from 258 to 80 bp while retaining only 16/42 reads;
on the 20x 80:20 strain fixture, N50 changes only from 211 to 283 bp and only
52 minority-strain reads remain in seed 199001. Truth-selected pristine reads
give a much longer high-depth backbone, but their identity is unavailable to
Anvaya. No synthetic gate passed and no production behavior changed.

The EMN001 50k prefix exposes the complementary input limit: 2,919,124 input
bases produced only 4,396 reduced physical graph links and 43,478 contigs.
The 474,607,190-bp combined reference and nonuniform sampling prevent its
global mean depth from serving as a per-organism assembly ceiling. The existing
unique-mapping proxy covers only 578 of 50,000 query groups, so it cannot
establish how many true overlaps were missed. Do not promise long contigs from
this prefix or tune overlap thresholds based on its ambiguous mappings. The
next candidate must reduce altered-read branch fragmentation while retaining
low-depth and minority-strain evidence, then pass the unchanged coordinate,
allele, and runtime gates before any actual-FASTQ run.

An independent-molecule junction rule was tested as a research-only graph
projection on seed 199001. It chose one continuation only when at least two
target-node molecules crossed the source end and every competing continuation
had fewer than two. This found one such choice at 87/231 branched oriented
nodes in the 20x unique damaged/error case, but pruning the weak links raised
layout N50 only 203→209 bp while nonduplicated discordant reference bases rose
45→99. On the 20x 80:20 strain case, N50 moved 211→218 bp while discordant
bases rose 41→102. The candidate failed the accuracy gate; it is retained only
in the reproducible diagnostic script and must not be integrated or threshold-
tuned. Junction vote counts alone do not identify a safe strain path.

The 0-based strain interval `[2069,2120)` in consumed seed 199001 illustrates
the gap: its only supporting raw read has two plausible branch-unitig placements
and is omitted from both consensus evidence sets. This 51-bp interval is identical
in both simulated strains, and the observed read matches both exactly. Its true
strain origin cannot be inferred from that read; the coordinate loss measures
linear path ownership, not loss of a strain-specific allele. Emitting it as a
primary singleton restores those coordinates but introduces an incorrect 0-based
site at reference 1, position 1380. A component-selective fallback preserved the
clean 20x gain and reduced main-matrix failures to 10 of 192 rows, but still
lost correct coordinates, introduced discordance and exceeded the 2x timing
limit in four rows. That code was removed; the generated synthetic results remain
under `results/safe-unitig-promotion-main-*-v1/` as an audit record. The removed
selector is not reproducible from the current source tree.

An isolated exact-graph output now writes one GFA1 segment per canonical maximal
read, bidirected overlap links, and a TSV with every raw-read placement. TSV
offsets and intervals are 0-based, with half-open read intervals; strand is
relative to the canonical segment. Ambiguous reads retain multiple placement
rows. GFA paths are listed only when raw ownership is unique and adjacent reads
have distinct molecule support. The consumed strain read retains both graph
placements and neither affected path is listed; the clean 20x 2,398-bp path is
listed. Overlap bases still occur in both endpoint segment strings, as specified
by GFA links; this is not a base-deduplicated sequence graph. Damage-corrected
edges are rejected by this exact-only writer rather than mislabeled as exact
matches. Path eligibility is a graph-internal check, not proof of strain safety.
The production route and primary FASTA are unchanged.

The next graph step is to audit shared-sequence recovery separately from
strain-specific allele recovery, then build graph-level consensus without
assigning an ambiguous molecule to an arbitrary linear path. This diagnostic
must not replace or relax the frozen linear-FASTA coordinate gate. Graph-level
consensus must still pass the same frozen coverage ladder and coordinate gate
before promotion; no actual FASTQ candidate run is justified yet. Standard
string-graph work removes contained reads from topology while
preserving overlap relationships, but does not solve strain allocation by itself
([Readjoiner](https://pmc.ncbi.nlm.nih.gov/articles/PMC3507659/),
[SGA](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/)). GFA segment, link and
path records follow the [GFA1 specification](https://gfa-spec.github.io/GFA-spec/GFA1.html).

A research-only graph-base ledger now equates matching positions across exact
and damage-compatible overlaps, while keeping corrected disagreements separate,
and counts each raw molecule once per graph position. Multi-placement read bases
contribute only when every placement identifies the same graph position; otherwise
they remain unresolved. It neither alters graph sequences nor raises N50. The
blocked 51-bp strain read has 50 bases placed in graph-base equivalence classes
and one base unresolved in the consumed damage-aware 2x fixture. This is shared graph
evidence, not strain assignment or a linear-contig recovery. Exact placements
cannot independently correct a topology base they disagree with, so the next
algorithmic step needs damage-compatible graph placements and a consensus that
keeps alternative paths distinct. Do not promote this ledger as an assembler.
For each corrected overlap position, a research-only caller now projects the
eligible raw observations into the existing supplied-profile consensus model.
It reports an A/C/G/T base only when the model's independent-molecule and
posterior gates pass, otherwise `N`; it does not rewrite a segment, link or
primary FASTA. Synthetic tests cover either proposed edge allele, reverse
complements, shared molecule IDs and unresolved alternative placements.

An indexed research-only search now proposes full-read placements onto topology
nodes when every difference is compatible with supplied terminal C>T or G>A
rates and Q>=20. Small synthetic tests compare its complete candidate set with
an exhaustive ungapped oracle. In consumed 2x strain seed 199001 it finds three
additional candidates, each consistent with the simulator's recorded origin,
but none joins the read's existing exact placement on a unitig path. Candidate
discovery is not independent molecule support or permission to collapse those
nodes. It must not feed primary consensus until topology-consistent ownership
and the unchanged coordinate-safety gate are demonstrated.

A 0-based unitig-coordinate check now accepts a candidate only if every
projection agrees with the read's single exact unitig, strand and offset.
Forward, reverse and branch-negative synthetic tests pass. It accepts zero of
the three candidates in the consumed 2x strain fixture. Even an accepted
candidate can only describe a molecule already placed at that coordinate, so
this check adds no independent conflict-site support and does not justify a
FASTA change. Stop this candidate-placement route here. A useful next gate
must bring independent fragment or mate evidence across a branch, or preserve
the unresolved sequence as a graph output; do not loosen this coordinate rule
to force an N50 gain.

The damage-aware research graph can now be exported as GFA1 `S` segments and
bidirected `L` links, using `=`/`X` CIGAR operations at corrected overlaps.
Separate TSVs retain every exact raw-read placement and the model call at each
disputed link base. No `P` path is emitted from a corrected graph, and the
export does not alter production FASTA or imply that a called base resolves a
strain branch. Coordinates in both TSVs are 0-based within raw segments.

### Local-template oracle ceiling (2026-09-23)

`src/anvaya/local_templates.py` tests a conservative local site decision using
the existing per-base damage likelihood, independent molecule counts, and
explicit 0-based placements. It leaves singleton high-quality interior
alternatives unresolved and preserves independently supported alternate alleles.
This is not linked-haplotype inference. It does not discover placements or feed
the production assembler. `experiments/local_template_ceiling.py` supplies
both placements and strain membership from simulator truth, which makes its
results an optimistic ceiling rather than deployable validation.

On consumed development seeds 199001/199002 at 20x unique coverage, exact-graph
unitig N50 rises 214→637 / 217→1,226 bp; discordant reference bases fall
114→5 / 126→2. At 2x unique coverage, N50 rises 228→353 / 225→240 bp without
creating physical links. The 20x 80:20 strain panel rises only 223→273 /
220→283 bp; origin-inconsistent-edge proxies remain 24 / 16 after correction.
The proxy can be confounded by shared sequence, but it cannot certify safe strain
paths. Do not promote this oracle result, substitute its truth coordinates in
production, or claim that site-level inference solves phasing. The next candidate
must obtain unambiguous placements without simulator truth and retain linked
strain alternatives before the existing frozen coordinate and runtime gates.

Two truth-blind placement routes were tested on consumed seeds 199001/199002.
Exact-unitig ownership (`normalize_on_exact_unitigs`) uniquely placed only
93/416 reads on the 20x unique panel in seed 199001, changed zero bases and
left N50 at 214 bp. Indexed read-to-read neighborhoods
(`normalize_from_overlap_neighborhoods`) were checked against a small exhaustive
overlap oracle. They corrected 169/207 bases on the same 20x unique panel and
raised exact-graph N50 214→246 / 217→321 bp, but on the 20x 80:20 strain panel
N50 moved only 223→239 / 220→249 bp and seed 199002 introduced one diagnostic
mosaic contig (0→1). This fails the strain-safety gate despite lower mismatch
counts. Both routes are rejected as assembler integration candidates; do not
tune their thresholds or run actual FASTQ to rescue them. The remaining gap is
linked strain path inference, not merely more single-site correction.

The next research-only test projected the existing `phase_blocks` molecule
links onto complete damage-aware graph components, then vetoed candidate exact
edges only when both endpoint raw-read groups had conflicting linked haplotype
labels. Consumed 20x strain seeds 199001/199002 each had 10 supported linked
site pairs, but **zero** candidate physical edges met the two-labeled-endpoint
veto condition. The guarded graph was identical to the unguarded candidate;
seed 199002 still had one diagnostic mosaic contig. Shared or unlabelled nodes
separate the linked markers, so an edge-local label cannot carry phase across
them. This mechanism failed the unchanged strain-safety gate. Keep its code in
`experiments/linked_phase_guard.py` as a reproducible negative result; do not
promote it, loosen the label requirement, or claim that a positive phase link
licenses a linear join. Any next design needs explicit path-state threading
through shared nodes and must abstain where molecules do not link the flanking
markers.

Research-only path-state threading was then tested without changing the CLI.
Hand-built graph tests confirm that two linked alleles can pass through a shared
node and that unlinked markers or two compatible walks cause abstention. On
consumed 20x synthetic strain seeds 199001/199002, raw-molecule phase evidence
projected onto the normalized exact graph produced 1 and 4 paths respectively;
the 20x unique controls produced none. Three of the four seed-199002 paths were
exact substrings of one strain reference, while the remaining 218 bp path had
four mismatches to its closest reference. This does **not** establish a strain
switch rather than residual errors, but it fails a clean sequence-safety check.
The emitted paths also do not replace the mosaic contig in the existing output,
and no useful N50 gain has been demonstrated. Keep
`experiments/phase_path_threading.py` as graph evidence only. Do not promote it,
adjust gates on these consumed seeds, or run actual FASTQ for this candidate.

### Local haplotype super-read trial (2026-09-25)

A separate research-only test formed local consensus sequences from indexed,
pairwise-compatible raw-read groups. Original molecules and qualities were kept;
simulator origins were used only for evaluation. On consumed 20x unique seeds
199001/199002, exact-graph N50 from derived sequences alone was 2,186/2,377 bp
versus 214/217 bp for raw reads. Keeping raw and derived sequences together gave
only 285/292 bp, showing that unresolved raw topology still fragments the graph.
On 20x 80:20 strain fixtures, derived-only N50 was 382/380 bp versus 223/220 bp
for raw reads, but 6/3 derived super-reads contained diagnostic alleles from both
strains and had source molecules from both strains. Derived graph unitigs with
mixed diagnostic alleles numbered 18/10. One of 83 minority molecules per seed
was absent from derived super-read provenance. At 2x unique depth, derived-only
N50 fell from 228/225 to 106/147 bp, with three raw molecules per seed absent
from provenance. These are experimental graph proxies, not complete assembly
accuracy measurements; provenance membership does not prove full-base coverage.
The candidate fails strain and low-depth safety checks. Do not promote derived-
only output, suppress raw reads to show the high-depth gain, tune this grouping
rule on these seeds, or run actual FASTQ for it.

### Pair-likelihood discriminator trial (2026-09-25)

A research-only pair score compared shared latent bases with a sparse-difference
model on indexed overlaps, composing supplied terminal damage and Phred error
likelihoods. Its fixed diagnostic assumptions were equal base priors, 1% per-site
divergence under the alternate model, independent sites, and a 10:1 decision
band. These are heuristic odds, not calibrated posteriors. Synthetic truth
entered evaluation only, using 0-based, half-open read origins. On previously
unused seeds 417001/417002 at 20x 80:20 strain coverage, 380/1,076 and
307/1,048 directed cross-strain overlaps covering a diagnostic site were called
"different," but **zero** of the 7,609/7,689 same-strain overlaps were called
"same." Of the old rule's 29/32 compatible, informative cross-strain pairs,
the new score rejected **none**. Another 660/485 cross-strain overlaps covered
no strain difference and were unclassified; a sequence-only local pair test
cannot identify their ancestry. The 2x and 20x unique controls likewise had
zero "same" calls. Directed pairs are correlated, and these simple random
genomes contain no repeats, so they are not independent replicates or a real-
metagenome calibration. The proposed pair decision fails its prerequisite gate.
Do not feed it into super-read grouping, tune the decision band on these seeds,
or run actual FASTQ. A subsequent mechanism needs evidence across linked
diagnostic sites or an explicit abstention rule for uninformative overlaps.

### Local linked-group opportunity (2026-09-25)

The next truth-blind experiment reused `phase_blocks` on the **same indexed,
pairwise-compatible raw-read groups** that produced local super-reads; simulator
origins were evaluation-only and all placements used 0-based half-open raw-read
intervals. On fresh seeds 417003/417004 at 20x 80:20 strain coverage, it found
zero supported variable sites and zero linked marker pairs in 408/410 groups.
Nevertheless, 9/10 groups emitted at least one sequence containing diagnostic
alleles of both simulated strains. Consequently, a link-only projection emitted
zero super-reads and represented zero of the 83 minority molecules per seed.
The 2x and 20x unique controls also had zero links, as expected. Two hand-built
unit tests confirmed that independently supported allele pairs form a link and
separately covered markers do not. The observed zero is therefore a property
of these candidate groups, not a passed strain-safety result: pairwise grouping
has already removed the multi-allele evidence needed for local phase calls, yet
can still connect different strains through conserved overlaps. This mechanism
fails its opportunity gate. Do not integrate it, lower marker-support gates on
these consumed seeds, or run actual FASTQ. Any subsequent candidate must expose
linked-marker evidence **before** collapsing reads into seed-centered groups,
then prove that uninformative conserved bridges cannot create a linear join.

### Oracle-profile edge gate (2026-09-25)

The research-only `profile_posterior_gate` tests a fixed 0.99 single-latent
posterior at each already damage-compatible overlap conflict. It composes the
supplied terminal profile with original Phred error, keeps the existing distinct-
molecule and geometry checks, and does not alter the CLI default. Its posterior
assumes a known profile, uniform latent-base prior and independent molecules;
candidate selection is not accounted for. `experiments/profile_edge_oracle_gate.py`
uses consumed development seeds 199001/199002, 0-based half-open simulator origins,
and zero, half, true and doubled simulated profiles. Unit tests show that profile
magnitude can change a constructed edge decision, including reverse-complement
evidence and duplicate molecule handling.

On the four-case synthetic screen per seed, half/true/doubled profiles produced
identical graph metrics to the ungated true-profile graph: **zero** candidate
conflicts were rejected as `profile_uncertain`. At 20x 80:20 strain coverage,
the true-profile graph had 76/52 origin-inconsistent reduced physical links
versus 61/32 with zero damage, while unitig N50 fell 223→211 / 220→213 bp.
The high-depth unique N50 also fell 214→203 / 217→207 bp, despite fewer
discordant reference bases. These link counts are simulator-origin diagnostics,
not independent observations or a direct misassembly count. The screen fails its
precondition for a safe continuity gain. Do not tune the posterior threshold on
these seeds, promote the optional gate, estimate a real-sample profile to rescue
it, or run actual FASTQ for it. The next review decision must address ambiguous
strain paths and physical overlap separately from profile calibration.

Review clarification (2026-09-26): invariance under these nonzero profiles tests
only this posterior veto after existing edge selection. It does not establish
that profile estimation or calibration is generally unhelpful. The true-profile
unique fixtures have fewer discordant bases despite shorter N50; that tradeoff
must not be reported as a blanket failure of damage modeling.

## Read processing before assembly

EMN001 in this repository is a simulated single FASTQ subset; the archive does
not expose an original R1/R2 pair for that cohort. Adapter trimming or mate
merging therefore has no evidenced role in improving its current result. For
genuine paired ancient libraries, compare unchanged input with adapter-clipped,
quality-aware merged fragments from [AdapterRemoval v2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4751634/)
or [leeHom](https://pmc.ncbi.nlm.nih.gov/articles/PMC4191382/). Their short-insert
handling is relevant; avoid implementing another merger inside Anvaya. Retain
unmerged mates and molecule IDs separately, and record whether merged read ends
are physical fragment ends before applying the damage profile. If UMIs were
sequenced, extract them before trimming and use them for molecule identity.

Do not make aggressive terminal quality trimming, generic error correction or
sequence-only deduplication the default. They can erase damage evidence, discard
short fragments or collapse real low-abundance strain variants. Test any such
step as a separate matched ablation: same source molecules, read retention and
length distribution, terminal damage profile, overlap recall, unique aligned
recovery, strain alleles and false joins. Processing cannot create missing
physical overlap in a sparse cohort.

## What the current experiments establish

The user ran the EMN001 100k experiments. These are observations from one subset,
not independent replications or held-out validation:

| Configuration | Aligned bases | Mismatches / 100 kbp | Genome fraction (%) |
|---|---:|---:|---:|
| Neither new quality filter | 1,320,332 | 988.31 | 0.478 |
| Whole-seed rejection only | 1,199,082 | 1,020.61 | 0.443 |
| Later-recruit filtering only | 1,319,481 | 987.21 | 0.478 |
| Recruit filtering plus dynamic trimming projection | 1,321,565 | 985.95 | 0.478 |

Whole-seed rejection loses substantial aligned recovery. Trimming removed 276
bases from 259 candidate contigs, but the dynamic projection admitted 27 more
contigs, so its apparent gain cannot be attributed to base removal alone.
The fixed-membership comparison selects untrimmed contigs once and applies
trimming to those same records. Length exclusions apply to both paired outputs
and are reported. Separate total-recovery comparisons remain necessary.
Even fixed membership does not fix reference alignment placement or denominators.

## Literature and repository survey

This is a targeted survey of primary papers, repository documentation and selected
source routines, not an exhaustive review or a benchmark of downloaded tools.
No third-party code was vendored or new runtime dependency installed.

### CarpeDeam: principal damage-aware comparator

The paper separates raw-fragment extension, where end-specific damage information
is usable, from contig merging. It uses a supplied damage profile in correction
and extension, and describes a safe-mode consensus step. This supports preserving
original fragment positions rather than assigning damage probabilities to derived
contig ends. It does not establish that our fixed penalties implement the same
model. [Paper, Methods](https://doi.org/10.1186/s13059-025-03839-5).

Source inspected at commit `ab0a2c083a9d6b11566ff2154589af011edecefc`:
[ancientReadsResults.cpp](https://github.com/LouisPwr/CarpeDeam/blob/ab0a2c083a9d6b11566ff2154589af011edecefc/src/assembler/ancientReadsResults.cpp),
[correction.cpp](https://github.com/LouisPwr/CarpeDeam/blob/ab0a2c083a9d6b11566ff2154589af011edecefc/src/assembler/correction.cpp), and
[nuclassembleUtil.cpp](https://github.com/LouisPwr/CarpeDeam/blob/ab0a2c083a9d6b11566ff2154589af011edecefc/src/assembler/nuclassembleUtil.cpp).
The examined extension path calls `calcLikelihoodConsensus`; the utility composes
damage transitions with a sequencing-error matrix. `getSeqErrorProf` receives a
scalar error rate. Do not equate this routine with per-observation FASTQ-quality
weighting. Reuse the statistical decomposition and comparator infrastructure;
do not translate its entire assembler into Python. Its public repository reports
GPL-3.0 licensing. [Repository](https://github.com/LouisPwr/CarpeDeam).

### PenguiN / PLASS: candidate discovery and extension ranking

PenguiN combines overlap assembly and Bayesian extension selection, with protein-
guided and nucleotide-only workflows. Protein guidance is not a default fit for
our ultrashort fragments; nucleotide overlap discovery is the relevant comparison.
[Paper](https://pubmed.ncbi.nlm.nih.gov/39354646/),
[repository workflows](https://github.com/soedinglab/plass).

At commit `ac83d8fa2fd315738afe675609a3dea05837cfea`, the examined
[nuclassembleresult.cpp](https://github.com/soedinglab/plass/blob/ac83d8fa2fd315738afe675609a3dea05837cfea/src/assembler/nuclassembleresult.cpp)
compares overlap mismatch/length evidence through beta-distribution calculations
and uses a priority queue for extensions. Anvaya's mean-minus-standard-deviation
ranking is not that comparison. Evaluate an existing clustering/search backend
against an exhaustive small-fixture overlap oracle before replacing our index.
The repository reports GPL licensing; no implementation was copied.

### StrainXpress: preserve alternative paths

The method clusters reads, assembles locally, then joins through a master overlap
graph while stopping at ambiguous paths. Its published preprocessing retains reads
longer than 70 bp and its global joining thresholds are stringent. Those settings
would exclude much of our target data. Reuse the separation of local assembly and
strain-safe global joining as a design principle, not those numerical thresholds.
[Paper](https://doi.org/10.1093/nar/gkac543),
[repository](https://github.com/HaploKit/StrainXpress).

### mapDamage and PyDamage: inference and authentication

mapDamage provides a statistical damage model and damage-aware quality rescaling.
Its reference-aligned observations are not interchangeable with our selected de
novo overlaps. Start with an externally supplied profile whose library type and
provenance are explicit, before attempting joint assembly/profile estimation.
[Paper](https://doi.org/10.1093/bioinformatics/btt193),
[repository](https://github.com/ginolhac/mapDamage).

PyDamage authenticates contigs from mapped-read damage patterns. Its accuracy
depends on coverage, contig length and damage level; it does not test assembly
correctness. Use it as an optional downstream check when data support inference,
not as a hard gate on our mostly very short contigs. If many contigs are tested,
report adjusted q-values and reliability alongside results rather than treating
every nominal significance result as reliable.
[Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8323603/),
[repository](https://github.com/maxibor/pydamage),
[output documentation](https://pydamage.readthedocs.io/en/0.80/output.html).

### Existing alignment and simulation components

- [Edlib](https://github.com/Martinsos/edlib) provides fast edit-distance paths and
  prefix/infix/global alignment. It is a candidate geometry verifier, not a
  position- and quality-dependent damage scorer. Do not make C/T universally
  equivalent to gain sensitivity: that also erases strain evidence.
- [Parasail](https://github.com/jeffdaily/parasail) supplies SIMD pairwise alignment.
  Evaluate it if affine-gap alignment is needed; a conventional substitution
  matrix alone does not encode fragment-end position and individual base quality.
- [Minimap2](https://github.com/lh3/minimap2) is useful established alignment
  infrastructure, but successful short-read mapping is not proof of sufficient
  all-vs-all overlap sensitivity for 31–100 bp damaged fragments. Measure recall
  on that range before adopting it as our candidate generator.
- [gargammel](https://github.com/grenaud/gargammel) separates fragmentation, damage,
  adapter addition and sequencing errors. Prefer it for biologically realistic
  external challenges. Keep tiny in-house fixtures for exact unit-test truth,
  preserving source IDs, orientation and fragment coordinates in evaluation data.

## Implementation sequence and acceptance checks

1. **Keep branch evidence in the graph.** Represent shared sequence once and
   retain each alternative edge. Preserve every raw read's candidate placements,
   original orientation, 0-based half-open interval, and quality without forcing
   a branch choice. Check the known lost strain interval, reverse complements,
   contained reads and clean mate merges with small truth-known fixtures.
2. **Emit only justified linear paths.** A branch-resolving contig needs distinct
   molecule support for that path; an unresolved branch remains graph evidence.
   Confirm that every input molecule is accounted for, no molecule votes twice
   at a base, and the primary output does not silently lose a supported allele.
   Preserve the current production route while testing this candidate.
3. **Reapply the frozen gates before promotion.** Use the existing 199001/199002
   2x/5x/10x/20x scenarios and 0-based coordinate comparison. Require no safety
   regression, a meaningful clean and damaged contiguity gain, and <=2x matched
   assembly time. Only then register fresh validation seeds and ask the user to
   run the same 50k FASTQ cohort under matched settings. A failure ends that
   candidate; do not hide losses in unresolved output or tune to consumed seeds.

Validation must cross damage, ordinary error, fragment length, coverage, repeats,
strain distance and abundance. Separate tuning and evaluation seeds, references
and datasets. Measure unique reference coverage, allele retention, false joins,
paired base errors, runtime and RSS. Genome fraction must use unions within each
reference ID; aggregate aligned length may include duplicated sequence. Report
uncertainty across independent simulation replicates, not p-values based on
treating correlated bases as independent replicates. Do not fit a damage model
and claim independent validation on the same accepted overlap evidence.

The [raw-placement consensus model](raw_consensus.md) implements a supplied-profile
observation likelihood and conservative calling rules. Earlier reference-mapping
comparisons were mostly ambiguous, so they do not establish calibrated accuracy.
Strain-mixture inference, duplicate identification, gapped layouts and calibration
remain open. A longer contig alone is not that milestone.
