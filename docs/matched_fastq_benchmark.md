# Matched FASTQ checkpoint

## TAF016 paired provenance checkpoint (2026-09-29)

The local ENA metadata associates ERR3579811 with sample SAMEA5971609 and
alias TAF016.B. The local directory name TAF016.B0101 alone does not establish
the exact library preparation, UDG treatment or physical fragment ends.
Original gzip sizes match the recorded ENA sizes; their MD5 values and the
100k subset's sequence/quality identity still require the user-run check below.

The saved `results/taf016-fastp-100k-v1/report.json` records 100,000 input pairs,
24,608 merged records, 6,347 corrected bases across 4,266 reads, and 740
adapter-trimmed bases. These are saved report values, not independently scanned
FASTQ counts. Do not call the merged output an unchanged raw-read baseline.
No TAF016-specific profile or profile provenance was located in the inspected
empirical/results files. Neither a synthetic EMN001 profile nor an arbitrary
zero profile may be substituted as an empirical damage estimate.

Run in WSL; this only scans and hashes files, without producing assembly input:

```bash
cd /mnt/e/Projects/anvaya
/usr/bin/time -v bash experiments/run_taf016_preflight.sh
```

The report is `results/taf016-paired-preflight-20260929-v1.json`. Existing output
is rejected. The scanner streams four-line FASTQ and retains only the selected
100k molecule IDs and fingerprints. It rejects unequal/scrambled mate IDs,
conflicting mate labels, changed subset bases/qualities, duplicate subset IDs,
and missing/duplicated/invented molecules in the processed partitions. It checks
ENA download MD5/size and records SHA-256 of inputs, processing reports and its
own source. Its dependency-free four-line scanner is used because no Biopython
or pysam parser was available in the checked Python environments; multiline
FASTQ is not supported. Six generated-fixture tests cover this preflight; no
actual FASTQ was executed by the agent. The shell command passes `bash -n`.

Success establishes source-pair accounting, not PCR-independent molecules,
merge correctness, physical fragment ends, damage estimates or accuracy.
Failure pauses the checkpoint for a provenance repair; do not silently rename
IDs or drop failing records. After success, verify library/treatment metadata
and obtain a traceable TAF016-specific profile before prescribing the matched
assembly run. Preserve all unmerged mates; this runner must not receive them
as independent single-fragment molecules. A merged-only comparison must state
its selection and retained fraction explicitly, not claim whole-library gains.

The published CarpeDeam empirical benchmark used damage patterns from the
source study; it does not justify recycling a simulated profile. Its simulated
processing used leeHom's ancient-DNA mode. These are provenance requirements,
not evidence that changing preprocessing will improve Anvaya's N50.
[CarpeDeam Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12557918/).

User-run result reviewed: source 6,018,075 pairs; subset 100,000 unchanged pairs;
merged 24,608; unmerged 75,392. Source archive checksums and partition identity
pass. The preflight script SHA-256 matches its saved manifest entry (recorded
under an absolute WSL path). Runtime 84.51 s, peak RSS 68,012 KiB. Exactly 70,836
of 200,000 source records are shorter than 31 bp; molecule retention cannot be
inferred by counting these records independently.

The comparator supplementary metadata identifies the library as double-stranded
and untreated. Published damage evidence was retrieved from the source study
at commit `e8e75a695dae148866e3ce496a4efd893c45ec72`:
[collated DamageProfiler table](https://github.com/jfy133/Hominid_Calculus_Microbiome_Evolution/blob/e8e75a695dae148866e3ce496a4efd893c45ec72/00-documentation.backup/14-damageprofiler_screening_3p_5p_summaries_20191113.csv).
All 175 TAF016 rows are zero, with no observation counts. Local downloaded table
SHA-256 is `e90ebf9a687deb63aca5b0cd18ce924861f73774ca4133d6a8e8954857af3f94`.
Separate default/ancient MaltExtract damage summaries have only one supported
node (`uncultured_bacterium`, 9,670/333 considered matches), without per-position
denominators; the ancient subset is damage-selected. These cannot establish a
whole-library zero-damage or unbiased damage profile. Downloads are ignored local
evidence under `results/taf016-published-*`; no reads were processed by the agent.

Input provenance is ready; empirical damage-aware assembly remains pending a
traceable library-specific profile and physical-end/preprocessing verification.
Do not run the EMN001 command with renamed TAF016 input or substitute a zero
profile. No algorithm or threshold changes follow from this preflight.

### TAF016 damage-count workflow (2026-09-29)

A second local search found no empirical TAF016 `.prof`, mapDamage count file
or mapped BAM. The `.prof` files under `results/` are EMN001 or generated
fixtures; the tools' example profiles are not library estimates. No usable
profile was recovered from the published TAF016 summaries described above.

`experiments/taf016_damage_counts.py` prepares a fresh count checkpoint using
AdapterRemoval 2.3.4, BWA 0.7.18 and samtools 1.21 already installed. mapDamage
2.2.3 and pysam 0.23.3 were installed in an isolated ignored environment:

```bash
python3 -m venv results/taf016-profile-tools-venv
results/taf016-profile-tools-venv/bin/pip install mapdamage==2.2.3 pysam==0.23.3
```

Installation is already complete on this host. Run only this command now:

```bash
cd /mnt/e/Projects/anvaya
/usr/bin/time -v bash experiments/run_taf016_damage_counts.sh
```

The wrapper limits virtual memory to 8 GiB and execution to one hour. It refuses
to reuse `results/taf016-damage-counts-100k-v1`. The existing 474 Mb EMN001
reference panel is used only as a declared bacterial/archaeal mapping proxy;
it is not a known TAF016 origin panel or independently verified empirical truth.
The reference file is hashed, BWA indices are built in the output directory,
and mapDamage receives a local reference copy. Input data and adjacent reference
indices are not changed. No mapping-selected assembly input is emitted.

AdapterRemoval uses deterministic merging (equal-quality disagreements become
N), minimum retained length 1 bp, overlap 11 bp and no quality/N end-trimming
flags. This is a distinct preprocessing arm; it is not unchanged raw evidence
or an improvement over fastp by assumption. Raw source files and AdapterRemoval's
unmerged/singleton/discarded outputs remain available. Only complete collapsed
fragments are mapped; unexpected collapsed-truncated output fails. The known
`M_` merged-ID annotation is removed exactly once and checked against source IDs,
including when an original source ID itself begins with `M_`. The output reports
source pairs, merged fraction and merged lengths without a 31 bp length filter.

BWA aln uses disabled seeding (`-l 1024`) and fixed `-n 0.01`; the high-confidence
count cohort requires primary MAPQ>=30 full ungapped alignments. Low-MAPQ,
unmapped and clipped/gapped counts are reported separately. samtools removes
coordinate duplicates only from the profiling BAM; it does not deduplicate the
assembly cohort. Such duplicate removal may collapse distinct molecules and
does not establish PCR-independent counts. The mapping/length selection creates
an easy-read and reference-coverage bias that must be retained in interpretation.

mapDamage collects 20 end positions at base Q>=20, with `--no-stats`. Its Pos=1
becomes raw-end distance zero; SAM coordinates are 1-based, pysam intervals
0-based half-open. Numerators and reference C/G opportunities are pooled across
both strands and retained per reference. Zero opportunities become null frequency,
not zero damage. No eligible mapping stops the run without producing a profile.
The pipeline emits `counts.json`, the original `mapdamage/misincorporation.txt`,
tool logs, a filtered/deduplicated BAM and a manifest with commands, versions and
input/output/source/tool hashes. It emits no `.prof` and performs no base rescaling.

Review support counts, retained fraction, background substitutions, terminal
decay, reference heterogeneity and preprocessing before fitting/exporting a
profile. Observed mismatch rates contain sequencing error and reference
divergence as well as damage; they are not automatically the damage probabilities
that Anvaya composes with FASTQ error probabilities. Do not waive weak support,
reinterpret absent denominators as zero, or change mapping gates to obtain a
desired profile. If support is inadequate, stop and review reference/profile
acquisition explicitly before proceeding. No assembly-quality result follows
from a successful count run.

Verification: four tests passed, including the real external-tool chain on
freshly generated paired reads and a generated reference. Both orientations
recover 14/40 C>T observations at distance zero and 14/40 G>A; one duplicated
coordinate is removed (41 mapped records to 40). A no-support fixture fails
without generating a zero profile; other tests check weighted pooling, null
denominators and invalid counts. No empirical reads were executed by the agent.
The user-run shell wrapper passes syntax validation. Production code is unchanged.

Method sources: [AdapterRemoval v2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4751634/),
[mapDamage2 paper](https://doi.org/10.1093/bioinformatics/btt193), and
[mapDamage table and paired-end documentation](https://ginolhac.github.io/mapDamage/).

Actual count result reviewed: the user run exited zero in 18:13.05 with peak
RSS 1,978,864 KiB. Both runner/helper source hashes and the saved counts and
mapDamage table hashes match the manifest. There are 38,815 merged fragments
(2,597,437 bases; 29,995 >=31 bp). This does not demonstrate an improvement over
the different fastp processing arm or an assembly improvement.

Mapping is fully accounted for: 31,938 unmapped, 6,638 low MAPQ, 207 clipped or
gapped and 32 eligible; coordinate duplicate removal leaves 25. Only 0.0644%
of merged fragments support the count profile, across 21 reference sequences.
At raw-end distance zero (mapDamage Pos=1), observed 5p C>T is 0/7 and 3p G>A
is 0/5. Across all 20 positions, opportunities range from 2 to 11 per end/site.
No usable whole-library profile can be inferred from this selected set; its
terminal zeros must not be exported as zero damage. The tool's low-damage
warning does not establish low biological damage given these denominators.

The workflow passed operational verification; the profile-support gate failed.
Stop this reference-panel attempt. Review acquisition of a sample-relevant
reference or independent library-specific profile before any further actual
mapping run. Do not relax gates or automatically scale up the same proxy panel.
No new actual-data command, `.prof`, assembly run or algorithm change follows
from this outcome. Paired input provenance remains verified.

This experiment implements the active 2026-09-28 roadmap decision. The user
runs actual datasets. A known-failing research candidate may be measured here,
but real-data gains do not erase its synthetic failures or authorize production
integration. No assembly thresholds or graph algorithms change in this runner.

Run from `/mnt/e/Projects/anvaya` in the existing Linux/WSL environment:

```bash
bash experiments/run_emn001_matched_benchmark.sh smoke \
  results/emn001-matched-smoke-1000-v1
```

This uses the existing exact 1,000-record cohort, the saved EMN001 damage profile,
and the installed CarpeDeam comparator. Each arm has a 300-second timeout and an
8,192 MiB per-process virtual-address-space limit inherited by child processes.
This is not an aggregate RSS limit. GNU time records elapsed time and peak RSS.
The output directory must not exist. A smoke verifies operation; its N50 is not
an assembly-quality conclusion. Share the directory/result before proceeding.

After the smoke is reviewed, the matched cohort command is:

```bash
bash experiments/run_emn001_matched_benchmark.sh cohort \
  results/emn001-matched-cohort-50000-v1
```

The 50k run evaluates the exact cohort already used by the saved comparator,
reruns all arms, and invokes the installed MetaQUAST with the existing combined
reference. Each arm and the evaluator has a 1,800-second timeout. Failed arms
retain logs and are excluded from successful-output metrics; other arms continue.
The runner returns nonzero if any requested arm/evaluator fails. Do not interpret
a partial comparison as a passing assembly gate or increase resource caps before
reviewing its failure logs.

The user-run 50k assemblies completed, but MetaQUAST reached its timeout after
finishing the combined-reference report and while partitioning contigs. Its
overall status stays incomplete; the completed combined report is available.
Both assemblers remained below 500 bp. This activates one nested input-size
checkpoint:

```bash
bash experiments/run_emn001_matched_benchmark.sh depth \
  results/emn001-matched-depth-100k-v1
```

`depth` uses the existing 100k-min31 file without truncation (the manifest records
its actual filtered count) and verifies retention of all prior 50k read IDs,
bases and qualities before launching. Algorithms, profile and length threshold
stay fixed. The four assembly arms have the same 1,800-second limits. This stage
does not run reference evaluation: it measures the input-size response and
records accuracy as unevaluated. Review this response before another evaluator
run or any further depth experiment. Nesting does not establish uniform coverage
growth or unchanged taxon proportions, and the cohorts are not independent.

The nested run has now completed with 97,964 reads and unchanged retention of
all prior 50,000 reads. All-record N50 is 70/73/75 bp for production/raw
exact/constrained; longest contigs are 386/660/583 bp. CarpeDeam reaches 660 bp
and has four >=500 bp contigs, versus one in each research arm. No arm reaches
1,000 bp. These length results do not establish improved accuracy.

Evaluate the saved outputs without rerunning assembly:

```bash
cd /mnt/e/Projects/anvaya
test ! -e results/emn001-matched-depth-100k-quast-v1 && \
/usr/bin/time -v timeout --kill-after=30s 2h \
  /root/miniforge3/envs/quast/bin/quast.py \
  results/emn001-matched-depth-100k-v1/input.fasta \
  results/emn001-matched-depth-100k-v1/production/consensus.fasta \
  results/emn001-matched-depth-100k-v1/raw_exact/consensus.fasta \
  results/emn001-matched-depth-100k-v1/constrained/consensus.fasta \
  results/emn001-matched-depth-100k-v1/carpedeam/consensus.fasta \
  --labels input,production,raw_exact,constrained,carpedeam \
  -r data/carpedeam_p0/simulated/synth-EMN001/upload/synth-EMN001/refs/all.fa \
  --min-contig 31 --min-alignment 65 --min-identity 90 --threads 2 \
  -o results/emn001-matched-depth-100k-quast-v1
```

The installed QUAST 5.3.0 executable and these options were checked locally.
This uses the same combined reference and length/identity thresholds as the
previous combined-reference report; it omits MetaQUAST's subsequent reference
partitioning. Its default ambiguity policy is `one`, whereas MetaQUAST's earlier
combined-reference run used `all`. Therefore error rates, reference coverage and
duplication cannot be compared across those runs as a pure depth effect. Compare
arms within this evaluation. Neither policy establishes true strain origin.
The two-hour wall-time bound applies only to evaluation. It replaces the
30-minute evaluator limit after review established that the previous combined
analysis completed and the timeout occurred during later partitioning. Timeout
exit code 124 means incomplete evaluation, not a passing gate. The existing
benchmark manifest remains unchanged and still records its assembly-only status.
Share `report.tsv` and `quast.log` in the new directory, including any errors.
Rates use different aligned subsets; inspect aligned length, genome fraction,
duplication, unaligned bases and alignment ambiguity alongside mismatches and
misassemblies. The 65 bp alignment threshold limits evaluation of shorter reads.
Then trace the fixed four comparator >=500 bp contigs; do not start another
algorithm or depth sweep before that evidence is reviewed.

User-run evaluation reviewed (2026-09-28): QUAST 5.3.0 finished in 17:59 with
zero nonfatal errors. The one warning concerns the fragmented reference
(20,580 records). Results below are from this same `ambiguity=one` evaluation:

| Metric | Production | Raw exact | Constrained | CarpeDeam |
| --- | ---: | ---: | ---: | ---: |
| All-record N50 (bp) | 70 | 73 | 75 | 134 |
| NA50 (bp) | unavailable | 69 | 71 | 133 |
| Total aligned length (bp) | 2,272,570 | 2,378,761 | 2,359,943 | 1,431,338 |
| Covered reference bases | 1,958,251 | 1,976,608 | 1,978,048 | 1,370,327 |
| Mismatches / 100 kbp | 340.58 | 358.84 | 374.42 | 342.62 |
| SNP counts | 7,740 | 8,536 | 8,836 | 4,904 |
| Ambiguously mapped contigs | 9,496 | 9,713 | 9,453 | 4,780 |

All arms have zero reported misassemblies. This does not establish strain safety
for short sequences. The constrained arm gains only 1,440 covered reference
bases over raw exact while its aligned length decreases by 18,818 bp and its
reported SNP count increases by 300. These are aggregate mapping comparisons
on different aligned subsets, not a causal count of introduced errors. The
candidate has not demonstrated the required continuity/accuracy/recovery benefit
and its failed synthetic gate remains in force.

The fixed four >=500 bp comparator targets were inspected in saved coordinates
and contig reports. QUAST coordinates are 1-based inclusive; reference intervals
below were explicitly converted to 0-based half-open:

| Comparator ID | Reference record suffix | Reference interval | Aligned length / identity | Interpretation |
| --- | --- | --- | --- | --- |
| 1477 | GCF_001815865.1__seq-24 | [233039,233603) | 564 bp / 100% | One reported alignment; primary missed-extension target |
| 3504 | 3300008506_29__seq-62 | [5211,5868) | 657 bp / 99.70% | Raw exact unitig_11791 covers the same interval at 99.85%; not an unrecovered long interval |
| 3676 | GCF_001815865.1__seq-2 | [726,1258) | 532 bp / 95.30% | Lower identity; do not treat length alone as a desirable target |
| 5514 | GCF_001815865.1__seq-13 | [2134,2717) | 583 bp / 99.66% | Two significant alternative alignments; origin remains ambiguous |

For 1477, all saved reported alignments, including alternatives, identify 16
input records overlapping the chosen reference interval. Their longest individual
overlap is 114 bp; the best production/raw-exact/constrained overlaps with the
interval are 237/237/261 bp. Counts are mapping proxies and exclude short or
unreported alignments; they are not the complete graph neighborhood.

Raw exact fragments unitig_47012 and unitig_8693 have a 69 bp identical aligned
intersection; unitig_8693 and unitig_28465 have a 30 bp identical aligned
intersection. Their full output lengths differ from aligned lengths (263/262
and 94/93 bp for the first two). Comparisons first select QUAST's stated query
interval and reverse-complement reverse alignments; comparing unadjusted full
suffixes/prefixes would falsely report many mismatches from a one-base shift.
The next intersections are 94 bp with one mismatch, then 25 bp with zero
mismatches. The last is below Anvaya's fixed 30 bp overlap requirement; omitted
short reads or alternative paths may still bridge it. This is evidence for a
specific boundary/overlap investigation, not permission to trim reads, relax
thresholds or infer the complete cause from reference coordinates.

Next: trace original molecule support and candidate/reduction/path decisions
for target 1477, distinguishing terminal discrepancies, genuine branch ambiguity
and absent >=30 bp bridges. Preserve full raw sequences, qualities and offsets.
Any actual-read graph execution is user-run. Choose one mechanism only after
this trace establishes the loss, with an independent synthetic regression and
the existing safety gates before a matched retest. Do not start another global
correction or depth sweep, or rerun QUAST merely to obtain a better-looking rate.

### Focused extension trace

`experiments/trace_exact_extensions.py` implements this bounded checkpoint.
It rebuilds the unchanged raw exact graph on the entire saved cohort, without
references or mapping-based input selection. Only reporting is restricted to
the five saved fragments at comparator target 1477. Their complete provenance
selects 27 focused raw records, including short records omitted by QUAST's
alignment cutoff. Incident edges retain outside neighbors from the full graph.
The trace checks the original input/source hashes, every saved pre-consensus
sequence and the focused raw provenance before writing a result. Any difference
fails rather than silently reviewing a different graph. No consensus or
assembly thresholds are changed.

Run from Linux/WSL:

```bash
cd /mnt/e/Projects/anvaya
(
  ulimit -v 8388608
  export PYTHONPATH=src:experiments
  /usr/bin/time -v timeout --kill-after=30s 180s \
    python3 experiments/trace_exact_extensions.py \
    --benchmark results/emn001-matched-depth-100k-v1 \
    --contigs unitig_47012,unitig_8693,unitig_28465,unitig_1283,unitig_64058 \
    --output results/emn001-1477-exact-trace-v1.json
)
```

The output must not exist. The virtual-address-space limit is 8,192 MiB per
process; the wall-time bound is 180 seconds. Exit 124 means timeout, not a
passing trace. The command was checked with `--help`, and the complete CLI ran
on a generated synthetic benchmark. The actual cohort remains user-run.

The JSON includes source/input/trace hashes, unitig layouts, global branch
degrees, all incident candidate edges with reduction status, original sequences
and qualities, and all raw-to-topology placements for reported nodes. Offsets
and mismatch positions are 0-based; mismatch positions refer to the explicitly
oriented topology sequences. An exhaustive raw-dovetail oracle runs only on
the 27 focused records and projects each dovetail through every containment
placement. Reverse-complement mirrors are correlated observations; stage counts
are not independent biological replicates or complete cohort-wide loss rates.

Outcome decisions:

- `exact_parent_edge_absent`: a proper projected parent overlap is exact but
  absent from the candidate index. Investigate discovery/geometry and require
  an independently generated failing regression before changing that code.
- `parent_sequence_disagreement`: an exact raw overlap becomes inexact when
  extended to maximal parents. Inspect the exported original bases, qualities,
  orientations and alternative placements; do not label the difference damage
  or authorize correction from the reference alone.
- `alternative_maximal_parent_dovetail`: the candidate selected a different,
  longer exact overlap. Preserve repeat/offset ambiguity; this is not a proven
  index omission.
- `transitively_removed`: inspect equal shift and spelling of the alternate
  path before treating removal as a loss.
- `spelled_in_unitig`: discovery/reduction retained the overlap. Inspect reported
  branch degrees and surrounding alternatives for the output boundary.
- `within_same_topology_node` or `not_a_proper_parent_dovetail`: containment or
  parent geometry absorbed the raw relation; it is not a missing proper edge.
- `not_spelled_in_linear_output`: check whether this is a cycle-closing edge
  before claiming an extraction bug.

Verification: seven new synthetic tests passed, along with twelve existing exact
graph and three complete-provenance tests (22 total). The new terminal-discrepancy
fixture reproduces an exact 35 bp child overlap whose 40 bp parent overlap has
one mismatch, in both orientations. It demonstrates the distinction from index
loss; it does not identify the cause at the real locus. No assembly algorithm
changed, no assembly-quality gate passed, and the wider candidate safety failures
remain in force. After the user-run trace, implement only its demonstrated loss
mechanism; do not infer a cohort-wide N50 improvement from this one interval.

The design follows the separation of overlap construction, graph simplification
and output described by [SGA (Simpson and Durbin, 2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290790/)
and retains the mixed-genome caution discussed by
[CarpeDeam (Kraft et al., 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12557918/).
These publications do not validate Anvaya's diagnostic classifier or predict a
benefit; those require the local tests and subsequent matched evaluation.

### Trace outcome and rejected local trial

The actual trace completed and reproduced the saved graph. Its stage counts are
34 spelled, two transitive, eight same-node and ten parent-sequence disagreement
projections. The disagreements all involve parent 29941; no absent exact parent
edge or unexplained unspelled reduced edge was reported. Ten directed projections
are not ten independent failures: orientations and child witnesses repeat the
same parent mismatch. No production algorithm was tested on the actual cohort
by the agent.

An independently generated synthetic fixture then showed that production's
damage model accepts the supported terminal mismatch, while equivalent nested
containments create a branch. A trial composing exact containment placements
onto maximal parents recovered its correct 129 bp sequence, but failed four of
48 unchanged development cases, including 51 previously correct coordinate
states lost in a clean strain case despite N50 increasing 228→243 bp. The
trial was reverted; production source matches the pre-trial snapshot byte for
byte. Detailed failures and the stop decision are in the active roadmap.

No additional actual FASTQ command is authorized for this failed trial. Retain
the new generated regression as an explicit expected failure and its passing
internal-allele/duplicate-molecule controls. Existing graph/trace tests also pass.
The next planned empirical checkpoint requires TAF016-specific input and damage
profile verification, not reuse of the EMN001 profile. Do not rerun the focused
trace or restart containment variants to force a passing result.

## Arms and outputs

- `joint_frontier/`: opt-in joint raw consensus of consistent fork contexts after
  quality-exact and supported joins. Its 2026-10-12 incremental development gate
  passed 48/48 safety comparisons with one continuity benefit. The full pilot
  subsequently failed the >=20% contiguity target (damaged overall N50 139->139,
  NGA50 212->215; clean unchanged), so this arm is parked for reproducibility.
  Inherited baseline failures still block production. It retains one owner per parent and all raw
  ancestry, and rejects unresolved whole contexts. Default arms are unchanged.
- `input.fasta`: original reads, for length distribution and reference evaluation.
- `production/`: the current `damage-assemble` CLI, including its output contract.
- `raw_exact/`: exact graph on unchanged reads, followed by original-read consensus.
- `constrained/`: the existing phase-first normalization plus cumulative path
  constraints, followed by original-read consensus. This candidate still fails
  the frozen synthetic coordinate gate.
- `carpedeam/`: external safe-mode comparator using the existing audited wrapper;
  it supplies no topology or sequence to Anvaya.

All assembled outputs use the same 31 bp minimum length; the input distribution
retains all source reads. Every Anvaya arm emits `before.fasta`, `consensus.fasta`,
`assembled.fasta`, and `unresolved.fasta`. Consensus includes both partitions;
supported means at least two distinct uniquely placed raw molecules. This is
not an independent correctness criterion. CarpeDeam does not expose equivalent
raw placements, so its output must not be labeled an equivalent supported set.

Research arms retain full alternative placements in `provenance.tsv`, separately
from the votes in `placements.tsv`. Offsets are 0-based; raw intervals are
half-open. Missing raw graph placements fail the arm. Duplicate input identifiers
are rejected. The runner treats each single/merged record as one molecule; do
not supply paired mates or use it for TAF016 until molecule identity, preprocessing
and a TAF016-specific damage profile are verified.

## Reading the result

For the controlled *B. subtilis* 168 pilot, the user-run checkpoint is:

```bash
cd /mnt/e/Projects/anvaya
/usr/bin/time -v bash experiments/run_bsub_joint_frontier.sh
```

This runs fresh `supported_joins` and `joint_frontier` arms on the identical
clean/damaged 270,348-read cohorts, using their original profiles and QUAST.
The recorded 2026-10-12 checkpoint completed; this command is historical and
should not be rerun to seek a different outcome without a new review decision.
Outputs are `results/bsub168-5x-joint-frontier-{clean,damaged}-v1`. Existing output
directories are refused. Compare `metrics.tsv`, `metaquast-results/report.tsv`
and raw provenance/diagnostics together. Overall N50/NGA50, reference recovery,
accuracy, duplication and >=1 kb bases are required; supported-only N50 is
secondary. The synthetic development benefit was small (N50 226->229, longest
compatible-origin 330->445), so do not claim the >=20% cohort target is achieved.
Await this checkpoint before any further mechanism. Full FASTQs are user-run.

`metrics.tsv` reports contig counts, total bases, N50, auN, longest sequence and
bases in contigs at least 500/1,000 bp. Anvaya all-record and supported/unresolved
rows remain separate so filtering cannot masquerade as assembly improvement.
`summary.json` includes arm status, commands, elapsed time, unresolved fraction
and output/input base ratio. The latter is not unique recovery or duplication.

`manifest.json` records source/input/profile/tool SHA-256 values, Python version,
Git revision, settings, cohort count and candidate limitations. Source hashes
identify the actual dirty workspace; Git revision alone does not. Each arm has
stdout/stderr and GNU-time logs. CarpeDeam's diagnostics also record its binary,
help and output hashes and fixed safe-mode options. A reference/evaluator pair
must be supplied together; absent reference evaluation is explicitly recorded.

The cohort's `metaquast-results/combined_reference/report.tsv` supplies reference
recovery, duplication, mismatches, indels, misassemblies and aligned-contiguity
metrics. Read counts and denominators alongside error rates. Ambiguous mappings
and absent NA50 must remain unresolved. EMN001 is simulated; empirical TAF016
reference mappings will be proxies rather than known read origins.

Inspect both continuity and recovery before selecting the next mechanism. If the
comparator extends well-supported overlaps that Anvaya misses, identify whether
discovery or extraction is the dominant cause. If both are fragmented, assess
connectivity and depth before changing the assembler. Do not launch another
correction/filtering/threshold variant from smoke N50 alone.

## Verification

The runner is tested on newly generated small synthetic FASTQs, including all
three Anvaya arms, balanced output partitions, duplicate IDs, oversized input,
timeouts and failed-process logs. External comparator/evaluator operation is
also checked using a generated fixture. These checks establish harness behavior,
not improved assembly quality on EMN001 or TAF016.

Verification completed: five harness tests passed and the shell wrapper passed
`bash -n`. A generated 120-read fixture completed all four assembler arms and
MetaQUAST (exit status zero). Its local results are under
`results/matched-benchmark-synthetic-smoke-v1/benchmark/`. No actual dataset was
executed by the agent.
