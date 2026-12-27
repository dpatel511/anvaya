# Roadmap

Agreed 2026-12-04/05. The dated research record up to 2026-10-15, including
the stopped and negative experiments, is in [the roadmap history](roadmap_history.md).

## Scope

Agreed 2026-10-01: single-species ancient bacterial assembly with one
predominant strain, untreated double-stranded libraries, merged fragments
(31–200 bp), reference-free layout, supplied damage profiles and unchanged raw
reads as evidence. Community assembly, taxonomic read recruitment, strain
separation, scaffolding and damage-profile estimation inside the tool are
deferred. Narrowing the scope does not fix the earlier metagenome failures;
they stay recorded in the history.

MEGAHIT, SPAdes and CarpeDeam are benchmark comparators only, not parts of
Anvaya.

## Target claim

Agreed 2026-12-05 and not yet measured: accuracy with a contiguity floor.

- **Accuracy (M4):** fewer damage-induced errors than assembly followed by read
  re-mapping and BCFtools consensus, with per-base raw-read evidence and
  damage-aware confidence for every base.
- **Contiguity floor (M3):** median NGA50 at 10x and 20x of at least 50% of
  low-k MEGAHIT on the M1 benchmark.

Anvaya is not described as more contiguous than MEGAHIT or CarpeDeam unless
that is measured.

## Acceptance gates

Agreed 2026-12-04. The full definition will be written in #73; in short:

- **Tier A (blocking, structural):** no new misassemblies, mosaic or copy-switch
  contigs; repeat regressions and unit tests pass; output is deterministic;
  projection-only changes keep the primary FASTA byte-identical. The small
  synthetic matrix is kept as this fast check (#75).
- **Tier B (blocking, against current production):** on the M1 benchmark
  (median across seeds, depths of 5x and above, clean and damaged), genome
  fraction drops by at most 0.5 percentage points, and mismatches per 100 kbp
  and duplication rise by at most 5%.
- **Tier C (needed for promotion):** median NGA50 or largest alignment rises by
  at least 20% at 10x and 20x in both clean and damaged arms, against the
  better of current production and the best existing experimental arm
  (quality-exact on the 2026-10 pilot).
- **Reported, not blocking:** strain panels, contamination panels, 2x depth and
  per-coordinate loss and discordance.

## Milestones

M0 comes first. M1 and M2 can run in parallel after it, but no assembly change
is judged until both are done. Issues for M3–M5 are opened when M2 is done.

| Milestone | Question | Pass | Issues |
|---|---|---|---|
| M0 Secure the work | Is the current state reproducible? | October work committed, environment file, CI green, failing test triaged, README and research question rewritten | #63–#67, #78 |
| M1 Benchmark | Where do Anvaya and the comparators stand? | Matrix generated and run (below), parameters fitted to the development dataset, one descriptive real-data run | #68–#72 |
| M2 Acceptance gates | What counts as better? | Tiers A–C written down, gate evaluator, synthetic matrix kept as Tier A | #73–#75 |
| M3 Contiguity floor | Do damage-aware read correction and graph cleanup make contigs grow with depth? | Median NGA50 at 10x and 20x ≥50% of low-k MEGAHIT | after M2 |
| M4 Accuracy (headline) | Does raw-read damage consensus make fewer errors than MEGAHIT plus re-mapping consensus? | Fewer mismatches per 100 kbp under moderate and heavy damage, no genome-fraction loss, low-confidence bases capture most remaining errors, held-out real-data gate | after M2 |
| M5 Usability and a second organism | Can users run Anvaya without hand-made damage profiles? | Criteria to be agreed before M5 starts | after M2 |

### M1 benchmark

- A contiguous 1 Mb region of *B. subtilis* 168 (NC_000964.3) containing several
  rRNA operons, pinned by 0-based half-open interval and SHA256 (#68). The full
  genome at 5x only as a scale check.
- Reads simulated with gargammel fragSim and ART (#70): log-normal fragment
  lengths fitted to the development dataset (simulated median 59 bp, 30–150 bp),
  ART HS25 paired reads merged by AdapterRemoval. Damage none, moderate and
  heavy; depths 5x, 10x and 20x; three fresh seeds never used in development;
  27 read sets.
- Damage (agreed 2026-12-06): moderate is the development dataset's own
  per-position 5′ C→T and 3′ G→A curve (terminal about 17%, background
  subtracted), heavy doubles every rate. It replaces deamSim's parametric
  Briggs model so that the generator and the supplied oracle profile are the
  same model. The M1 generator applies it itself, not deamSim, because deamSim
  applies each end's profile to the nearer half of a molecule only.
- Arms: Anvaya production; quality-exact; MEGAHIT with a low k-list and
  `--min-contig-len 100`; MEGAHIT plus reads mapped back and BCFtools consensus;
  CarpeDeam safe mode through the audited wrapper. The true generating damage
  profile is supplied as an explicit oracle.
- QUAST `--min-contig 100` for every arm. Reported: NGA50, largest alignment,
  genome fraction, duplication, misassemblies, mismatch and indel rates, runtime
  and peak RSS.

### Real data

Two public, untreated (non-UDG) double-stranded ancient bacterial datasets
(#69). Host reads are removed; reads are not selected by mapping to the target
reference, and remaining contamination is reported. Chosen 2026-12-05 after
damage checks on streamed subsamples. Every other high-coverage candidate
checked had been UDG/USER-treated.

- **Development dataset:** Byzantine Troy *Staphylococcus saprophyticus*,
  non-UDG shotgun nodule libraries SRR4885939 and SRR4885943 (PRJNA352376;
  Devault et al. 2017, eLife 6:e20983; 0.19 GB). Used in M1 only to fit fragment
  lengths and damage levels, then for one descriptive run of all arms after M1
  (not a gate).
- **Held-out dataset:** medieval Danish *Mycobacterium leprae* G749, non-UDG
  shotgun library ERR1884227 (PRJEB19769; Krause-Kyora et al. 2018, Nat Commun
  9:1569; 2.39 GB). Never used for tuning. Measured against *M. leprae* TN
  (NC_002677.1) after merging, MAPQ ≥30 and duplicate removal: 19.0x mean depth,
  95.8% of the genome at ≥10x, 6.7% of merged fragments mapped, mean fragment
  103 bp, terminal C→T about 4%. It gates M4 by random subsampling to **5x and
  10x only** (agreed 2026-12-05, because 19x cannot support a 20x subsample),
  scored against a pseudo-truth consensus built from all its reads. Reference
  bias in divergent regions, the modest endogenous share and unverified
  single-strain status are reported as limitations.

### M3 engine route

Keep the overlap/string-graph engine and build it in the style of SGA, one step
at a time, each judged by the gates:

1. Damage-aware k-mer read correction. Bases are corrected, reads are never
   dropped, and raw reads stay unchanged for consensus.
2. String graph on the corrected reads, testing minimum overlaps of 20–25 bp.
3. Coverage-aware tip and bubble removal.
4. Raw-read damage consensus.

If this route leaves 10x NGA50 below 1 kb, the fallback is to revive Anvaya's
own de Bruijn graph assembler (commit `d411b31`) with several k values.

## Decision notes

- **M0:** done. #63 (PR #77), #78 (PR #79), #66 (PR #80), #64 (PR #81),
  #65 (PR #82), #67 (PR #83).
- **M1:** open. Done: #68 (PR #84), #69 (PR #85). In progress: #70.
- **M2:** not started.
- **M3:** not started.
- **M4:** not started.
- **M5:** not started.
