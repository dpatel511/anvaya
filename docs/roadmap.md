# Roadmap

Agreed 2026-12-04/05, recalibrated 2026-12-27. The dated research record up to
2026-10-15, including the stopped and negative experiments, is in
[the roadmap history](roadmap_history.md).

## Scope

Agreed 2026-10-01: single-species ancient bacterial assembly with one
predominant strain, untreated double-stranded libraries, merged fragments
(31–200 bp), reference-free layout, supplied damage profiles and unchanged raw
reads as evidence. Community assembly, taxonomic read recruitment, strain
separation, scaffolding and damage-profile estimation inside the tool are
deferred. Narrowing the scope does not fix the earlier metagenome failures;
they stay recorded in the history.

Anvaya does not call or bundle MEGAHIT, SPAdes or CarpeDeam in its own assembly;
they are benchmark comparators. Agreed 2026-12-27: read correction and consensus
are also standalone commands, and the consensus may be run on contigs from any
assembler.

## Target claim

Agreed 2026-12-05, comparator raised 2026-12-27, and not yet shown on the M1
matrix: accuracy with a contiguity floor.

- **Accuracy (M4):** fewer damage-induced errors than the best of three re-mapping
  arms (the nf-core/mag freebayes recipe, BCFtools with damage-rescaled qualities,
  and plain BCFtools), with every damage-aware arm given the same profile. Every
  base carries raw-read evidence and a calibrated confidence.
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

M1 and M2 can run in parallel, but no change is judged until both are done.
Proposed 2026-12-27: M4 no longer waits for M3, because the consensus is judged on
fixed contigs. The first M3–M5 issues were opened on 2026-12-27.

| Milestone | Question | Pass | Issues |
|---|---|---|---|
| M0 Secure the work | Is the current state reproducible? | October work committed, environment file, CI green, failing test triaged, README and research question rewritten | #63–#67, #78 |
| M1 Benchmark | Where do Anvaya and the comparators stand? | Matrix generated and run (below), parameters fitted to the development dataset, one descriptive real-data run | #68–#72, #87, #88, #101, #102 |
| M2 Acceptance gates | What counts as better? | Tiers A–C written down, gate evaluator, synthetic matrix kept as Tier A | #73–#75 |
| M3 Contiguity floor | Does damage-aware read correction, then graph cleanup, make contigs grow with depth? | Median NGA50 at 10x and 20x ≥50% of low-k MEGAHIT, no new misassemblies | #89–#91, #104, #105 |
| M4 Accuracy (headline) | Does raw-read damage consensus make fewer errors than the best re-mapping consensus? | Fewer mismatches per 100 kbp than the best of the three arms under moderate and heavy damage, no genome-fraction loss, calibrated confidence, held-out real-data gate | #92–#97 |
| M5 Usability and a second organism | Can users run Anvaya without hand-made damage profiles? | Criteria to be agreed before M5 starts | #98–#100, #103 |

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
- Assembly arms: Anvaya production; quality-exact; MEGAHIT with a pinned low
  k-list and `--min-contig-len 100`; CarpeDeam safe mode through the audited
  wrapper.
- Consensus arms, all on the same MEGAHIT contigs: plain BCFtools; the nf-core/mag
  recipe; BCFtools with damage-rescaled qualities; Anvaya's consensus. The true
  generating damage profile is supplied as an explicit oracle to every
  damage-aware arm. Recipes and versions are frozen in #87.
- QUAST `--min-contig 100` for every arm, repeated at 500 because users usually
  drop shorter contigs. Reported: NGA50, largest alignment, genome fraction,
  duplication, misassemblies, mismatch and indel rates, runtime and peak RSS, plus
  residual errors split into damage-type (C→T, G→A) and other, by mapped depth and
  by distance to the contig end.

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
at a time, each judged by the gates. The pilot below shows the graph itself is not
the bottleneck; uncorrected errors are:

1. Damage-aware k-mer read correction (#89), scored on true fixes, bases broken,
   and misassemblies at near-identical repeats (#90). Bases are corrected, reads
   are never dropped, and raw reads stay unchanged for consensus.
2. String graph on the corrected reads at minimum overlap 20 bp (#91). At 10x the
   error-free ceiling falls from 59% of MEGAHIT at 20 bp to 28% at 25 bp.
3. Coverage-aware tip and bubble removal.
4. Raw-read damage consensus.

If steps 1–3 together leave 10x NGA50 below 1 kb, the fallback is to revive Anvaya's
own de Bruijn graph assembler (commit `d411b31`) with several k values.

### Pilot of 2026-12-27

One development seed (424242, not a matrix seed), the M1 region and generator,
oracle profile. It sets direction only; no claim rests on it. NGA50 in bp and
mismatches per 100 kbp from QUAST 5.3.0 `--min-contig 100`; MEGAHIT 1.2.9 with
k 15, 21, 27, 31, 41, 51, 61.

| Reads | MEGAHIT NGA50 | MEGAHIT | + BCFtools | + BCFtools, rescaled qualities | + Anvaya likelihood |
|---|---|---|---|---|---|
| 5x moderate | 471 | 50.9 | 53.0 | 27.7 | 25.3 |
| 5x heavy | 319 | 132.0 | 161.7 | 65.5 | 60.2 |
| 10x moderate | 5,568 | 8.9 | 7.5 | 5.7 | 5.5 |
| 10x heavy | 2,313 | 37.5 | 32.6 | 14.7 | 12.8 |
| 20x moderate | 41,908 | 4.0 | 3.3 | 2.9 | 2.7 |
| 20x heavy | 12,185 | 20.9 | 6.9 | 3.5 | 3.7 |

- **QUAST does not see contig ends.** At 10x heavy it reports 125 mismatches after
  Anvaya's likelihood; aligning the same contigs end to end gives about 350. QUAST
  leaves out 686 end bases, and 222 of the mismatches are in them. Which count
  gates M4 is open (#73).
- **Room for M4.** Counted end to end at 10x heavy, about 36 mismatches per 100 kbp
  remain, and 265 of 349 lie within 10 bp of a contig end. With reads at their true
  positions the same likelihood leaves 0.7 per 100 kbp of covered bases.
- **The margin over rescaled qualities is small.** 3–13% fewer QUAST mismatches in
  five of the six sets, and slightly more at 20x heavy. The rescaling was a pilot
  script, not mapDamage itself, and freebayes has not been run.
- **Low depth.** At true positions and depth 2 (5x heavy), the damage-aware call
  makes 83 errors per 100 kbp and a damage-blind one 2,226. The current consensus
  makes no call below three molecules.
- **Anvaya today.** At 10x heavy, production reaches NGA50 118 with 666 mismatches
  per 100 kbp, quality-exact 162 with 738, and CarpeDeam 461 with 357.
- **Room for M3.** On error-free reads the exact string graph at 20 bp reaches
  NGA50 9,309 at 10x (MEGAHIT 15,703) and 85,511 at 20x (91,886). At 10x that
  is 59% of MEGAHIT with perfect reads, close to the 50% floor.
- **Correction.** A throwaway k-mer corrector fixed 94% of wrong bases at 10x heavy
  and raised the string graph's NGA50 from 173 to 728 (both at 20 bp).
  It also broke about 10,000 correct bases, so it is evidence that correction helps,
  not a usable method. The string graph then had 60 misassemblies; 57 of them came
  from walking through repeat branches (#101), and stopping at branches left 3 with
  NGA50 699.
- **Quality-exact made no corrections here.** Its end guard covers the whole read
  when the profile has 150 rows (#102), so these figures equal raw-exact.

## Decision notes

- **M0:** done. #63 (PR #77), #78 (PR #79), #66 (PR #80), #64 (PR #81),
  #65 (PR #82), #67 (PR #83).
- **M1:** open. Done: #68 (PR #84), #69 (PR #85), #70 (PR #86). The 27 read sets
  are generated; the arms have not been run on them.
- **M2:** not started.
- **M3:** not started.
- **M4:** not started.
- **M5:** not started.
