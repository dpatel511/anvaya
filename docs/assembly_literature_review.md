# Literature review for accurate contig growth

Reviewed 2026-09-26. Scope: short ancient fragments, overlapping reads, mixed
strains and variable depth. This is an evidence note supporting
[the active roadmap](prototype_roadmap.md), not a second implementation contract.
No assembler changes or dataset runs were performed for this review.

Only published peer-reviewed papers support the recommendations below: eight
journal articles and one explicitly identified conference paper. Publisher/PMC
methods sections, accessible published PDFs and bibliographic records were used;
preprints, repository README claims and search-engine dates were not treated as
scientific evidence. This is a targeted methods review, not a systematic review
or a reproduction of the papers' benchmarks. Recommendations marked as Anvaya
inferences have not been validated by these publications.

## Findings and applicability

### 1. Hifiasm: retain phase information after correction

Cheng et al., **Haplotype-resolved de novo assembly using phased assembly graphs
with hifiasm**, *Nature Methods* 18, 170–175 (2021).
[Paper, DOI 10.1038/s41592-020-01056-5](https://www.nature.com/articles/s41592-020-01056-5).

Its method preserves heterozygous markers during correction, builds the graph
from phase-consistent overlaps, records inconsistent overlaps, and retains
bubbles. Reads without distinguishing markers can connect to both alternatives;
they do not become evidence that those alternatives have the same ancestry.
The method relies on long, highly accurate reads and local phasing reliability.

**Anvaya inference:** correction labels must remain available to graph traversal.
A local assignment discarded after normalization cannot constrain a later
contig. Do not assume diploidy, long-range linkage, or near-error-free corrected
reads for our metagenomic fragments. Preserving a bubble is not equivalent to
resolving which branches belong together across a conserved interval.

### 2. StrainXpress: short-read local assembly needs constrained global joining

**StrainXpress: strain aware metagenome assembly from short reads**, *Nucleic
Acids Research* 50, e101 (2022).
[Paper, DOI 10.1093/nar/gkac543](https://academic.oup.com/nar/article/50/17/e101/6625806).

The workflow combines read clustering, strain-aware local overlap assembly,
and a master overlap graph of local contigs. Global extension requires a unique
path and stops at remaining branches. Its preprocessing retains reads longer
than 70 bp after clipping, making direct transfer to our 31–200 bp input unsafe.

**Anvaya inference:** separate local correction from permission to join local
products. Candidate discovery may retain competing overlaps; final joining
needs independently justified compatibility. The paper's short-read successes
do not validate its thresholds or minimap2 sensitivity on ultrashort damaged
fragments. Its local contigs are assumed strain-specific before global joining;
Anvaya has not established that prerequisite.

### 3. CarpeDeam: damage-aware scoring does not resolve shared-sequence ancestry

**CarpeDeam: a de novo metagenome assembler for heavily damaged ancient
datasets**, *Genome Biology* 26, 372 (2025).
[Paper, DOI 10.1186/s13059-025-03839-5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12557918/).

The method incorporates damage-dependent overlap/extension likelihoods. Its
discussion explicitly identifies perfect short overlaps in sequence shared
between genomes as a source of incorrect extensions, including dominance by
abundant organisms. Safe consensus reduces misassemblies at a contiguity cost.
The authors also discuss performance differences associated with heterogeneous
damage profiles and suggest graph structures as a future direction.

**Anvaya inference:** a terminal mismatch model addresses observational damage,
not ancestry through conserved sequence. Neither 100% identity nor greater
abundance establishes the correct continuation. A single supplied profile may
also be misspecified. CarpeDeam remains a comparator, not Anvaya's backend.

### 4. Omnitigs: maximal unbranched paths are not the only possible safe output

Tomescu and Medvedev, **Safe and Complete Contig Assembly Through Omnitigs**,
*Journal of Computational Biology* 24, 590–602 (2017; online 2016).
[Paper record, DOI 10.1089/cmb.2016.0141](https://pubmed.ncbi.nlm.nih.gov/27749096/).

The paper characterizes walks shared by every reconstruction under a circular
covering-walk model. Such walks can extend beyond conventional unitigs without
arbitrarily selecting one reconstruction.

**Anvaya inference:** investigate whether output extraction unnecessarily stops
at branches even when some sequence context is common to the admissible
reconstructions. This is not permission to apply a single-genome theorem to
mixed, fragmented, erroneous observations. It is also not a mechanism for
repairing false edges. No published percentage gain is a forecast for Anvaya.

### 5. Metagenomic safety requires the appropriate reconstruction model

Obscura Acosta, Mäkinen and Tomescu, **A safe and complete algorithm for
metagenomic assembly**, *Algorithms for Molecular Biology* 13, 3 (2018).
[Paper, DOI 10.1186/s13015-018-0122-7](https://link.springer.com/article/10.1186/s13015-018-0122-7).

The paper models a metagenome as a collection of circular walks covering graph
nodes or edges, with no fixed number of genomes. Safety concerns sequences
present across all solutions to that model, rather than a chosen optimal path.
It provides theoretical characterizations and polynomial algorithms, not a
validated pipeline for noisy ancient metagenomes.

**Anvaya inference:** an unknown strain count and unequal abundance make a
single-path or fixed-two-haplotype assumption inappropriate as a general rule.
Distinguish sequence shared by possible reconstructions from assignment to one
strain. Neither unobserved genome ends nor complete coverage can be assumed.

### 6. Practical safe-walk extraction: relevant, but not automatically safe on real graphs

Schmidt et al., **Applying the Safe-And-Complete Framework to Practical Genome
Assembly**, *WABI 2024*, LIPIcs 312, article 8. Peer-reviewed conference paper.
[Published paper, DOI 10.4230/LIPIcs.WABI.2024.8](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.WABI.2024.8).

Simple omnitigs extend a nonbranching core through uniquely determined flanks.
The authors integrate extraction into Flye and wtdbg2 and observe improved
alignment-based contiguity on HiFi datasets, with some additional misassemblies.
Their analysis explicitly warns about incomplete coverage, read errors and
chromosome boundaries; the linear-genome theorem has idealized conditions.

**Anvaya inference:** this is a plausible later extraction experiment, not a
drop-in accuracy guarantee. First establish valid overlap geometry and evidence
projection. Do not revive a de Bruijn backend: the graph-extraction concept is
the relevant comparison, while applicability to our bidirected overlap graph
requires its own derivation and tests.

### 7. mapDamage2.0: damage probabilities belong to the observation model

Jónsson et al., **mapDamage2.0: fast approximate Bayesian estimates of ancient
DNA damage parameters**, *Bioinformatics* 29, 1682–1684 (2013).
[Paper, DOI 10.1093/bioinformatics/btt193](https://pmc.ncbi.nlm.nih.gov/articles/PMC3694634/).

The model estimates damage parameters from aligned observations and can rescale
qualities at bases likely affected by damage. Library preparation changes the
expected terminal pattern. The approach separates evolutionary substitutions
from position-dependent damage under stated modeling assumptions.

**Anvaya inference:** preserve raw orientation, fragment-end distances, original
qualities and molecule identity through graph transformations. Do not turn a
corrected base into a new independent high-quality observation. Profile fitting
from selected de novo overlaps would require selection-bias and calibration
checks; this paper does not establish that such fitting improves contiguity.

### 8. gargammel: validate outside the current favorable error model

Renaud et al., **gargammel: a sequence simulator for ancient DNA**,
*Bioinformatics* 33, 577–579 (2017; online 2016).
[Paper, DOI 10.1093/bioinformatics/btw670](https://academic.oup.com/bioinformatics/article/33/4/577/2608651).

The simulator separates fragment generation, postmortem damage and sequencing
simulation, including user-specified positional damage patterns.

**Anvaya inference:** retain tiny fixtures for exact geometry and provenance
tests, but require an independently generated challenge before promotion. Our
current fixture assigns ordinary errors Q10; its easy separation of such errors
from high-quality variation is favorable to correction. Test empirical fragment
lengths, overlapping quality distributions, mixed damage levels and unequal
strain abundance. Using a published simulator is not itself proof that a chosen
simulation matches a particular ancient library.

### 9. QUAST: evaluate accurate continuity, not N50 in isolation

Gurevich et al., **QUAST: quality assessment tool for genome assemblies**,
*Bioinformatics* 29, 1072–1075 (2013).
[Paper, DOI 10.1093/bioinformatics/btt086](https://pmc.ncbi.nlm.nih.gov/articles/PMC3624806/).

QUAST evaluates reference alignment, misassemblies and aligned-block continuity;
NA50 addresses the fact that erroneous concatenation can inflate N50. It also
reports ambiguously aligned contigs.

**Anvaya inference:** retain all-record N50, but require aligned-contiguity,
unique correct-base recovery, minority-allele retention, duplication and error
metrics alongside it. Short ambiguous mappings are not origin truth. Keep our
existing coordinate gate while reporting separately whether a failure is missing
sequence, incorrect sequence or unresolved attribution. Do not silently redefine
the gate to make a candidate pass.

## Decision for Anvaya, based on this evidence

The last experiment establishes a useful high-depth unique-template benefit,
not a general strain-safe assembler. Nine unchanged clean cases also fail the
production comparison. That observation implicates an inherited graph/output
or evidence-attribution difference; it does not, by itself, locate a bug.
Literature cannot identify which line of our implementation caused those losses.

The next implementation should address two explicit contracts, in this order:

1. **Evidence survives output extraction.** Reproduce one clean failing fixture
   and trace each lost 0-based reference coordinate through raw placement,
   topology placement and emitted sequence. The production implementation must
   not receive reference coordinates. Tests must distinguish bases absent from
   every output from bases still present but lacking resolvable origin evidence.
   Fix demonstrated coordinate/provenance errors with small regressions before
   changing the path algorithm. Do not solve this by arbitrary read ownership,
   copying raw singletons everywhere, or removing difficult evaluation sites.
2. **Phase constraints survive graph transformations.** Keep evidence for both
   compatible and conflicting alternatives attached to graph paths. A shared
   segment may participate in alternative paths, but its molecule observations
   must not be counted as fresh independent support at each appearance. Continue
   across a conserved interval only when observed molecule linkage justifies
   the branch relationship; otherwise retain alternatives and stop linear
   extension. This is an Anvaya design requirement, not a theorem from hifiasm.

Do not add omnitig extraction, a new correction rule and new phasing simultaneously.
After those contracts pass, compare existing unitig extraction with a bounded
safe-context extraction on the same graph. The comparison must measure correct
span and duplicated sequence, not only longer output records. Stop on any new
incorrect join, lost correct coordinate or minority-allele loss. Do not infer a
global biological limit from failure of one heuristic.

Before integration, reapply the frozen unique/repeat/strain coverage ladder,
retain the 637/1,226-bp high-depth unique benefits as regressions, and require the
existing accuracy and resource gates. Only a passing candidate warrants fresh
validation and then a user-run matched FASTQ experiment. None of these papers
guarantees success when the fragments lack the observations needed to distinguish
alternative genomes.
