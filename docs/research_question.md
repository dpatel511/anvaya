# Research question

Can a reference-free, damage-aware overlap assembler for a single ancient
bacterial species produce contigs with fewer damage-induced errors than the
best available assembly plus re-mapping consensus (the nf-core/mag recipe,
or BCFtools with or without damage-rescaled qualities), while keeping per-base
raw-read evidence and damage-aware confidence, and while reaching at least half
of low-k MEGAHIT's median NGA50 at 10x and 20x?

The scope is one predominant strain, untreated double-stranded libraries and
merged fragments (31–200 bp), with a supplied damage profile. Community
assembly, taxonomic read recruitment, strain separation and scaffolding are
outside it. External assemblers are benchmark comparators, not parts of Anvaya;
Anvaya's consensus may also be run on their contigs.

Damage-compatible substitutions near physical molecule ends should receive
different support from ordinary errors and from differences observed across
independent fragments. Original reads, qualities, orientation and molecule
identity must remain available after layout and correction, so every consensus
base can be traced to the raw observations behind it. A corrected base is never
counted as a new independent observation.

The current implementation explores this with bounded overlap discovery,
fixed-penalty damage-aware ranking, exact and quality-aware string layouts and
an opt-in raw-fragment damage consensus. None of these has yet shown the
claimed accuracy or the contiguity floor; the milestones, benchmark and
acceptance gates that will test them are in [the roadmap](roadmap.md).
