# Output files

All files are written to `--outdir`. The [README](../README.md) explains how the
script works and lists the files.

## `duplicates.tsv`

| Column | |
|---|---|
| `duplicate_id` | a unique id for the duplicate group (the identified duplicated genomes) |
| `source_group_id` | the source group the genomes share |
| `gemsparcl_cluster` | the gemsparcl cluster the genomes belong to |
| `n_genomes`, `n_studies` | how many genomes and studies are in the group |
| `declared_runs_match` | whether the runs the genomes list in ENA are the same (below); for information only |
| `genomes`, `studies`, `center_names` | the genomes, their studies and the centers that submitted them |

`declared_runs_match` is `same` when every genome lists runs and the lists are the same,
`different` when they all list runs but not the same ones, and `unknown` when at least
one genome lists none. It doesn't decide anything, because different runs of the same
source sample count as the same source data.

## `mags.tsv`

`mags.tsv` has one row per genome: every accession in the input list (an exact repeat of a line
is skipped), and every genome found by the reverse lookup. Phase 1 writes it, and phase 2
updates it.

### Columns

Copied from ENA: the genome's accession (`genome_accession`), its sample (`mag_sample`),
the runs it lists (`declared_runs`), study, center, last update, assembly and binning
software, the submitter's own completeness and contamination scores, assembly type,
taxonomy and, for ERZ analyses, the address of the sequence file (`fasta_ftp`; ENA's
assembly search has no such field, so it is empty for GCAs). `genome_accession` is written with its version
(GCA_937896655.1), which phase 2 uses to match the clusters file.

Added by the script:

| Column | |
|---|---|
| `input_accession` | the accession as written in your accessions file; empty for genomes found by the reverse lookup |
| `source_samples` | the source samples the genome traces back to |
| `source_group_id` | its source group, e.g. `sg_3bd7455b797d`; the same samples give the same id in every run |
| `gemsparcl_cluster` | its cluster, after phase 2; empty if the clusters file doesn't have it with its version |
| `source_sample_status` | whether it could be traced (below) |
| `duplicate_status` | what the duplicate search found (below) |
| `sequence_check` | the result of comparing the input genomes' checksums (below) |
| `sequence_md5` | the checksum of the genome's sequences, for matching against later runs |

### `source_sample_status`

| Value | |
|---|---|
| **`traced`** | every `derived_from` link led to a source sample, or the genome's own sample has runs, which makes it the source sample |
| `partly_traced` | some links led to source samples, but at least one didn't, so the genome gets no source group |
| `mag_sample_not_found` | the genome's ENA record names no sample (for example, the reference genome GCA_000001405), or names one that ENA's search doesn't find (for example, the NCBI sample SAMN30429671) |
| `no_derived_from` | the genome's sample has an empty `derived_from`, or one with no accession (for example, "missing") |
| `source_not_found` | `derived_from` names an accession, but no sample with runs was found behind it: ENA's search doesn't find that accession, because it doesn't exist or isn't public (for example, the suppressed sample ERS950426), or it is a sample with no runs and nothing further back (for example, SRS1615213) |
| `trace_too_long` | no sample with runs within 10 steps |
| `not_a_mag` | ENA's assembly type says it isn't a MAG (see [Limits](../README.md#limits)) |
| `not_an_assembly` | an ERZ that doesn't hold an assembly (its `analysis_type` isn't `SEQUENCE_ASSEMBLY`), such as a BAM file |
| `repeated_input` | the same genome as an earlier input line, for example its WGS set or another version |
| `accession_not_found` | a GCA, ERZ or WGS accession that ENA's search doesn't find, because it doesn't exist or isn't public (e.g. suppressed) |
| `invalid_accession` | not a GCA, ERZ or WGS accession |

### `duplicate_status`

Phase 1 sets `to_compare`, `single_study`, `duplicate_sequence`, `bin_of_mag` or
`no_source_group`.
Phase 2 replaces every `to_compare` with one of its four values; the other phase 1 values
stay.

| Value | Set by | |
|---|---|---|
| **`duplicate`** | phase 2 | a genome from another study in its source group has the same gemsparcl cluster |
| `not_duplicate` | phase 2 | the genomes from other studies in its source group all have other clusters |
| `other_study_no_cluster` | phase 2 | no match, but a genome from another study has no cluster, so it could still be a duplicate |
| `no_cluster` | phase 2 | its source group is used by 2 or more studies, but this genome isn't in the clusters file with its version |
| `to_compare` | phase 1 | its source group is used by 2 or more studies, so phase 2 compares it |
| `single_study` | phase 1 | all genomes in its source group are from one study, so it can't be a duplicate |
| `duplicate_sequence` | phase 1 | another input genome has the same sequence and was kept for the comparisons (`sequence_check` `duplicate_kept`), so this copy isn't compared |
| `bin_of_mag` | phase 1 | a bin that the same study also submitted as a MAG (the MAG's sample names the bin's sample in `derived_from`), so only the MAG is compared; the bin gets no source group |
| `no_source_group` | phase 1 | its `source_sample_status` isn't `traced`, so it can't be compared |

### `sequence_check`

| Value | |
|---|---|
| `unique` | no other checked input genome has the same sequence |
| `duplicate_kept` | one of a set of input genomes with the same sequence: the copy kept for the comparisons |
| `duplicate` | another copy of that set; it gets `duplicate_status` `duplicate_sequence` |
| `no_fasta_file` | no usable FASTA file: missing, not named with the genome's current version in ENA, empty or unreadable |
| (empty) | not checked: no `--fasta-dir`, a genome found by the reverse lookup, or an input that is `not_a_mag`, `not_an_assembly`, `repeated_input`, `accession_not_found` or `invalid_accession` |

The kept copy is chosen in this order: a traced genome first (only traced genomes get a
source group), then one submitted by EMG, then a GCA before an ERZ, then the lowest
accession (GCA_937896655 before GCA_945214255: a fixed rule, so the same copy is kept in
every run).

## `identical_sequences.tsv`

| Column | |
|---|---|
| `sequence_md5` | the checksum the genomes share |
| `kept_genome` | the copy kept for the comparisons |
| `n_genomes`, `genomes` | how many genomes have this sequence, and which, kept copy first |
| `studies` | their studies |

## `organism_check_candidates.tsv`

Genomes in source groups used by 2 or more studies that have no gemsparcl cluster, so you
can assign them to the existing clusters with `gemsparcl query` after phase 2. Columns:
`source_group_id`, `genome_accession` and `fasta_url` (a download link).
