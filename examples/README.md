# Example: one source sample, five duplicate groups

A small run on real ENA data. It starts from three MAGs and finds every genome built
from their source sample, SAMEA2620995: 65 genomes from 6 studies, of which 16 are
duplicates in 5 groups.

## Files

| File | What it is |
|---|---|
| `accessions.txt` | the three input genomes |
| `fasta/` | the FASTA files of two of them, downloaded from ENA |
| `gemsparcl_clusters.csv` | the rows of a real gemsparcl clusters file for these 65 genomes (31 of them are in it), with each genome's version from ENA |
| `ena_cache/` | ENA's answers to the run's searches, saved with `--cache-dir` |
| `expected/` | the output files the run should produce |

## Run it

From the repo folder:

```bash
python3 mag_source_duplicates.py --accessions examples/accessions.txt \
    --fasta-dir examples/fasta --gemsparcl-clusters examples/gemsparcl_clusters.csv \
    --cache-dir examples/ena_cache --outdir example_results
```

Most ENA searches are answered from `ena_cache/`. The searches that find nothing are
sent to ENA, because empty answers are not saved. Then compare with the expected output:

```bash
for f in mags.tsv duplicates.tsv organism_check_candidates.tsv identical_sequences.tsv; do
    cmp example_results/$f examples/expected/$f && echo "$f matches"
done
```

The test `TestExample` in `tests/` does the same check without network, answering the
searches that aren't in `ena_cache/` with an empty table.

## What the run finds

All three inputs trace back to the source sample SAMEA2620995. The reverse lookup finds
68 more genomes built from it. 62 of them count as MAGs, so 65 genomes are in one source
group, deposited by 6 studies. One of them, GCA_001370815, is filed under SAMEA2620995 itself: it is Tara's
238 Mb assembly of the whole sample, but has no `assembly_type` in ENA, so it is kept as
a MAG (see Limits in the main README). Six ERZ assemblies of the whole sample are also
filed under SAMEA2620995. ENA labels them `primary metagenome`, so they are listed in
`mags.tsv` as `not_a_mag` and not traced.

**GCA_913046085 and GCA_963996955 are duplicates of each other** (`duplicates.tsv`,
`dup_2d97aef30bc1`). Both list the run ERR598947 of SAMEA2620995, and gemsparcl puts
both in cluster 4217, but they were deposited by different studies (PRJEB37807 and
PRJEB22493). Their sequences differ: 165 and 174 contigs, so different checksums, and
`sequence_check` is `unique` for both. Each study assembled the reads its own way, so
comparing checksums alone would not have found this pair.

**GCA_937896655 gets `other_study_no_cluster`.** Its source group holds 59 genomes
from other studies. 27 of them are in the gemsparcl clusters file, and none of those is
in GCA_937896655's cluster (3038). The other 32 are not in the clusters file, so any of
them could still be the same organism as GCA_937896655. Therefore, the duplicate status
of GCA_937896655 is `other_study_no_cluster`, not `not_duplicate`.

`organism_check_candidates.tsv` lists the genomes with no gemsparcl cluster, with a
link to download each one, so they can be assigned to clusters with `gemsparcl query`.

GCA_937896655 has no FASTA file in `fasta/`, so its `sequence_check` is
`no_fasta_file`.

`identical_sequences.tsv` has only its header line: no two input genomes have the same
sequence.
