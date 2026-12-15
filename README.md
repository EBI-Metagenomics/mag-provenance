# mag-provenance

Finds MAGs in ENA that were built more than once from the same sequencing data.

**The problem.** Another study can download the reads behind a MAG, assemble and bin them
again, and deposit the new genomes under its own study. ENA then holds two or more genomes
of the same organism, built from the same data. The copies can be identical, or slightly
different because each study assembled the reads its own way.

**What the tool does.** Given a list of genome accessions, `mag_source_duplicates.py`:
1. traces each genome back through ENA to the samples its reads came from (its source
   samples), and finds genomes from other studies built from the same samples;
2. reads the clusters made by [gemsparcl](https://github.com/johannahelene/gemsparcl),
   a tool that puts genomes with at least 98% average nucleotide identity (ANI,
   gemsparcl's default) in the same cluster, to check whether those genomes are similar
   enough to be the same species or close relatives.

Genomes with the same source samples, deposited by different studies, in the same
gemsparcl cluster are reported as duplicates. With `--fasta-dir`, the tool also finds
input genomes that have exactly the same sequence.

---

## Requirements

- Python 3.7 or newer. The script uses only the standard library, so there is nothing
  to install.
- Phase 1: internet access to the
  [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api/).
- Phase 2: a clusters file from [gemsparcl](https://johannahelene.github.io/gemsparcl/).
  The script doesn't run gemsparcl.
- Optional, for `--fasta-dir`: the genomes' FASTA files, already downloaded.

What each file must look like, and how to get it, is in [Input files](#input-files).

---

## Options

The output of `python3 mag_source_duplicates.py --help`:

```
usage: mag_source_duplicates.py [-h] [--accessions FILE] [--gemsparcl-clusters FILE]
                                [--outdir DIR] [--fasta-dir DIR] [--cache-dir DIR]

Find MAGs in ENA that were deposited more than once. Two genomes are duplicates when
they come from the same source sample(s), are in the same gemsparcl cluster and were
deposited by different studies.

phases (give one option to run one phase, or both to run both in one go):
  1. --accessions          look each genome up in ENA, compare their sequences (with
                           --fasta-dir), follow each sample's derived_from links
                           back to the source sample(s), then find every genome built
                           from those samples (reverse lookup)
  2. --gemsparcl-clusters  read the gemsparcl clusters file and report the duplicates

optional arguments:
  -h, --help                 show this help message and exit
  --accessions FILE          run phase 1 on this file of genome accessions (GCA_, ERZ or
                             WGS set), one per line
  --gemsparcl-clusters FILE  run phase 2 with this gemsparcl clusters file
                             (*_clusters.csv, columns genome_id and cluster)
  --outdir DIR               folder for the output files; phase 2 reads mags.tsv from here
                             (default: results)
  --fasta-dir DIR            phase 1: compare the input genomes' FASTA files in this
                             folder (named by accession and ENA's current version, e.g.
                             GCA_937896655.1.fna.gz); of genomes with identical sequences,
                             only one is compared further
  --cache-dir DIR            keep ENA answers in this folder, so a rerun reuses them
                             instead of asking ENA again

examples:
  # phase 1, then phase 2
  python3 mag_source_duplicates.py --accessions accessions.txt --outdir results/
  python3 mag_source_duplicates.py --gemsparcl-clusters gemsparcl_out/run_clusters.csv \
      --outdir results/

  # both phases in one go
  python3 mag_source_duplicates.py --accessions accessions.txt \
      --gemsparcl-clusters gemsparcl_out/run_clusters.csv --outdir results/

output files, in --outdir:
  mags.tsv                       one row per genome: source samples, study,
                                 source_sample_status, duplicate_status, sequence_check
  identical_sequences.tsv        with --fasta-dir: one row per set of input genomes
                                 with identical sequences
  organism_check_candidates.tsv  genomes with no gemsparcl cluster, with a FASTA link;
                                 after phase 2 they can be run through gemsparcl query
  duplicates.tsv                 phase 2: one row per duplicate group
  mag_source_duplicates.log      what was printed on screen, plus the details of
                                 each step, for every run
```

---

## Quick start

```bash
# phase 1: look the genomes up in ENA; with --fasta-dir (optional), also find genomes
# with the same sequence by comparing checksums of their FASTA files
python3 mag_source_duplicates.py --accessions accessions.txt --fasta-dir fasta/ \
    --outdir results --cache-dir cache

# phase 2: compare the genomes' clusters in a gemsparcl clusters file
python3 mag_source_duplicates.py --gemsparcl-clusters gemsparcl_out/run_clusters.csv \
    --outdir results

# or both phases in one go
python3 mag_source_duplicates.py --accessions accessions.txt --fasta-dir fasta/ \
    --gemsparcl-clusters gemsparcl_out/run_clusters.csv --outdir results --cache-dir cache
```

The main result is `results/duplicates.tsv`, one row per group of duplicates.

To try it first on a small real example, see [examples/README.md](examples/README.md):
three MAGs, their source sample in ENA, and 65 genomes from 6 studies, of which 16 fall
into 5 duplicate groups.

---

## What counts as a duplicate

Genomes are duplicates when all three of these conditions hold:

| Check | Condition | How the script knows |
|---|---|---|
| 1 | Genomes come from the same source data | genomes trace back to the same source samples in ENA |
| 2 | Genomes were deposited by different studies | genomes have different study accessions |
| 3 | Genomes are the same organism | gemsparcl assigned genomes to the same cluster |

The **source sample** is the sample that holds the sequencing runs a MAG was built from.
A co-assembled MAG is built from several samples, so it has several source samples. Two
genomes count as built from the same source data only when they have exactly the same
set of source samples.

The script compares samples, not runs. For example, two genomes from SAMEA2620995 count
as built from the same source data even if the genomes used different runs of
SAMEA2620995 (ERR598947, ERR599131 or ERR10235166). The `declared_runs_match` column of
`duplicates.tsv` shows whether the genomes in a duplicate group list the same runs in ENA.

Genomes deposited by the same study are not counted as duplicates. The exception is
genomes with the same sequence: with `--fasta-dir`, one copy is kept and the other copies
get `duplicate_sequence`, whichever study deposited each copy (see `sequence_check` in
[docs/output.md](docs/output.md)).

---

## How it works

The script runs in two phases. Phase 1 searches ENA; phase 2 reads `mags.tsv` from phase 1
and a gemsparcl clusters file that you provide. Run the phases one after the other, or
give both options to run them in one go. The script never runs gemsparcl and never
downloads a genome.

### Phase 1: ENA (checks 1 and 2)

**Step 1: compare sequences (with `--fasta-dir`).** The same genome is sometimes
deposited more than once. The script computes a checksum of each input MAG's sequences
from its FASTA file. Genomes with the same checksum are compared only once in phase 2:
one copy is kept, and the other copies get `duplicate_sequence`. Every copy is still traced in
step 2, so its provenance is recorded.

**Step 2: trace each genome back to its source samples.** Most MAGs have their own
sample in ENA, with no runs, and that sample's `derived_from` field names what the MAG was
built from. The script follows `derived_from` until it reaches a sample with runs: that
is a source sample. For example, GCA_937896655 has the sample SAMEA14075323, whose
`derived_from` names SAMEA2620995, a sample with runs. So the source sample of
GCA_937896655 is SAMEA2620995.

Some studies file their MAGs directly under the sample with the runs. That sample is then
the MAG's source sample. For example, GCA_901458655 is filed under SAMEA5534342, which
has the run ERR3313661, so its source sample is SAMEA5534342.

- The trace can take several steps, such as MAG sample → bin sample → source sample. It
  stops after 10 steps: the genome gets `trace_too_long`, or `partly_traced` if other
  links did lead to source samples.
- When `derived_from` names a run, the run's sample is the source sample.
- When `derived_from` names several samples (a co-assembly), each one is followed, so a
  genome can have several source samples.
- When `derived_from` names a range (for example, ERS9142775-ERS9142786), each sample or
  run in it is followed. A range of more than 1,000 accessions is kept as written, as one
  source sample, with a warning, so that a typo such as ERS9142775-ERS9942786 can't send
  thousands of searches to ENA.

Genomes with exactly the same source samples form a **source group**.

**Step 2, continued: the reverse lookup.** Genomes that other studies built from the same
source samples are usually not in the input list. So the script searches ENA for every sample
whose `derived_from` names a source sample, by any of its accessions: SAMEA2620995, its
ERS accession ERS490230, or one of its runs. Every sample found this way is searched
from in the same way, up to 10 steps, because a MAG can name a bin sample instead of the
source sample. The script also
searches for genomes filed directly under a source sample, such as the MAGs of PRJEB31848
under SAMEA5534342. In both searches, an ERZ is kept only if it holds an assembly
(`analysis_type` `SEQUENCE_ASSEMBLY`), not a BAM file or a gene table.
Every genome found is traced like the input genomes, and joins a source group only if it
has exactly the same source samples. Genomes found that aren't MAGs, by their ENA
assembly type, are listed as `not_a_mag` and not traced.

**Bins.** ENA asks for each bin (`binned metagenome`, always an ERZ) to have a bin sample
of its own. When a study submits a bin again as a MAG, the MAG's sample names the bin
sample in `derived_from`: for example, the MAG GCA_902754865 and the bin ERZ1063191
(PRJEB31266), which have the same sequences. Such a bin gets `bin_of_mag` and is not
compared; only its MAG is. Every other bin is compared like a MAG.

At the end of phase 1, every genome in a source group used by 2 or more studies has
`duplicate_status` `to_compare`.

### Phase 2: gemsparcl clusters (check 3)

Phase 2 reads a gemsparcl clusters file (`*_clusters.csv`, with columns `genome_id` and
`cluster`). Within each source group used by 2 or more studies, genomes from different
studies that are in the same gemsparcl cluster are duplicates. Genomes in those groups
that the clusters file doesn't have are listed in `organism_check_candidates.tsv`, with a
download link, so you can run them through `gemsparcl query`.

---

## Input files

### The accessions file (for `--accessions`)

The genomes you want to check, for example the new genomes of a catalogue release. The
script also finds, by reverse lookup, the genomes in ENA that come from the same source
samples, so they don't need to be in the list.

A text file with one accession per line. A version is optional: the script always uses
the genome's current version in ENA. Blank lines, `#` comments and extra columns (after a
tab or comma) are ignored.

```
# my MAGs
GCA_937896655.1
ERZ21930820
CALYNH010000000      # a WGS set; replaced by its GCA, GCA_945214255
```

Three kinds of accession are accepted: `GCA_` assemblies, `ERZ` analyses and WGS sets.
Anything else, such as `GCF_000001405`, gets `invalid_accession` and doesn't stop the run.

### The FASTA folder (for `--fasta-dir`)

Only needed to find genomes with the same sequence. A folder with one FASTA file per
genome, either plain or gzipped (`.gz`), named by the genome's accession and its current
version in ENA:

```
fasta/
    GCA_937896655.1.fna.gz
    GCA_945214255.1.fasta.gz
    ERZ21930820.fa
```

Files are matched to genomes by name: the accession, the version, then `.fa`, `.fasta`,
`.fna` or `.fsa`, optionally followed by `.gz`. The version must be the genome's current
version in ENA, the one the script uses everywhere else. An ERZ has no version, so its file
is named by the accession only. For GCA_937896655, whose current version in ENA is 1:

| File | Used? |
|---|---|
| `GCA_937896655.1.fna.gz` | yes |
| `GCA_937896655.fasta.gz` | no: without a version, the file could hold an older version of the genome |
| `GCA_937896655.2.fna.gz` | no: another version |

A warning counts the input genomes' files that were not used, and the log lists them. A
genome whose file isn't used gets `no_fasta_file`.

A WGS set input is matched by its GCA. Other files in the folder are ignored. The
checksum doesn't depend on FASTA headers, contig order, line length or upper and lower
case.

To download a GCA's FASTA file from ENA, gzipped:

```bash
curl -s -L -o fasta/GCA_937896655.1.fasta.gz \
    "https://www.ebi.ac.uk/ena/browser/api/fasta/GCA_937896655.1?download=true&gzip=true"
```

### The gemsparcl clusters file (for `--gemsparcl-clusters`)

The `<prefix>_clusters.csv` file written by `gemsparcl cluster`, described in
gemsparcl's [Output Files](https://johannahelene.github.io/gemsparcl/guides/outputs.html)
page.

A comma-separated file with a header row. Phase 2 reads two columns, `genome_id` (the
genome accession, with its version) and `cluster`; any other columns are ignored. For
example:

```
genome_id,cluster
GCA_937896655.1,683
GCA_945214255.1,1728
ERZ21930820,2537
```

A `genome_id` must carry the genome's version in `mags.tsv`: `GCA_937896655.1` matches
only `GCA_937896655.1`. An accession without a version, such as `GCA_937896655`, isn't
matched, because gemsparcl may have clustered another version of the genome. The genome
then gets no cluster, and a warning gives the number of genomes left without a cluster
this way. So run gemsparcl on FASTA files named with their version.

gemsparcl groups genomes of the same organism into the same cluster. A genome that isn't
in the file gets no cluster. Phase 2 also reads `mags.tsv` from `--outdir`, written by phase 1.

---

## Output files

All files are written to `--outdir`. Every column and status value is described in
[docs/output.md](docs/output.md).

| File | Written by | |
|---|---|---|
| **`duplicates.tsv`** | phase 2 | one row per group of duplicates |
| `mags.tsv` | phase 1, updated by phase 2 | one row per genome: every accession in the input list (an exact repeat of a line is skipped), and every genome found by the reverse lookup |
| `identical_sequences.tsv` | phase 1, with `--fasta-dir` | one row per set of input genomes with the same sequence |
| `organism_check_candidates.tsv` | phase 2 | genomes to run through `gemsparcl query` |
| `mag_source_duplicates.log` | both | what was printed on screen, plus step-by-step details; each run is added to the end |

---

## The screen summary

Each phase prints a summary, which is also saved in `mag_source_duplicates.log`. Phase 1
gives the `sequence_check` counts (step 1), the `source_sample_status` counts and the
reverse lookup (step 2), then the `duplicate_status` counts. Phase 2 gives the
`duplicate_status` counts of the genomes it compared. The `duplicate_status` tables count
the genomes in the input list and the genomes found by the reverse lookup in separate columns.
For example, the phase 2 counts of a run on 1,000 genomes:

```
  duplicate_status                         input list   reverse lookup
    duplicate                                      63            2,057
    not_duplicate                                   0                1
    other_study_no_cluster                        101            2,041
    no_cluster                                     78            5,597
    total                                         242            9,696
```

The traced percentage leaves out inputs that can't be traced at all (`not_a_mag`,
`not_an_assembly`, `repeated_input`, `accession_not_found`, `invalid_accession`), and names
how many were left out.

---

## Limits

- **What counts as a MAG.** ENA's `assembly_type` has eight values, or is empty:
  - MAGs: `Metagenome-Assembled Genome (MAG)` and `binned metagenome`;
  - not MAGs, so `not_a_mag` and not traced: `primary metagenome`, `clone or isolate`,
    `environmental single-cell amplified genome (SAG)`, `metatranscriptome`,
    `COVID-19 outbreak` and `clinical isolate assembly`.

  For now, genomes with an empty `assembly_type` are also counted as MAGs. Some isolates
  have it empty too (for example, GCA_000008125, Thermus thermophilus HB27), so they are
  traced as well. So are some assemblies of a whole metagenome: GCA_001370815, a 238 Mb
  assembly of the Tara sample SAMEA2620995, is in the example's source group, with
  `no_cluster`. Whether to keep counting them as MAGs is to be confirmed, or replaced by
  a better way to tell MAGs apart in ENA.
- **Only input MAGs are checked for identical sequences.** The reverse lookup can find far
  more genomes than the input list, and hashing all their files would make every run much
  longer, so the genomes it finds are not hashed. Nor are `not_a_mag` inputs, as this
  version is for MAGs. An identical copy found by the reverse lookup is therefore compared in phase 2
  like any other genome, and can end up in the `gemsparcl query` list.
- **A partly traced genome gets no source group.** At least one of its `derived_from`
  links didn't lead to a sample with runs: for example, the link names an accession that
  ENA's search doesn't find, or is a value such as "missing". Its full set of source
  samples is therefore unknown, so it can't be compared. The source samples that were found are still used in
  the reverse lookup.
- **MAGs submitted through NCBI may have no `derived_from` link in ENA.** NCBI records
  where a MAG came from as free text in its BioSample (for example, GCA_013044035), and
  the script doesn't read free text. Such MAGs get `no_derived_from`, unless their own
  sample holds the runs.
- **ENA sometimes answers with an empty table when it is struggling**, instead of an
  error. The script asks again once when a list of accessions gets an empty answer, and
  never saves an empty answer in the cache. If the log shows ENA errors (for example,
  `WARNING: ENA HTTP 504`) and the results look incomplete, run phase 1 again.
- **Suppressed records are treated as not found.** ENA's search returns only public
  records. A suppressed genome in the input list gets `accession_not_found`, a suppressed
  MAG sample gives `mag_sample_not_found`, and a suppressed source sample gives
  `source_not_found` (or `partly_traced` if other links found source samples). For
  example, ERS950426 is suppressed, and samples such as SAMEA120143188 name it in
  `derived_from`. The reverse lookup doesn't find suppressed genomes.
- **A MAG can have both an ERZ and a GCA** under the same sample, with the same sequence.
  Under a MAG sample, the reverse lookup reports only the GCA. Under a source sample, it
  reports both, because a GCA there may be another study's genome. The two rows are from
  the same study, so they are never reported as duplicates of each other.
- **A bin filed under the sample with the runs can't be linked to a MAG.** ENA asks for a
  bin sample for each bin, but some studies file their bins under the sample with the runs
  (for example, ERZ1391962 under SAMEA6809636). No MAG can name such a bin in
  `derived_from`, so the bin is compared like any MAG, even if the same study also
  submitted it as a MAG.
- **Run phase 1 again after updating the script.** Phase 2 reads the `mags.tsv` that
  phase 1 wrote. If that file comes from an older version of the script with other
  columns, phase 2 stops with an error. If the columns are the same but a status was
  renamed, phase 2 doesn't notice, and the old name stays in `mags.tsv`.

---

## Tests

```bash
python3 -m unittest discover tests
```

The tests fake ENA and use temporary files, so they need no network access and no FASTA
folder. One test, `TestExample`, runs the example in [examples/](examples/README.md) on
the ENA answers saved in `examples/ena_cache/`, and checks its output against
`examples/expected/`.
