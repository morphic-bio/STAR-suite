# PIPseq RNA BI/IMI counting

`--soloPipseqMode Illumina` counts RNA for the newer PIP/Illumina single-cell
chemistry, whose barcode read carries a four-tier cell barcode and a three-base
binning index (BI) and has no UMI. It does not process the older v3 chemistry
with a 12-base UMI. Guide libraries are counted apart from the RNA run; see
[Guide libraries](#guide-libraries).

The mode is written from public descriptions only:

- the published DRAGEN documentation of
  [transcript counting](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-single-cell-pipeline/dragen-scrna-pipseq)
  and of [barcode processing, read classification and the STAR aligner option](https://help.dragen.illumina.com/dragen-v4.6/product-guides/dragen-v4.6/dragen-single-cell-pipeline/dragen-scrna-illumina);
- Illumina's note on [aligning PIPseq data with STAR](https://developer.illumina.com/news-updates/your-pipseq-workflow-is-consolidating-into-dragen)
  (15 July 2026);
- the documentation of the [default annotation and ignored biotypes](https://help.multiomics.illumina.com/dragen-single-cell-rna/run-set-up-in-bssh/manual-launch)
  and of the [annotation files](https://support.illumina.com/sequencing/sequencing_software/dragen-bio-it-platform/product_files.html);
- the [public kit guide](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/PIPseq-V-T10-3-Single-Cell-RNA-Kit-User-Guide-1.pdf).

No vendor software and no packaged reference file is needed or was used. The
mode states its own rule wherever those descriptions leave one open, and does
not claim to reproduce another pipeline's output. A comparison with a
deposited matrix is in [Validation](#validation).

## Run

```bash
# once per genome: the reference (see Reference below)
python3 scripts/make_pipseq_reference_gtf.py \
  --gtf gencode.v44.annotation.gtf.gz --out-gtf pipseq_ref/genes.gtf --report pipseq_ref/report.json
core/legacy/source/STAR --runMode genomeGenerate --runThreadN 16 \
  --genomeDir pipseq_ref/index --genomeFastaFiles genome.fa \
  --sjdbGTFfile pipseq_ref/genes.gtf --sjdbOverhang 100

# once per kit: the tier lists (see Tier lists below)
python3 scripts/make_pipseq_tier_lists.py --barcode-fastq R1.fastq.gz --out-dir tiers

core/legacy/source/STAR \
  --runThreadN 16 \
  --genomeDir pipseq_ref/index \
  --readFilesIn R2.fastq.gz R1.fastq.gz \
  --readFilesCommand zcat \
  --outFileNamePrefix /path/to/fresh_output/ \
  --soloPipseqMode Illumina \
  --soloPipseqWhitelist tiers/readderived_tier1.tsv tiers/readderived_tier2.tsv \
                        tiers/readderived_tier3.tsv tiers/readderived_tier4.tsv \
  --soloFeatures GeneFull_Ex50pAS \
  --soloStrand Forward \
  --outSAMtype None
```

The cDNA read (R2) is first and the barcode read (R1) last. Lanes of one
library go in as comma-separated lists. Process each library in its own run:
cell barcodes carry no library label.

`Solo.out/<feature>/raw/` holds every barcode with a counted read and
`filtered/` the cells called by `EmptyDrops_CR`, the mode's default caller.

The raw FASTQ pair is the input. The mode trims the cDNA read itself; there is
no separate trimming step.

### Reference

Any STAR index works. The reference meant for this mode follows the gene list
that Illumina documents for the chemistry, less the read-through genes. Build
it from a GTF written by `scripts/make_pipseq_reference_gtf.py`:

- **Annotation.** The documentation names GENCODE v44 as the default for
  GRCh38: the comprehensive annotation on the reference chromosomes
  (`gencode.v44.annotation.gtf.gz`, 62,700 genes), not the primary-assembly
  file, which adds 54 genes on unplaced scaffolds.
- **Genes the documentation leaves out.** It says the biotypes pseudogene,
  shortRNA and rRNA are ignored with this kit. The tool drops every gene type
  whose name contains `pseudogene` (15,233 genes in v44), the short RNA types
  `misc_RNA`, `snRNA`, `miRNA`, `snoRNA`, `scaRNA`, `sRNA` and `scRNA` (6,989)
  and `rRNA` and `Mt_rRNA` (49). 40,429 genes remain, among them lncRNA, TEC
  and the mitochondrial tRNA genes. `--drop pseudogene,shortRNA,rRNA` writes
  this list.
- **Where that assignment comes from.** The documentation names the three
  classes and not the gene types in them. The assignment was read from the
  feature list of a public deposit (GSE295097), which it reproduces exactly;
  `--check-features` repeats that comparison for any features file.
- **Read-through genes, left out by default.** A read-through gene joins
  neighbouring genes and shares their exons, and STAR leaves out a read that
  fits two genes. The tool drops the transcripts GENCODE tags
  `readthrough_transcript` and the genes left without a transcript: 906 genes,
  and 176 transcripts of 65 further genes. 39,523 genes remain. The numbers
  behind this choice are in [Validation](#validation).
- **Genome.** The sequence is not filtered. Unplaced scaffolds stay in the
  index as places a read can align; they carry no gene.

A reference built for another assay differs in the gene list. STAR Suite's
2024-A-style list (38,606 genes from the primary-assembly file of the same
GENCODE release) has no mitochondrial tRNA genes and no TEC genes, and it
holds 236 immunoglobulin and T-cell-receptor pseudogenes and 24 protein-coding
genes on unplaced scaffolds.

### Tier lists

`--soloPipseqWhitelist` takes four one-column lists in read order, with
sequences of 8, 6, 6 and 8 bases. A set read off one public library is in
`share/star-suite/barcode_lists/pipseq_readderived/` (`PROVENANCE.md` there);
it is not a manufacturer's list and has not been checked on another kit
version.
For another kit or to check a library,
`scripts/make_pipseq_tier_lists.py` reads them off the barcode reads: among
reads in which the three constant linkers match at exactly one phase, the 96
most frequent sequences at each tier position. Its `summary.json` shows how far
the last listed sequence stands above the next. A library may use fewer than 96
sequences in a tier. With the default `--soloPipseqMultiMatch Reject` the
output does not depend on the order of a list.

### What the mode sets

| Setting | Value | Source |
| --- | --- | --- |
| cDNA trimming (`--soloPipseqTrim Kit`) | one leading base; adapters `AGAGTGAATGGG` (template switch) and `TCAACGCAGAGT` (SMART PCR) at the 5' end; poly-A and poly-G at the 3' end; reads left under 20 bases are not aligned | DRAGEN 4.6 documentation, STAR aligner section; Illumina note |
| `--alignIntronMax` | 25000 | same |
| Alignments counted | reads with one alignment | this mode's rule; the documentation counts the primary alignment above a mapping-quality limit |
| `--soloFeatures` | `GeneFull` unless given | one of `Gene`, `GeneFull`, `GeneFull_Ex50pAS`, `GeneFull_ExonOverIntron` |
| `--soloPipseqGeneEnd` | `Body20` unless given; acts with `GeneFull_Ex50pAS` only | DRAGEN 4.6 documentation, read classes: reads that overlap a gene by at least 20% of the read length are counted by default; see **Reads past a gene end** below |
| `--soloCellFilter` | `EmptyDrops_CR` unless given | STAR's existing caller on the estimated-transcript matrix; `None` writes no `filtered/` matrix |

A value given on the command line replaces a default. The barcode, UMI and
deduplication parameters belong to the mode; a conflicting value is an error.

**Trimming.** `--soloPipseqTrim Kit` sets `--clipAdapterType PIPseq`,
`--clip5pNbases 1`, `--clip5pAdapterSeq AGAGTGAATGGG,TCAACGCAGAGT` and
`--clip3pAdapterSeq polyA,polyG`. An adapter is found by overlap: at least 12
aligned bases, mismatches up to `--clip5pAdapterMMp` (0.1) of them, no indels;
the read is cut after the adapter. A 3' homopolymer is a window of 12 bases
with at most one other base; the read is cut at the window's start. Give other
sequences with the clip parameters. Use `--soloPipseqTrim None` for reads that
were trimmed beforehand.

**Gene assignment.** PIP counts a read with one genomic alignment and one
assigned gene. The bare CLI defaults to `GeneFull`, which checks overlap with
same-strand gene bodies. The recipe selects `GeneFull_Ex50pAS`, which considers
transcripts that contain the alignment. A concordant exon can take priority
over its same-strand intronic host. For a partially exonic alignment, the
exonic priority requires **more than half** of the aligned bases in exons.
Illumina describes 50% exon overlap and 20% gene-body overlap. Its mapping
section states both thresholds as inclusive and its read-matching metrics
section states them as strict. The gene-assignment test under "Tests in the
repository" below records STAR's behavior at both boundaries. [Illumina read classification](https://help.dragen.illumina.com/dragen-v4.6/product-guides/dragen-v4.6/dragen-single-cell-pipeline/dragen-scrna-illumina#mapping)

**Reads past a gene end.** `GeneFull_Ex50pAS` considers only transcripts
that contain the whole alignment, so on its own it gives no gene to a read
that runs past the annotated end of a gene. `--soloPipseqGeneEnd` decides what
happens to such a read. The default, `Body20`, assigns it to the gene. `Exon50`
is stricter. `Reject` leaves it without a gene, as STAR did before the option.
The option applies to a unique alignment that no transcript contains. It acts
only with `--soloFeatures GeneFull_Ex50pAS`. With another feature the default
does nothing, and `Body20` or `Exon50` given on the command line is an error.

- `Body20` assigns the alignment to a gene when four conditions hold. That
  gene's body is the only gene body, on either strand, that overlaps the
  aligned bases. The gene is on the read's strand. Some aligned bases lie
  outside the gene. The aligned bases inside the gene body are at least 20%
  of the read length.
- `Exon50` adds a fifth condition: at least 50% of the read length aligns
  within the gene's annotated exons, taken over all its transcripts.

The read length is the cDNA read as sequenced, before trimming, which is the
length of the read in the BAM record. Both thresholds are inclusive. They are
the two percentages of Illumina's read classes. Illumina's pipeline counts
both its exon-matching and its intron-matching reads by default. `Body20`
applies that default to reads past a gene end, and `Exon50` corresponds to
counting exon-matching reads only. A read inside a gene body but
in none of its transcripts, between two of them, crosses no gene end and is
not assigned. In BAM output the `GX` and `GN` tags carry the assigned gene,
and `sF` reports the read as exonic when more than half of its aligned bases
are in the gene's exons and as intronic otherwise.

### BAM output

`--outSAMtype BAM Unsorted` or `SortedByCoordinate` may be used. With
`--outSAMattributes ... CR CB UR GX GN sF`, each alignment carries:

- `CR`: the barcode as read (the four tier sequences at the chosen phase);
- `CB`: the corrected barcode, the same string as in `barcodes.tsv`;
- `UR`: the three BI bases;
- `GX`, `GN`, `sF`: the gene and the overlap type of the alignment.

`CR`, `CB` and `UR` are `-` where undefined (no phase, tied phases, rejected
barcode). `UB` is not defined: there is no molecule identifier.

## Barcode contract

After a phase of 0–3 bases, barcode intervals are zero-based half-open
`[0,8), [11,17), [20,26), [31,39)`; BI is `[39,42)`.
Each phase is scored by the sum of minimum Hamming distances to the four
tier lists. A unique lowest-scoring phase is required. Each tier is then
matched on its own:

1. A sequence that is in the list is that entry. It is never rewritten to
   another entry, even when the list also holds a sequence one base away.
2. Otherwise, a sequence one substitution from exactly one entry is corrected
   to it.
3. Otherwise, a sequence one substitution from several entries is rejected
   (`barcode_ambiguous`). `--soloPipseqMultiMatch FirstListed` takes the first
   listed entry instead; that result depends on the order of the list.
4. A sequence more than one substitution from every entry is a non-match.

Multiple tiers may each have one substitution. Linker sequences are not an
additional gate.

The published description says barcodes within one substitution "will be
corrected to the first matching barcode in the barcode sequence list". It gives
no separate rule for a sequence that is itself listed and is also one base from
another entry, and the order of the reference list is not published. A tier
list can hold entries one base apart, and then the rule matters: taking the
first entry within one substitution regardless of an exact match gives both
members of such a pair the same label. This mode therefore states its own
rule, above.

Phase ties are rejected: the published description gives no tie rule.
Non-ACGT bases in a candidate barcode tier invalidate that phase. A valid
barcode with a missing/non-ACGT BI retains its barcode metrics but contributes
no RNA count. All 64 A/C/G/T BIs, including homopolymers, are valid and uncorrected.

The corrected cell identifier is the concatenation of the four tier sequences,
without separators or an added suffix. Lookup tables cover the individual
tiers; only observed cell/gene combinations are stored. The 96^4 Cartesian
product is never allocated.

## Molecule counting

This chemistry has no UMI. The work that UMI deduplication does elsewhere is
done from two things every counted read carries:

- the **binning index (BI)**, three random bases on the bead next to the
  barcode. Every copy of one captured molecule has the same BI;
- the **intrinsic molecular identifier (IMI)**, the place where the cDNA
  fragment starts. The kit amplifies each captured molecule for five cycles and
  then cuts the copies at random, so one molecule gives up to fifteen
  fragments with different starts.

The mode follows the recipe in the published documentation ("Transcript
Counting"). The text and its worked example are the same in the DRAGEN 4.4,
4.5 and 4.6 guides.

### The recipe

For one barcode and gene, B is the number of occupied bins and I the number of
distinct BI/IMI pairs.

| Step | Published description | This mode |
| --- | --- | --- |
| Group | Reads are grouped by cell barcode and assigned gene | The same, over the reads that [the mode counts](#what-the-mode-sets) |
| IMI | "The genome alignment position ... serves as the IMI for each read"; fragments have "unique starting positions" | The genome coordinate of the read's first aligned base, with the strand |
| Bin | "IMIs are grouped in one of 64 bins, based on the 3-base binning index"; the BI is not corrected | All 64 indexes, uncorrected. A BI with a letter other than A, C, G, T is not counted |
| Collapse | "For each bin, all identical IMIs are collapsed into a single count" | The same |
| Ten bins or fewer | The count is the number of occupied bins | `count = B` |
| More than ten bins | I divided by the correction factor, rounded down; at least B and at most I | `count = max(B, min(I, floor(I / IPM)))` |
| Correction factor | Over barcode and gene combinations with 5 to 32 occupied bins: I divided by "the average number of molecules expected based on the number of unique bin indexes" under the coupon-collector model; the factor is the average of these values | `IPM = mean(I / E(B))` over those groups of all barcodes, with `E(B) = sum(j=0..B-1) 64 / (64 - j)` |
| Saturation | 1 − total molecules / total counted reads | The same, in `Summary.csv` |

The documentation's example is one barcode and gene with 19 distinct BI/IMI
pairs in 12 bins, from 111 reads, and a correction factor of 1.35. Twelve bins
is more than ten, so the count is floor(19 / 1.35) = 14. Both test programs
reproduce it, `test_pipseq_smoke.py` from reads.

`--soloPipseqIPM 0`, the default, estimates IPM as in the table. A value of 1
or more replaces the estimate. An estimate below one is raised to one, which
keeps a count from exceeding I; both the raw and the effective value are
reported. A library in which some group has more than ten bins and no group
has 5 to 32 stops with an error that asks for a value or for more reads. IPM
is a property of the whole library, so a subsample does not reproduce the
counts of the full run.

### Where the documentation gives no rule

The recipe leaves five points open. Each was measured on the public library of
[Validation](#validation) by recounting it with that one point changed. IPM is
used only for groups above ten bins, under 2% of that library's groups and 21%
of its transcripts, so none of the five moves the totals much.

- **Which end of a reverse-strand alignment is the IMI.** The documentation
  says "the genome alignment position". The mode takes the read's own first
  aligned base on either strand, which is where the fragment was cut, and
  keeps the strand in the key. Soft-clipped bases are not counted back to the
  read start, and the splice structure is not part of the key. With the
  leftmost aligned base for both strands the library has 4.6% fewer distinct
  fragments, an IPM of 1.411 in place of 1.482 and 0.02% fewer transcripts.
  Leaving the strand out of the key changes nothing.
- **Whether all 64 indexes count.** The counting text speaks of 64 bins and of
  no correction of the BI. The description of the metrics file gives
  homopolymers and Ns as examples of invalid identifiers. The mode counts all
  64. Leaving the four homopolymers out would remove 7.8% of the transcripts;
  the deposited matrix has them (see
  [Checking the molecule counting](#checking-the-molecule-counting)).
- **The expected number of molecules for B bins.** The documentation says "the
  average number of molecules expected" and cites the coupon-collector
  problem. The mode uses the mean number of draws needed to see B of 64
  indexes, the E(B) of the table. Inverting the expected occupancy instead,
  `ln(1 - B/64) / ln(63/64)`, gives an IPM of 1.481 and 0.01% more
  transcripts.
- **How the per-group values are averaged.** "The average of these values" is
  taken as the mean of I / E(B). The ratio of the two sums gives an IPM of
  1.503 and 0.3% fewer transcripts.
- **Which barcodes calibrate IPM.** The documentation names the barcode and
  gene combinations with 5 to 32 bins and no cell filter. The mode uses every
  barcode. Using only the deposited cells gives an IPM of 1.508 and 0.3% fewer
  transcripts.

Each mapping thread keeps its distinct fragments as flat 24-byte records and
compacts them as it goes; the threads' records are merged after mapping, so
duplicate reads in different threads collapse. Memory grows with the number of
distinct fragments; there is no spilling to disk.

### Outputs

Under `Solo.out/<feature>/`:

- `raw/{matrix.mtx,features.tsv,barcodes.tsv}`: estimated transcript counts.
- `filtered/`: the same units for the called cells (`EmptyDrops_CR` unless
  another `--soloCellFilter` is given).
- `Pipseq.groups.tsv`: barcode, gene ID, assigned reads, occupied bins,
  unique BI/IMI pairs and estimated transcripts.
- `Pipseq.metrics.tsv`: effective counting policies (including `cdna_trim`),
  calibration population, raw/effective IPM, calibration size and barcode/read
  rejection categories. `reads_total` equals `barcode_exact +
  barcode_corrected + barcode_invalid + barcode_nonmatch + barcode_phase_tie +
  barcode_ambiguous`. When a gene-end rule applies (`Body20`, the default,
  or `Exon50`, with `GeneFull_Ex50pAS`), two rows follow: `gene_end_policy`
  and `reads_counted_gene_end`, the counted reads that the rule assigned,
  which are included in `reads_counted`. `Reject` writes neither row.
- `Summary.csv`: read, barcode and mapping fractions, distinct BI/IMI
  fragments, estimated transcripts, IPM and, with a cell filter, the called-cell
  summary. Sequencing saturation is 1 − estimated transcripts / counted reads.
  The file is written from the PIP counters; `Barcodes.stats` and
  `Features.stats` of the ordinary UMI path are not produced in this mode.

The raw barcode axis contains cells with at least one counted RNA observation.
Inputs with no accepted RNA observations yield a valid empty matrix. Matrix
counts and offsets are checked against STAR's 32-bit matrix limits.

Cells are called on the estimated-transcript matrix with STAR's existing
callers: `EmptyDrops_CR` by default, any other `--soloCellFilter` option when
given, none with `--soloCellFilter None`. The caller is not tuned for this
assay. The threshold rule of the published description is not implemented.

Not in this mode: Flex, two-pass, restart, pfMulti guide integration, the v3
chemistry, guide reads (see [Guide libraries](#guide-libraries)).

## Guide libraries

`scripts/count_pipseq_guides.py` counts the reads of a guide library for each
cell and guide, apart from the RNA run. Build the counter once with
`make pipseq-guide-counts`. Give the R1 and R2 files of each lane in the same
order:

```bash
python3 scripts/count_pipseq_guides.py \
  --r1 guide_R1.fastq.gz --r2 guide_R2.fastq.gz \
  --panel guides.csv \
  --cells /path/to/rna_run/Solo.out/GeneFull_Ex50pAS/filtered/barcodes.tsv \
  --output guide_counts.tsv --mex-dir guide_mex
```

Its rules come from Illumina's published description of
[direct capture](https://help.dragen.illumina.com/dragen-v4.6/product-guides/dragen-v4.6/dragen-single-cell-pipeline/dragen-scrna-illumina#direct-capture-mode-previously-crispr-mode)
and of the [sgRNA enrichment primers](https://support-docs.illumina.com/LP/Enrich_sgRNA_T2/Content/LP/PIPseq/Enrichment/OligoNuc_sgRNA.htm);
where those leave a detail open, the rule below is the counter's own. We found
no public guide library from a current kit, so the counter has been run on
generated reads only.

**Barcodes.** R1 goes through the RNA mode's decoder, with the same four tier
lists (`--tiers`; the bundled read-derived lists by default) and the same
multi-match setting (`--multi-match reject|first-listed`, as
`--soloPipseqMultiMatch`). A read's cell is therefore the 28-base barcode the
RNA run writes, provided both runs use the same lists and setting.
`--barcode-offset N` skips N bases before the phase bases. The documentation
says direct-capture reads carry the cell barcode at another position but does
not give it, so this option is untested.

**The panel.** A CSV, plain or gzipped, in the published direct-capture
reference format: columns `id`, `read`, `target`, `position` and `sequence`.
`name`, `feature_type` and other columns may be present and are ignored.

- `read` must be `R2`; R1 is the barcode read.
- `target` is a sequence in the guide read, or `5p` (or empty) for the read
  start.
- `position` is the displacement from the target's start to the spacer's
  start; with `5p` it is 0 or more.
- Guides that share a target and position need spacers of one length and
  different sequences.

Two layouts, for example:

- **Direct capture**, as in the documentation's example: the scaffold start
  as target, position `-20`; the spacer ends where the scaffold starts.
- **Polyadenylated CROP-seq guides** amplified with the documented U6-end
  primer: the read starts with that primer and the spacer follows it. Use the
  primer's 3' end as target and its length as position.

**Assignment.**

1. Every placement of a target in R2 with at most one substitution is a
   candidate. `5p` gives one placement, at the read start. The spacer has to
   lie inside the read.
2. A spacer matches a guide exactly, or the one guide a single substitution
   away; N counts as a substitution. A sequence one substitution from two
   guides in the same target and offset group matches neither. That
   placement drops out before the groups are compared. A single surviving
   guide in a different group can therefore win at the same distance.
3. Over the remaining candidates, the guide with the fewest substitutions
   in target and spacer together is assigned. If different guides tie, the read is left
   unassigned. A read counts for at most one guide.

**Counting.** The count is reads per cell and guide, as documented ("counting
the gRNA reads (disregarding BIs and IMIs)"). A guide read starts at a fixed
place, so its position carries no molecule information. The table also gives
the reads whose barcode matched exactly and the number of distinct BI values
among the reads (0 to 64). `--mex-count bins` puts the BI count in the matrix
in place of reads.

**Outputs.**

- `--output`: `barcode`, `guide`, `reads`, `exact_barcode_reads`, `bi_bins`;
  one row for each cell and guide with an assigned read.
- `--metrics` (default `<output stem>.metrics.tsv`): `pairs`; the barcode
  outcomes, named as in `Pipseq.metrics.tsv` and adding up to `pairs`; then,
  for reads with an accepted barcode, `target_not_found`,
  `target_without_guide`, `guide_ambiguous` and `guide_assigned`, adding up to
  the accepted reads. With `--cells`, `listed_cells` and
  `assigned_outside_listed_cells`.
- `--mex-dir`: `features.txt`, `barcodes.txt` and `matrix.mtx` for
  `call_features`. The barcodes are the `--cells` list in file order, or every
  barcode in the table.

With `--cells`, reads of other barcodes are left out of the table and matrix.

**One guide per cell.** The counter calls nothing. As for Parse guide
libraries, `call_features` applies the dominance rule to the matrix:

```bash
core/features/process_features/call_features -m 3 -f 0 --min-ratio 2 guide_mex guide_calls
```

With read counts, `-m` is a read minimum. These values are an example, not a
default; choose them for the library.

**Checking a panel.** `--guide-reads-only` takes `--r2` alone and writes read
totals per guide and the assignment outcomes, without barcodes. Use it to
check a panel and the read layout before counting cells.

Tests: `tests/test_pipseq_guide_counts.py`, run in the image build, from
generated paired FASTQs to the table, metrics and matrix: all four phases,
barcode correction, rejection and ties, both multi-match settings, targets
before and after the spacer and at the read start, one-substitution matches,
ambiguous spacers and tied placements, BI bins, cell lists, lanes,
`--barcode-offset`, `--guide-reads-only` and malformed input.

## Validation

### Tests in the repository

- `core/legacy/test/test_pipseq.cpp` (`make -C core/legacy/source test_PipSeq`):
  decoding in all phases and bins, exact-first matching in both list orders,
  one and several one-substitution candidates under both
  `--soloPipseqMultiMatch` values, phase ties, malformed input, the fragment
  store (collapse, merging of stores, compaction), estimator edges, the worked
  example of the documentation and the trimming functions.
- `tests/test_pipseq_smoke.py`: FASTQ to matrix on a small generated genome,
  including reverse reads, duplicate fragment starts, fixed and estimated IPM,
  cell filtering, the mode's trimming against the same reads without technical
  sequence, BAM tags (unsorted and sorted), exon-priority gene assignment, the
  worked example of the documentation as reads (count and saturation) and
  ordinary UMI counting with the mode off.
- `tests/test_pipseq_gene_assignment.py` runs labeled FASTQ reads through
  the CLI default and the recipe feature. It checks the rejection counters,
  fragment ledger and raw matrix for nested and shared exons, an intronic
  control, antisense, splicing and two genomic placements. Of 49, 50 and 51
  exonic bases in a 100-base read overlapping two gene bodies, the recipe
  resolves the exonic gene at 51. For 19, 20 and 21 bases across the end of
  a single gene, the CLI default counts all three. The recipe feature counts
  20 and 21 with its default gene-end rule, `Body20`, and none with
  `--soloPipseqGeneEnd Reject`. These partial overlaps extend outside the
  transcript span. Every case runs with `Body20`, `Exon50` and `Reject`. The
  added cases
  cover reads that cross either end of a gene with 19 to 21 bases in its body
  or 49 to 51 bases in its exons. They also cover clipped bases that count
  toward the read length, two same-strand genes, a gene on the other strand, a
  read between two transcripts of one gene, exons that two transcripts share
  (counted once) and antisense reads. Four settings that the option refuses
  are checked as well.
- `tests/test_pipseq_edges.py`: EmptyDrops, empty matrices, merging across
  threads and calibration failures, on the smoke fixture's index.
- `tests/test_make_pipseq_reference_gtf.py`: the reference tool on a small
  generated GTF: each dropped class, read-through genes and transcripts, the
  documented list, both attribute names and the features-file check.
- `tests/test_make_pipseq_tier_lists.py`: the tier-list tool on generated
  barcode reads with known tier words: the words come back whatever the
  order of the reads, from gzipped and plain FASTQ; the counts in
  `summary.json`, `--compare`, and input with no usable read.
- `tests/run_perturb_addons_contract.sh` runs these Python tests together.
- `tests/test_pipseq_guide_counts.py` (the guide counter, run in the image
  build; see [Guide libraries](#guide-libraries)).
- `tests/run_perturb_addons_100k_regression.sh`: the mode on the first 100,000
  read pairs of SRR33231853 (GSE295097) with the bundled tier lists and
  `GeneFull_Ex50pAS`; mapping counts, the raw and filtered matrices, every row
  of `Pipseq.metrics.tsv` and the digest of `Pipseq.groups.tsv` are compared
  with `tests/fixtures/perturb_addons_100k_golden.json`. The fixture is made by
  `tests/setup_perturb_addons_100k_fixture.py` and is not tracked.
- `tests/run_pipseq_ipm_regression.sh` checks automatic calibration on 20
  complete barcodes. It compares every cell/gene ledger row and raw matrix
  entry with previously calculated counts. See the [fixture-host release
  check](RUNBOOK_PRODUCTION_MODULE_REGRESSION_SUITE.md#pip-automatic-calibration-on-the-fixture-host).

```bash
python3 tests/test_pipseq_smoke.py --star core/legacy/source/STAR --out tests/pipseq_output_example
```

### A public library with a deposited matrix

GSE295097 / GSM8942285 (run SRR33231853, 180,144,123 read pairs) has a
deposited filtered matrix of 5,675 cells. The GEO record names PIPseeker 3.3.3
and the paper names the DRAGEN Single Cell RNA app on BaseSpace; neither
states a version, an annotation or a gene filter, and neither links code. The
file names follow the published DRAGEN documentation, and the 40,429 features
are exactly the documented default list: GENCODE v44 on the reference
chromosomes without the pseudogene, shortRNA and rRNA classes. Sources and
checksums are in `tests/ARTIFACTS.md`. Only the filtered matrix is deposited:
there are no alignments and no unfiltered matrix, so nothing can be compared
read by read.

The runs used the raw read pair, the mode's defaults, tier lists derived from
reads, 16 threads and the reference of [Reference](#reference) on a GRCh38
primary-assembly genome. They predate `--soloPipseqGeneEnd`: the
`GeneFull_Ex50pAS` figures in this section leave reads past a gene end
without a gene, as `--soloPipseqGeneEnd Reject` does. Its 39,523 genes are all in the deposit's list; the
906 read-through genes it leaves out hold 0.2% of the deposited counts.

| | `GeneFull` | `GeneFull_Ex50pAS` |
| --- | ---: | ---: |
| Reads with an accepted barcode | 167,966,621 (93.2%) | same |
| Reads counted | 123,273,928 | 122,362,778 |
| Estimated transcripts, all barcodes | 38,704,199 | 38,410,374 |
| IPM | 1.484 | 1.482 |
| Deposited cell labels that have our counts | 5,675 of 5,675 | 5,675 of 5,675 |
| Per-cell total, ours / deposited | 1.068 | 1.063 |
| Per-cell totals, Pearson on log10 | 0.9997 | 0.9997 |
| Per-gene totals, Pearson on log1p | 0.927 | 0.956 |
| Genes with counts only in the deposit | 3,274 | 2,165 |
| (cell, gene) entries in both; equal | 11,034,381; 85.0% | 11,128,511; 84.8% |
| Wall time; peak memory | 480 s; 33.4 GB | 483 s; 33.7 GB |

The index accounts for about 30 GB of that memory. Every deposited label is
among our barcodes, with at least 6,074 reads.

#### The gene list

The same library was counted on three gene lists, each from GENCODE v44 on the
same genome. Counts are totals over the deposited cells with
`GeneFull_Ex50pAS`:

| Gene group | Genes | Deposited | 2024-A-style list | Documented list | Reference |
| --- | ---: | ---: | ---: | ---: | ---: |
| In every list, not touching an added gene | 36,492 | 23,559,202 | 24,858,738 | 24,971,711 | 24,958,906 |
| In every list, sharing a span and strand with an added protein-coding or lncRNA gene | 1,854 | 1,852,322 | 2,156,490 | 1,575,375 | 2,136,393 |
| Added protein-coding and lncRNA genes, 906 of them read-through | 977 | 61,438 | not listed | 69,796 | 2,693 |
| Mitochondrial tRNA | 22 | 484,807 | not listed | 494,499 | 494,301 |
| TEC | 1,056 | 10,561 | not listed | 10,045 | 10,045 |
| Ribozyme, artifact, vault RNA | 28 | 287 | not listed | 179 | 179 |
| Per-cell total, ours / deposited | | | 1.040 | 1.044 | 1.063 |

- **The 2024-A-style list** (38,606 genes) lacks genes that hold 2.1% of the
  deposited counts, most of it in the mitochondrial tRNA genes. Its ratio of
  1.040 is low for that reason.
- **The documented list** (40,429 genes) brings those genes in, and they agree
  with the deposit. Its read-through genes take reads away from their
  neighbours, because a read in a shared exon fits two genes: MIF falls from
  43,807 to 3,455 (deposited 35,684), TUBB3 from 60,852 to 18,914 (53,206) and
  EEF1G from 36,388 to 2,474 (33,677). With `GeneFull` the whole group falls
  to 492,925. The deposit shows no such loss; how it assigns these reads is
  not documented.
- **The reference** (39,523 genes) keeps the added genes and restores the
  neighbours. On it, our counts are 6.3% above the deposit per cell.

#### Checking the molecule counting

One more run on the reference wrote an unsorted BAM with `CB`, `UR`, `GX` and
`NH` (19 minutes, 22 GB). Its ledger and matrix are byte-identical to those of
the run in the table above.

**The mode against a recount from the BAM.** A separate Python script took
from the BAM every read with a barcode, one alignment, one gene and a valid
BI, collapsed them to fragments and applied [the recipe](#the-recipe). Its
reads, occupied bins, distinct fragments and counts equal the mode's ledger in
all 19,731,758 barcode and gene groups. Its IPM equals the mode's to 15 digits
(1.48178, from 1,153,925 groups).

**The deposited matrix against the recipe.** Only counts are deposited, so
each row is something the recipe implies for counts:

| What the recipe implies | In the deposited matrix |
| --- | --- |
| All 64 indexes are counted | Of our 3,796,773 entries with one bin of three or more reads, 96.0% have a deposited count. By index the share is 94.7% to 96.8%; for the four homopolymers, 94.8% to 96.3% |
| Up to ten bins the count is the number of bins | Our entries with one bin and four or more fragments: the deposited count is 1 in 97.5% of them and 1.01 on average |
| Above ten bins the count steps up to I / IPM | Entries with two to three fragments per bin: the deposited mean is 9.2 where we have ten bins (ours 10) and 15.5 where we have thirteen (ours 19.0). The share with a deposited count above our number of bins is 5% at ten bins, 62% at twelve and 84% at fifteen |
| One IPM for the library | Deposited over ours is 0.87 to 0.92 in every class from thirteen bins up, and 0.91 in the 30 entries with all 64 bins occupied |

**Where the 6% is.** In the deposited cells, our entries with at most ten bins
hold 20,318,562 counts of ours and 18,212,211 deposited ones. A least-squares
fit of the deposited count on our bins, by the reads a bin holds, gives 0.77
per bin with one read (6,424,069 bins), 0.89 per bin with two (4,247,969) and
0.98 per bin with three or more (9,646,524). About 70% of the difference is in
bins that rest on a single read. The recipe gives every occupied bin one
count, so this is a difference in which reads are counted, not in how
molecules are counted from them.

#### Where the two differ

The figures below come from an earlier `GeneFull_Ex50pAS` run on the
2024-A-style list and its tagged BAM, except where the reference is named;
every gene named is in all three lists.

- **Reads counted only by us.** Most of the bins behind the difference rest on
  one read (see
  [Checking the molecule counting](#checking-the-molecule-counting)). Reads in
  entries the deposit lacks align over shorter stretches (25% under 50 aligned
  bases, against 5% in entries that agree). These entries follow expression:
  across genes their number has a
  rank correlation of 0.94 with all our bins, over 27,000 genes. The deposit
  in turn has 856,052 entries we lack; 40% of their counts are in 100 genes.
- **Reads of multi-copy genes.** Ribosomal-protein genes are 19% higher in
  ours on the reference. Genes that contain a same-strand processed pseudogene which is not in
  the deposit's annotation are higher in the deposit (for example PLEKHA7 with
  `RPL36AP37`, SNX6 with `RPS19P3`, OOEP with `RPL39P3` and `RPS6P8`). The 100
  genes that hold most deposit-only counts total 711,440 there and 114,018 in
  ours; our alignments in them are mostly reads with several alignments
  (612,198 distinct cell and BI pairs), which this mode does not count, and
  few are left out by a gene rule (about 38,000). Trimming decides where such
  reads go: with the poly-A left on, STAR places them uniquely on the
  pseudogene copy, which carries a poly-A stretch in the genome (unique sense
  reads in the first four million, untrimmed against trimmed: PLEKHA7 2,313
  against 240, SNX6 1,083 against 199).
- **SLC26A3** has 102,220 deposited counts, in 5,672 of the 5,675 cells, and 2
  in ours. STAR places no read on the gene's strand there in the first four
  million reads; the reads it does place in the gene are poly-T reads that
  begin with reversed barcode sequence and have several alignments.
- **Gene ends.** `GeneFull_Ex50pAS` skips a transcript when the alignment
  extends beyond its span. `GeneFull` accepts a partial overlap with a unique
  same-strand gene. `--soloPipseqGeneEnd` assigns some of these reads (see
  [What the mode sets](#what-the-mode-sets)). At MT-CO2 the deposit has 118,960 counts and the
  `GeneFull_Ex50pAS` run on the reference has 62,768.
- **Cell set.** 675 barcodes outside the deposit total at least as much as the
  lowest deposited cell. None is one substitution from a deposited label;
  their genes detected and mitochondrial share are close to deposited cells of
  the same size. The documented threshold rule, applied to our totals with the
  documented expected-cell values of 2,000, 10,000 and 100,000, gives 4,298,
  18,101 and 25,946 cells.

**Aligners.** Illumina's note of 15 July 2026 compares its own aligner with
STAR on this chemistry. It reports the largest gene-level differences at
pseudogenes, lncRNAs, HLA and other repetitive loci, attributes them to how
each aligner scores a read with several placements, and says settings cannot
remove them. The multi-copy differences above are of that kind, and this
comparison does not take them further.

Checked and found to change little: trimming with cutadapt instead of the
mode's own, and no intron limit (per-gene correlation 0.929 against 0.930);
merging fragment starts within two bases of each other (1.3% fewer counts
above ten bins; 3.6% of neighbouring starts in a bin are that close).

### Existing modes

The same commands run with the `master` binary (024b72f) and the branch binary
give identical output: complex barcodes on two libraries, whitelist counting
with adapter clipping and BAM barcode tags, plain alignment with clipping, and
the Flex default-route test with `master` as the reference binary.
