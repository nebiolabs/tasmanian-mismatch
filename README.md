# Tasmanian-mismatch

[![CI](https://github.com/nebiolabs/tasmanian-mismatch/actions/workflows/ci.yml/badge.svg)](https://github.com/nebiolabs/tasmanian-mismatch/actions/workflows/ci.yml)
[![Coverage](badges/coverage.svg)](https://github.com/nebiolabs/tasmanian-mismatch/actions/workflows/ci.yml)
[![Perf](badges/bench.svg)](benches/history/ci.csv)

## Abstract

DNA preservation, extraction, fragmentation, and library preparation can introduce systematic sequencing errors that are distinct from true biological variation. These artifacts often follow characteristic patterns tied to sequence context, strand orientation, or position within a read — for example, FFPE samples are known to produce read-position-dependent mismatch signatures. Tasmanian-Mismatch was built to characterize and quantify such error patterns across sequencing datasets, helping researchers distinguish technical artifacts from genuine genomic variation. The resulting models can also be used to recalibrate base-quality scores, reducing the technical noise passed to downstream variant callers and improving the accuracy of variant discovery.

Tasmanian-Mismatch is a toolkit for mismatch analysis on indexed BAM files against a reference FASTA. The repository currently builds three binaries:

- `tasmanian-mismatch`: count mismatches by read position or fragment position
- `tasmanian-diagnostics`: report genomic mismatch sites, overlap inconsistencies, and read-position discount tables
- `tasmanian-rescale-quality`: rescale BAM quality scores from a tab-delimited matrix

## Example Visualization

Generate an interactive HTML plot from any output TSV:
```bash
pixi run python scripts/visualize.py tests/fixtures/test_data.tsv
```

![Visualization](test_data_visualization.png)

## Build

```bash
cargo build --release
```

Release binaries:

```text
./target/release/tasmanian-mismatch
./target/release/tasmanian-diagnostics
./target/release/tasmanian-rescale-quality
```

## Inputs

- Coordinate-sorted BAM with index (`.bai`)
- Reference FASTA
- Optional BED file for masking or whole-read filtering
- Optional discount table from `tasmanian-diagnostics`
- Optional rescaling matrix for `tasmanian-rescale-quality`

## Binary Overview

### `tasmanian-mismatch`

Count mismatch classes such as `C>T`, `G>A`, `A>C` by either read position or fragment position.

Basic usage:

```bash
tasmanian-mismatch <BAM> <REFERENCE_FASTA> [OPTIONS]
```

Common options:

```bash
-t, --threads <N>                 Number of threads (0 keeps rayon default)
-r, --region-size <BP>            Region size for indexed chunking
-q, --min-base-quality <QUAL>     Minimum base quality
-m, --min-map-quality <MAPQ>      Minimum mapping quality
--position-mode <read|insert>     Position mode (default: insert)
--overlap-mode <cut|stretch>      Overlap handling mode
--discount-table <TSV>            Discount table from tasmanian-diagnostics
-b, --bed-file <BED>              BED file for masking/filtering
--bed-filter-mode <mask|filter|include>  BED handling mode ('include' keeps only reads
                                          overlapping the BED file -- an in-silico exome/panel
                                          restriction; 'mask'/'filter' exclude BED regions)
-f <FLAGS>                        SAM flags that must be present
-F <FLAGS>                        SAM flags that, if present, skip a read
-G <FLAGS>                        SAM flags that, if all present, skip a read
--min-fragment-length <LEN>       Minimum fragment length for insert mode
--max-fragment-length <LEN>       Maximum fragment length for insert mode
--min-position <N>                Minimum position-mode axis position (1-based, inclusive) to include
--max-position <N>                Maximum position-mode axis position (1-based, inclusive) to include
--max-read-length <LEN>           Read length for the position axis (default: longest of the first
                                  10,000 reads); set it when combining runs. Long-read data
                                  (ONT, PacBio) requires both --position-mode read and
                                  --max-read-length <LEN>
--methylation-mode                Collapse methylation-driven mismatch classes
--normalize                       Write normalized frequencies instead of raw counts
--emit-rescaling-matrix           Emit matrix rows for tasmanian-rescale-quality
--rescaling-edge-bp <N>           Bases excluded from each read end when estimating the
                                  baseline rate for --emit-rescaling-matrix (default: 15);
                                  set to the extent of library-prep end damage
--plot                            Launch the optional Bokeh visualization
-o, --output-file <TSV>           Output path
```

Examples:

```bash
# Raw mismatch counts by fragment position
tasmanian-mismatch sample.bam reference.fa \
  --position-mode insert \
  -o mismatch_counts.tsv

# Read-position counts with a diagnostics-derived discount table
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --discount-table variant_discounts.tsv \
  -o mismatch_counts.tsv

# Pipe discount table via stdin (use '-' to read --discount-table from stdin)
cat variant_discounts.tsv | tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --discount-table - \
  -o mismatch_counts.tsv

# Normalized frequencies instead of integer counts
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --normalize \
  -o mismatch_normalized.tsv

# Restrict to read positions 5-40 (e.g. to minimize sequencer read quality effects)
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --min-position 5 \
  --max-position 40 \
  -o mismatch_positions_5_40.tsv

# Long-read data (ONT, PacBio): always pass BOTH --position-mode read and
# --max-read-length. Insert mode (the default) does not support long reads.
# Reads longer than the axis keep their 5' and 3' ends (half the axis each)
# and skip the bases in between.
tasmanian-mismatch ont_sample.bam reference.fa \
  --position-mode read \
  --max-read-length 1000 \
  -o mismatch_long_reads.tsv

# Emit rescaling matrix rows to stdout (or -o file.tsv)  --> _Under development_
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --emit-rescaling-matrix

# Keep only reads overlapping the given BED regions, e.g. In-silico exome
tasmanian-mismatch sample.bam reference.fa \
  -b exome_targets.bed --bed-filter-mode include \
  -o mismatch_exome_only.tsv
```

### `tasmanian-diagnostics`

Produce four diagnostic outputs:

- genomic mismatch sites (`potential_variants.tsv`)
- paired-read overlap inconsistencies (`read_pair_inconsistencies.tsv`)
- paired-read overlap opportunities, the denominator for the inconsistencies (`read_pair_overlap_opportunities.tsv`)
- mismatch discount table (`variant_discounts.tsv`)
- optionally, optical duplicates compared with their originals (`--optical-duplicates-output`)

Basic usage:

```bash
tasmanian-diagnostics <BAM> <REFERENCE_FASTA> [OPTIONS]
```

Common options:

```bash
-t, --threads <N>                    Number of threads (0 keeps rayon default)
-r, --region-size <BP>                Region size for parallel processing
-q, --min-base-quality <QUAL>         Minimum base quality
--min-map-quality <MAPQ>              Minimum mapping quality
-m, --methylation                     Convert C/T in read 1 back to C (bisulfite/EM-seq)
--use-insert-mode                     Use fragment-level instead of read-level positions; the
                                      discount table then does not match tasmanian-mismatch
                                      (use read mode for --discount-table)
--use-read-len-max [<LEN>]            Read length for the position axis (default: longest of the
                                      first 10,000 reads); use the same value as tasmanian-mismatch
                                      --max-read-length so discount rows line up
--min-fragment-length <LEN>           Minimum estimated fragment length for a read to be counted
--max-fragment-length <LEN>           Maximum estimated fragment length for a read to be counted
--genomic-threshold <N>               Minimum supporting reads for reporting a genomic site
--genomic-depth-threshold <N>         Minimum depth (reads passing -q, one per overlapping pair) for reporting a genomic site
-b, --bed-file <BED>                  BED file for masking/filtering
--bed-filter-mode <mask|filter|include>  BED handling mode (requires -b)
-f <FLAGS>                            SAM flags that must be present
-F <FLAGS>                            SAM flags that, if present, skip a read
-G <FLAGS>                            SAM flags that, if all present, skip a read
--variants-output <TSV>               Genomic variants output (default: potential_variants.tsv)
--inconsistencies-output <TSV>        Overlap inconsistencies output (default: read_pair_inconsistencies.tsv)
--opportunities-output <TSV>          Overlap opportunities output (default: read_pair_overlap_opportunities.tsv)
--optical-duplicates-output <TSV>     Compare optical duplicates with their originals (off unless given)
--discount-output <TSV>               Discount table output (default: variant_discounts.tsv), use '-' for stdout
```

Example:

```bash
tasmanian-diagnostics sample.bam reference.fa \
  --variants-output potential_variants.tsv \
  --inconsistencies-output read_pair_inconsistencies.tsv \
  --discount-output variant_discounts.tsv
```

Direct piping to `tasmanian-mismatch` is supported by writing discounts to stdout:

```bash
tasmanian-diagnostics sample.bam reference.fa \
  --variants-output potential_variants.tsv \
  --inconsistencies-output read_pair_inconsistencies.tsv \
  --discount-output - | \
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --discount-table - \
  -o mismatch_counts.tsv
```

The `variant_discounts.tsv` output can be consumed by `tasmanian-mismatch` using `--discount-table`.

### `tasmanian-rescale-quality`

Rewrite BAM base qualities from a rescaling matrix keyed by read number, read position, reference base, and observed read base.

Basic usage:

```bash
tasmanian-rescale-quality <BAM> <REFERENCE_FASTA> <MATRIX_TSV> [OPTIONS]
```

Use `-` as `<MATRIX_TSV>` to read matrix rows from stdin.

Example:

```bash
tasmanian-rescale-quality sample.bam reference.fa quality_matrix.tsv \
  -o rescaled.bam

# Consume matrix from stdin
cat quality_matrix.tsv | tasmanian-rescale-quality sample.bam reference.fa - \
  -o rescaled.bam
```

## Workflow

The intended workflow is:

1. Run `tasmanian-mismatch` to get raw mismatch counts.
2. Optionally run `tasmanian-mismatch --normalize` to get within-group mismatch frequencies.
3. Optionally convert normalized frequencies into a rescaling matrix for `tasmanian-rescale-quality`.
4. Run `tasmanian-diagnostics` when you need genomic-site summaries or a discount table.
5. Feed `variant_discounts.tsv` back into `tasmanian-mismatch` via `--discount-table` if desired.

Important distinction:

- `tasmanian-mismatch` output is not the direct input to `tasmanian-rescale-quality`
- `tasmanian-rescale-quality` expects a matrix with columns `read_num`, `position`, `ref_base`, `read_base`, `scaling_factor`
- `variant_discounts.tsv` is for `tasmanian-mismatch`, not for `tasmanian-rescale-quality`

Direct pipe from mismatch into rescale-quality:

```bash
tasmanian-mismatch sample.bam reference.fa \
  --position-mode read \
  --emit-rescaling-matrix | \
tasmanian-rescale-quality sample.bam reference.fa - \
  -o rescaled.bam
```

## Output Formats

### `tasmanian-mismatch` raw output

Read-position mode:

```tsv
base_change	read_num	reference_order	read_position	count
C>T	1	1	42	18
C>A	1	1	42	3
G>A	2	2	17	11
```

Fragment-position mode uses the same columns except `read_position` becomes `fragment_position`.

### `tasmanian-mismatch --normalize`

```tsv
base_change	read_num	reference_order	read_position	normalized_frequency
C>T	1	1	42	0.782609
C>A	1	1	42	0.130435
C>G	1	1	42	0.043478
```

Normalization is performed within each `(read_num, position, ref_base)` group. For example:

```text
C>T / (C>A + C>C + C>G + C>T)
```

If a group's total count is zero (e.g. after `--discount-table` has reduced every count in the group to zero), its frequency is reported as `0.0` rather than `NaN`.

### `potential_variants.tsv`

```tsv
chromosome	position	reference_base	mismatch_base	count	depth	distinct_read_positions
chr1	10452	C	T	12	38	11
chr1	20891	G	A	9	27	9
chr2	450103	A	C	15	41	13
```

- `count`: reads supporting the mismatch.
- `depth`: reads covering the site that pass the same filters (`-q`, MAPQ, flags).
  Where mates overlap, each pair counts once in both `count` and `depth`, so
  `count / depth` is the observed allele fraction.
- `distinct_read_positions`: distinct (mismatch type, read position, read number)
  combinations among the supporting reads. Real variants appear at many read
  positions; PCR duplicates and position-dependent artefacts pile up on few, so a
  low `distinct_read_positions / count` flags a suspicious site. It saturates at
  high support (a 76 bp read pair offers at most ~150 combinations).

### `read_pair_inconsistencies.tsv`

```tsv
r1_position	r2_position	discordance_type	count
18	83	R1:A_R2:G	5
19	82	R1:C_R2:T	3
20	81	R1:G_R2:A	7
```

One row per overlapping base pair where both mates passed `-q` and their bases differ.

- `R1` and `R2` are read 1 and read 2 as flagged in the BAM (the instrument's reads), not the
  leftmost and rightmost mate.
- `r1_position` and `r2_position` are on the same read-mode axis as `tasmanian-mismatch
  --position-mode read` and the discount table: 1-based, counted from each read's own 5' end,
  with length set by `--use-read-len-max`. This holds with `--use-insert-mode` too.
- Both bases in `discordance_type` are written in read 1's sequencing orientation (complemented
  when read 1 maps to the reverse strand). `R1:C_R2:T` means read 1 read C and read 2 reported
  T for the same base, on read 1's strand; agreement would be the same letter.

Files written before this layout used `read1_position`/`read2_position` headers, the leftmost
mate as "R1", 0-based stored-sequence indexes and forward-strand bases. Do not mix the two.

### `read_pair_overlap_opportunities.tsv`

```tsv
r1_position	r2_position	r1_base	min_quality_bin	compared	discordant
18	83	A	30	1204	2
18	83	A	40	51873	3
19	82	C	40	49920	3
```

One row per overlapping base pair where both bases passed `-q`, keyed by the same
`(r1_position, r2_position)` as `read_pair_inconsistencies.tsv`, the read 1 base (in read 1's
orientation), and `min(R1 quality, R2 quality)` in bins of 10 (`30` = Q30–39).
`discordant / compared` is the discordance rate. Summed over `r1_base` and `min_quality_bin`,
`discordant` equals the inconsistency `count` summed over `discordance_type` at the same
positions. Use `compared` as the denominator when comparing inconsistency counts across samples
with different depth, overlap fraction or insert-size distribution.

### Optical duplicates (`--optical-duplicates-output`)

```tsv
read_num	position	original_base	duplicate_base	min_quality_bin	count
1	6	T	T	40	1822
1	6	T	A	40	1
```

An optical duplicate and its original are two clusters grown from one library molecule, so
where they differ the error comes from the sequencer (on-flowcell amplification, imaging, base
calling), not from the library. Compare it with the R1/R2 overlap inconsistencies, which also
include single-strand damage present in the library molecule.

- Needs duplicates marked with their type: `samtools markdup -d <optical distance>` (writes
  `dt:Z:SQ`/`dt:Z:LB`) or Picard MarkDuplicates with `TAGGING_POLICY=All` (writes
  `DT:Z:SQ`/`DT:Z:LB`). Without such tags nothing is collected and a warning is logged.
- Duplicate sets are rebuilt from each mate's unclipped 5' end and strand (the mate's from the
  `MC` tag). A set is compared only if it has exactly one unflagged read (the original) and all
  its duplicates are optical. Sets that also hold library (`LB`) or untagged duplicates are
  skipped: there the optical copy may be of a PCR duplicate, which would let library errors in.
  The log reports how many sets were compared and why others were skipped.
- Reads are compared cycle by cycle from the 5' end, independent of how each was aligned or
  clipped. `position` is the duplicate's position on the read-mode axis; bases are in read
  orientation; `min_quality_bin` is min(original, duplicate quality) in bins of 10. Only bases
  where both pass `-q` are counted, and concordant comparisons are included, so
  `sum(count where bases differ) / sum(count)` is the discordance rate for any stratum.
- `-f`/`-F`/`-G` do not apply to this table (`-F 1024` would remove the duplicates);
  mapping quality, unmapped, secondary, supplementary and QC-fail filters do.

### `variant_discounts.tsv`

```tsv
mismatch_type	read_num	read_position	discount_count
C>T	1	42	6
G>A	2	17	4
A>C	1	88	9
```

This table is read-position keyed and can be supplied to `tasmanian-mismatch` through `--discount-table`.

### Rescaling matrix for `tasmanian-rescale-quality`

```tsv
1	42	C	T	0.85
1	42	C	A	1.10
2	17	G	A	0.65
```

Columns:

```text
read_num    position    ref_base    read_base    scaling_factor
```

## BED Filtering

BED-aware handling is available in both `tasmanian-mismatch` and `tasmanian-diagnostics`.

```bash
# Mask bases overlapping BED intervals
tasmanian-mismatch sample.bam reference.fa \
  -b regions.bed \
  --bed-filter-mode mask

# Drop whole reads overlapping BED intervals
tasmanian-mismatch sample.bam reference.fa \
  -b regions.bed \
  --bed-filter-mode filter
```

Modes:

- `mask`: skip only aligned positions overlapping BED intervals
- `filter`: skip the whole read if any aligned portion overlaps a BED interval

See [BED_FILTERING.md](BED_FILTERING.md) for details.

## Integration Tests

Current integration coverage:

- [tests/mismatch_integration.rs](tests/mismatch_integration.rs): fixture-driven test for `tasmanian-mismatch`
- [tests/diagnostics_integration.rs](tests/diagnostics_integration.rs): fixture-driven test for `tasmanian-diagnostics`
- [tests/rescale_integration.rs](tests/rescale_integration.rs): end-to-end test for `tasmanian-rescale-quality`
- [tests/all_binaries_and_pipes_integration.rs](tests/all_binaries_and_pipes_integration.rs): end-to-end test piping all three binaries together

Each integration test synthesizes its own minimal BAM fixture at runtime (into a temp directory); no BAM files are checked into the repo. Reusable helpers live in [tests/test_utils.rs](tests/test_utils.rs).

Run the full test suite with:

```bash
cargo test --all-targets
```

CI comes from [nebiolabs/rust-ci](https://github.com/nebiolabs/rust-ci). It runs the test
suite once under coverage instrumentation. To produce the same report locally, install
grcov and clone rust-ci to `~/src/rust-ci`, then run:

```bash
python3 ~/src/rust-ci/scripts/coverage.py
# HTML: target/coverage/html/index.html
```

## Performance

Every push to `master` times `tasmanian-mismatch` with hyperfine on a GitHub runner. The
input is the EM-seq paper's 10 ng FFPE library, chr20:57,000,001-58,000,000 subsampled to
25% (about 43k reads), against a 1 Mb reference. `scripts/make_bench_fixtures.sh` builds
it. The cases are
defined under `[package.metadata.bench]` in `Cargo.toml`. Each result is appended to
[`benches/history/ci.csv`](benches/history/ci.csv) and the chart below is redrawn:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="benches/history/time-ci-dark.svg">
  <img alt="Wall-clock time for each benchmark across recorded runs" src="benches/history/time-ci-light.svg">
</picture>

On a pull request, CI comments with each result compared against `master`'s recent runs on
the same CPU model. To record a local run, install hyperfine 2 and clone rust-ci to
`~/src/rust-ci`, then run `python3 ~/src/rust-ci/scripts/bench.py`. History is kept per
machine (`benches/history/<host>.csv`), because times from different machines are not
comparable.

## Notes

- The `-m` short flag differs by binary: it's `--min-map-quality` on `tasmanian-mismatch` but `--methylation` on `tasmanian-diagnostics`. Double-check which binary you're invoking when using short flags.
- `tasmanian-mismatch` and `tasmanian-diagnostics` currently use slightly different emitted position conventions in some outputs; tests document the current behavior.
- `frequencies_to_rescaling_matrix` exists as a placeholder conversion step in the library and currently emits `1.0` scaling factors.
- `reference_order` in mismatch output indicates which read in a pair appears first in reference coordinates.

## License
AGPL v3
