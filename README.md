<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/FelixKrueger/TrimGalore/master/docs/public/logos/hero-dark.svg">
    <img alt="Trim Galore" src="https://raw.githubusercontent.com/FelixKrueger/TrimGalore/master/docs/public/logos/hero-light.svg" width="800">
  </picture>
</h1>

Consistent quality and adapter trimming for next-generation sequencing data, with special handling for RRBS libraries.


[![CI](https://github.com/FelixKrueger/TrimGalore/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/FelixKrueger/TrimGalore/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/trim-galore)](https://crates.io/crates/trim-galore)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg)](https://bioconda.github.io/recipes/trim-galore/README.html)
[![install with homebrew](https://img.shields.io/homebrew/v/trim-galore)](https://formulae.brew.sh/formula/trim-galore)

<h3 align="center"><a href="https://www.trimgalore.com/">https://www.trimgalore.com/</a></h3>

> [!NOTE]
> **Trim Galore v2.x** is a single static binary with no external dependencies — no Java, Python, Cutadapt or FastQC install. Adapter detection and trimming, quality trimming, filtering and compression run in one pass over the data, with optional FastQC reporting from a bundled library afterwards; input and output can be either FASTQ or unaligned BAM. Existing v0.6.x command lines and output filenames carry over, and CI checks the core flag paths byte-for-byte against Perl 0.6.11. For the deliberate departures, the capabilities the Perl version did not have, and benchmarks, see the [migration notes](https://www.trimgalore.com/reference/migration/).

## Features

- **Adapter auto-detection** — automatically identifies Illumina, Nextera, Small RNA, and BGI/DNBSEQ adapters from the first 1M reads. Stranded Illumina remains explicit (`--stranded_illumina`) because its sequence is ambiguous with Nextera.
- **Multi-adapter support** — specify multiple adapters by repeating `-a`/`-a2` or via `-a "file:adapters.fa"`, with optional multi-round trimming (`-n`)
- **Quality trimming** — Phred-based trimming from the 3' end (BWA algorithm)
- **Paired-end** — single-pass processing of both reads with automatic pair validation
- **RRBS** — MspI end-repair artifact removal, directional and non-directional libraries
- **Poly-G trimming** — sequence-based removal of no-signal G-runs at the 3' end of Read 1 *and* Read 2 from 2-colour instruments (NovaSeq, NextSeq, NovaSeq X). The artifact is sequencer-induced (overrun → "no signal" called as G), so it manifests at the 3' end of every read regardless of strand. Auto-detected from the data; opt-out with `--no_poly_g`
- **NextSeq / 2-colour quality trim** — `--nextseq N` / `--2colour N` applies 2-colour-aware quality trimming (opt-in; replaces `-q`)
- **Poly-A trimming** — built-in removal of poly-A tails without external tools; recommended for mRNA-seq / poly-A-selected RNA-seq libraries
- **Parallel processing** — `--cores N` runs trimming and gzip compression on N worker threads, plus a reader per input file, a batcher and a writer for FASTQ input (N+4 threads in total paired-end, N+3 single-end); uBAM input uses 2N+4, as its records are converted on N more threads; near-linear speedup up to `--cores 8` for paired-end runs, then gzip-output I/O typically becomes binding
- **Clumpify compression (v2.2+)** — opt-in `--clumpify` reorders reads by canonical 16-mer minimizer so similar reads share gzip dictionary windows; combined with `--compression 1–9` it shrinks output 15–55% on fragment-clustered data (ATAC, Ribo, RRBS, RNA-seq, MiSeq amplicons). Coverage-diverse data (WGBS PE, scRNA-seq R2) regress — see [Clumpy compression](https://www.trimgalore.com/performance/clumpy/) for the per-data-type guidance
- **Lossless reorder-only mode** — opt-in `--clump_only` applies the same clumping reorder as a standalone run-and-exit mode, without any trimming, filtering, or adapter detection. Output records are byte-identical to input records (header + sequence + quality); only file-level order changes. Supports both FASTQ and unaligned BAM (uBAM) in/out via `--output-format ubam`; aux tags round-trip losslessly via `--preserve-tags`. Suits archival recompression pipelines (including 10X-style single-cell uBAM with `CB`/`UB` tags) that need the size reduction but require record-level fidelity. See [Clump-only](https://www.trimgalore.com/modes/clump-only/) for details
- **Multiome / scATAC passthrough** — opt-in `--passthrough <FILE>` carries a third FASTQ (typically the I1/I2 cell-barcode read) untrimmed but in lockstep with R1/R2; records dropped by length/quality/N filters cascade to the passthrough output. Designed for 10X Multiome ATAC-seq libraries with modified ATAC adapters that Cellranger Arc can't detect — trim R1/R2 against your own `-a`/`-a2` while keeping the barcode read aligned in a single invocation. Per-record three-way header sync check catches mid-file truncation / desync loudly.
- **FastQC integration** — optional quality reports built in via the bundled [fastqc-rust](https://crates.io/crates/fastqc-rust) library; produces FastQC 0.13.0-compatible HTML + ZIP outputs without requiring Java or an external `fastqc` on `$PATH`. `--fastqc` reports on the trimmed output, `--fastqc_raw` on the input before trimming, and the two carry distinct sample names into MultiQC with no pipeline-side configuration. From `--cores 4` both mates of a pair are analysed at once
- **MultiQC compatible** — trimming reports parse cleanly in MultiQC dashboards (text + JSON)
- **Demultiplexing** — 3' inline barcode demultiplexing

## Installation

### From crates.io

Requires the [Rust toolchain](https://rustup.rs/) (1.88+):

```bash
cargo install trim-galore
```

### From bioconda

```bash
conda install -c bioconda trim-galore
```

### From Homebrew

Available in [homebrew-core](https://formulae.brew.sh/formula/trim-galore) for macOS and Linux:

```bash
brew install trim-galore
```

### Build from source

```bash
git clone https://github.com/FelixKrueger/TrimGalore.git
cd TrimGalore
cargo build --release
# Binary is at target/release/trim_galore
```

### Latest development version

To install the latest unreleased changes directly from the development branch:

```bash
cargo install --git https://github.com/FelixKrueger/TrimGalore --branch dev trim-galore --force
```

The `--force` flag overwrites any existing `trim_galore` binary (e.g. an earlier install from crates.io).

### Docker

Multi-arch images (amd64 + arm64) are available from GitHub Container Registry:

```bash
docker run --rm -v "$PWD":/data -w /data ghcr.io/felixkrueger/trimgalore:latest trim_galore input.fastq.gz
```

FastQC is built into the binary itself via the bundled fastqc-rust library — no external `fastqc` or Java runtime needed in the image. Tags published: `:latest` (latest stable, currently `v2.7.0`), `:v2.7.0` (pinned to a specific release), `:beta` (latest prerelease — only set during an active beta cycle), and `:dev` (every push to the `dev` branch). See the [docs site install page](https://www.trimgalore.com/install/) for the full table.

### Prebuilt binaries

Prebuilt binaries for Linux (x86_64, aarch64) and macOS (Apple Silicon) are available on the [Releases](https://github.com/FelixKrueger/TrimGalore/releases) page. Intel Mac users: install via `cargo install trim-galore` (local build) or use the Docker `amd64` image.

## Usage

```bash
# Single-end
trim_galore input.fastq.gz

# Paired-end
trim_galore --paired file_R1.fastq.gz file_R2.fastq.gz

# Parallel processing (recommended for large files)
# Near-linear speedup up to ~8 cores on v2.2.0; beyond that the
# gzip-output I/O on the storage layer typically becomes binding.
trim_galore --cores 8 --paired file_R1.fastq.gz file_R2.fastq.gz

# RRBS mode
trim_galore --rrbs --paired file_R1.fastq.gz file_R2.fastq.gz

# Run FastQC on trimmed output
trim_galore --fastqc input.fastq.gz

# Run FastQC on the input as well, before trimming. Writes
# `*_raw_fastqc.html`/`.zip`; MultiQC reads the two sets as separate samples.
trim_galore --fastqc_raw --fastqc input.fastq.gz

# uBAM (unaligned BAM) input — single-end
# Auto-detected by content (BAM\1 magic in decompressed payload); no flag needed.
trim_galore sample.bam

# uBAM input — paired (interleaved single file, R1/R2 by FREAD1/FREAD2 flag).
# Mate-adjacent ordering required (samtools sort -n / collate / Picard / fgbio
# all emit this); the de-interleaver errors on grouped input with a
# `samtools collate` remediation pointer.
trim_galore --paired interleaved.bam

# Preserve BAM aux tags (CB, UB, RX, …) into the FASTQ header (samtools
# `-T`-compatible, tab-separated). Ignored for FASTQ input.
trim_galore --preserve-tags CB,UB sample.bam

# uBAM output — emit unaligned BAM instead of FASTQ. Uses --cores; the
# input `@HD`/`@PG` chain is propagated and a trim_galore `@PG` line is
# appended. Paired output is ONE interleaved BAM (`<stem>_val.bam`) with
# FREAD1/FREAD2 flag bits per record (samtools/Picard/fgbio convention).
# `--fastqc` works on uBAM output too; paired mode produces ONE report per
# pair covering both mates pooled (a consequence of the interleaved shape —
# you lose the per-mate R1 vs R2 quality curve you'd get from FASTQ output).
trim_galore --output-format ubam sample.bam
trim_galore --paired --output-format ubam interleaved.bam

# Preserve aux tags THROUGH trimming (uBAM-in → uBAM-out). A/Z/i/f scalar
# tags round-trip; B (array) and H (hex) types are not supported in v1.
trim_galore --preserve-tags CB,UB --output-format ubam sample.bam
```

For the complete list of options:

```bash
trim_galore --help
```

### Output files

| Mode | Trimmed output | Reports |
|------|---------------|---------|
| Single-end | `*_trimmed.fq.gz` | `*_trimming_report.txt` + `*_trimming_report.json` |
| Paired-end | `*_val_1.fq.gz` / `*_val_2.fq.gz` | per-read text + JSON reports |
| Unpaired (with `--retain_unpaired`) | `*_unpaired_1.fq.gz` / `*_unpaired_2.fq.gz` | |
| Single-end, `--output-format ubam` | `*_trimmed.bam` | (same text + JSON reports) |
| Paired-end, `--output-format ubam` | `*_val.bam` (ONE interleaved BAM) | R1 + R2 reports |

Output compression mirrors the input: gzipped input (`*.fastq.gz`) produces gzipped output (`*.fq.gz`); plain input (`*.fastq`) produces plain output (`*.fq`). Pass `--dont_gzip` to force plain output regardless. By default, gzip output is written at compression level 2; pass `--compression <N>` (1–9) to override. Decompressed content is byte-identical regardless of level. Level-2 `.fq.gz` files are about 30% smaller than level 1 for up to ~15% more CPU, and roughly 20% larger than level 6; `--compression 1` gives the fastest run.

Pass `--clumpify` to reorder reads inside each gzip member by canonical 16-mer minimizer so reads sharing similar sequence land adjacent on disk, letting gzip's 32 KB dictionary find longer back-references. The right configuration depends on what the trimmed FASTQ is used for:

```bash
# Pipeline intermediates (deleted after the run): reorder is essentially free
# and shrinks the file 15–35% on most data — less I/O for the next step.
trim_galore --clumpify <input>

# Long-term storage / disk-constrained workdirs: add gzip L6 for 15–50% saving
# at 4–6× plain wall.
trim_galore --clumpify --compression 6 <input>

# Archival use, max compression
trim_galore --clumpify --compression 9 <input>

# Smaller output without the reorder cost (e.g. for 10x scRNA-seq, see docs)
trim_galore --compression 6 <input>
```

No information loss — only the on-disk order of records changes. Output records are byte-identical to the unsorted output and trimming reports are unaffected. `--clumpify` requires `--cores >= 2`.

Memory budget is controlled by the global `--memory` flag (default `1G`); bigger budgets give bigger per-gzip-member sort runs and better compression up to roughly the uncompressed input size, with sharply diminishing returns above ~2 GB. With enough memory, `--clumpify --compression 9` gets you within 1–2 percentage points of `bbmap clumpify` and `stevekm/squish` on the same data.

Intended for short reads (Illumina, AVITI). Long-read inputs (Oxford Nanopore, PacBio) and 10x scRNA-seq typically see no benefit or a small negative result; see [Clumpy compression](https://www.trimgalore.com/performance/clumpy/) for per-data-type recommendations.

The JSON report contains the same statistics as the text report in a structured format (schema v1), designed for native parsing by MultiQC.

## Documentation

Full documentation is published at [https://www.trimgalore.com/](https://www.trimgalore.com/)

- [User Guide](https://www.trimgalore.com/guide/overview/) — full reference for all options and modes
- [RRBS Guide](https://www.trimgalore.com/rrbs/guide/) — bisulfite sequencing and RRBS-specific guidance
- [Migration notes](https://www.trimgalore.com/reference/migration/) — what changed in the Rust rewrite
- [Benchmarks](https://www.trimgalore.com/performance/benchmarks/)

## Credits

_Trim Galore_ was developed at The Babraham Institute by [@FelixKrueger](https://github.com/FelixKrueger/), now part of [Altos Labs](https://altoslabs.com/).

## License

[GPL-3.0](LICENSE)
