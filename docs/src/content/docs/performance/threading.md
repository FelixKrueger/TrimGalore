---
title: Threading model
description: Why the Rust rewrite is faster. Single-pass paired-end, worker-pool parallelism, and a fixed cost of 4 threads (paired-end) or 3 (single-end) for FASTQ input.
---

## Why the speedup is larger than "Rust is faster"

**The bottleneck is gzip, not trimming.** The actual trimming logic (adapter alignment, quality clipping) is ~5% of runtime; the other 95% is gzip compression (~60%) and decompression (~30%). Rust's speed advantage over Perl/Python only applies to that 5%.

The remaining speedup is therefore architectural rather than language-level. Three changes account for it.

## 1. Single-pass vs three-pass

Trim Galore runs Cutadapt on R1, then R2, then pair-validates: reading and recompressing the data three separate times. v2.x does everything in one pass.

## 2. Worker-pool parallelism

Each worker independently handles trimming **and** gzip compression for its batch of reads, producing independently-compressed gzip blocks concatenated in order (valid per RFC 1952). This distributes the dominant cost (compression) across N workers instead of funneling through one thread.

## 3. Fewer threads, more work per thread

v2.x uses a single process with a fixed infrastructure cost for FASTQ input: one reader thread per input file, a batcher and a writer.

```
--cores N thread breakdown (FASTQ input):
  N worker threads (each: trim + gzip compress -> independent gzip block)
  1 reader thread per input file (decompresses gzip input): 2 paired-end, 1 single-end
  1 batcher thread (creates numbered batches of 4096 reads)
  1 main thread (collects blocks in order -> writes to output files)
                                  = N+4 paired-end, N+3 single-end
```

Several single-end inputs are processed one after another, so N+3 is the single-end trimming peak whatever the number of files. `--passthrough` reads its third file on a reader of its own, so a paired-end run with it uses N+5.

Legacy Perl Trim Galore (v0.6.x) instead orchestrated three subprocesses (Cutadapt + pigz compress + pigz/igzip decompress) that each spawned their own threads, peaking around `3N+3` even with the nf-core module passing `task.cpus - 4` to `-j`. See the [migration guide](/reference/migration/#whats-new-in-v2) for the full v0.6.x → v2 contrast.

At `--cores 1`, the worker-pool is bypassed entirely: a single thread does everything with zero parallelism overhead (1 thread, 5 MB RAM). From `--cores 2` upward the FASTQ model above applies ([uBAM input](#ubam-input) uses 2N+4): each added core is exactly 1 worker thread plus ~10 MB of memory on top of the fixed-cost threads. Wall-clock speedup is **near-linear up to `--cores 8` for paired-end runs**; beyond that, gzip-output I/O on the storage layer typically becomes binding before workers run out of useful per-read work, so each additional core helps progressively less.

The bundled FastQC (`--fastqc_raw`, `--fastqc`) runs before or after trimming, never alongside it, with N+4 threads (1 at `--cores 1`). From `--cores 4` it analyses two files at a time, such as the mates of a pair. Its threads are CPU-bound, unlike some of the trimming stage's fixed threads, so a job that books exactly `--cores N` CPUs is oversubscribed while FastQC runs.

For reference, the contrast against the legacy Perl 0.6.x model at the same `-j N` / `--cores N` setting:

| Cores | Perl 0.6.x threads (~3N+3) | v2.x threads, paired-end (N+4) |
|------:|---------------------------:|-----------------------:|
| 1 | up to ~6 | 1 |
| 4 | up to ~15 | 8 |
| 8 | up to ~27 | 12 |
| 16 | not measured | 20 |

The comparison is for paired-end FASTQ input (Perl 0.6.x accepted only FASTQ); single-end v2.x runs one thread fewer from `--cores 2`.

At Perl `-j 8` vs v2.x `--cores 8`: up to ~27 vs exactly 12 threads, yet **4.54× faster** wall and **5.93× less CPU** on the 84M-read Buckberry fixture (v2.1.0-beta.7).

Parallel efficiency at Buckberry scale (v2.1.0-beta.7): 100% (cores=1) → 72% (cores=8) → 34% (cores=16) → 22% (cores=24). Scaling is near-linear up to `--cores 8`; beyond that, gzip-output I/O on the storage layer typically becomes binding before workers run out of useful per-read work, so adding cores helps progressively less.

### uBAM input

uBAM input does not fit the FASTQ model. Each BAM record is converted into a FASTQ record before trimming, and that conversion runs on a pool of its own, sized by the same `--cores N`:

```
--cores N thread breakdown (uBAM input, single-end or paired interleaved):
  N worker threads (trim + compress, as for FASTQ)
  N conversion threads (BAM record -> FASTQ record, aux tags included)
  1 reader thread (BGZF decompression + record framing; pairs the mates
    of an interleaved file)
  1 reorder thread (hands converted batches on in input order)
  1 batcher thread
  1 main thread (writer)
                                                       = 2N+4 total
```

Paired uBAM input is always a single interleaved file (two BAM files, or a BAM paired with a FASTQ, are refused), and several single-end inputs are processed one after another, so only one conversion pool exists at a time: **2N+4 is the peak for any uBAM-input run**, whatever the number of input files. At `--cores 8` that is 20 threads rather than 12 for paired-end FASTQ. At `--cores 1` there is no pool; a paired interleaved uBAM uses 2 threads (one de-interleaves), a single-end one uses 1.

Budget for 2N+4 when a scheduler counts threads. A uBAM-input step that passes `--cores task.cpus` runs about two threads per allocated CPU. To fit 2N+4 threads into the allocation, pass `task.cpus` minus 4, halved and rounded down, with a floor of 1: `--cores 4` for 12 CPUs.

## Memory profile

Peak resident set size on the 84M-read paired-end Buckberry fixture (65 bp reads; Trim Galore v2.1.0-beta.7, measured via `/usr/bin/time -v`):

| `--cores` | Peak RSS | Notes |
|----------:|---------:|-------|
| 1 | 5.1 MB | Worker-pool bypassed; single-threaded path. |
| 2 | 60.1 MB | Infrastructure threads come online (+4 fixed cost on this paired-end run: 2 readers + 1 batcher + 1 writer). |
| 4 | 73.0 MB | |
| 8 | 91.6 MB | |

The c1 → c2 step is by far the largest (+55 MB) — that's the four infrastructure threads spinning up their I/O buffers. Past c2, each additional pair of workers adds ~7 MB on average; the bulk of which is the per-worker compression buffer. Memory growth is bounded and predictable, well-suited to cluster scheduling: on these 65 bp reads, even at `--cores 8`, the process stays under ~100 MB. That ceiling belongs to the read length rather than to the tool, as the long-read figures below show.

For context, mainstream multi-threaded FASTQ trimmers typically use a lot more RAM: Cutadapt 100–300 MB, fastp 100+ MB, BBDuk (JVM) 1–4 GB. On short reads Trim Galore v2 stays under 100 MB across all reasonable core counts: at `--cores 8`, a 1M-read 50-bp fixture sits at ~28 MB and an 84M-read 65 bp fixture at ~92 MB. Those are heap figures at the read lengths named, not a scheduler budget — a cgroup also charges the page cache for the FASTQ read and the `.fq.gz` written, so allocate from your own read length with headroom on top.

**v2.4.0 uses roughly twice this on the plain path.** Paired peak RSS on the fixture above is 98 MiB at `--cores 4` and 146 MiB at `--cores 8`, against 60 and 74 MiB in v2.3.0. Most of that is `mimalloc` replacing the platform allocator, which buys ~30% wall-clock at `--cores 8` in exchange for retaining more pages. Budget from the larger figure.

**Peak RSS scales with read length**, because the batch sizes are counts of records rather than of bytes, so a batch holds as many bytes as its reads happen to be. Measured in plain mode at `--cores 4` on 400 MB of input: ~75 MiB at 150 bp, ~245 MiB at 1 kb, ~800 MiB at 10 kb.

**At a fixed read length it also grows with input size, until the pipeline saturates.** The 10 kb figure above is still input-limited: 400 MB holds only ~4.7 batches against roughly 20 slots of resident capacity. Feeding more of the same reads gives 1366 MiB at 764 MB of input, 2052 MiB at 1.2 GB, and a plateau near 2.3 GiB from about 3 GB upward — so ~2.3 GiB, not ~100 MB, is the honest ceiling for 10 kb reads. `--cores 1` is the exception at ~10 MiB, because the worker pool is bypassed and no batches exist. Budget from the read length you actually have; ONT and PacBio inputs need substantially more headroom than the short-read figures suggest.

## I/O and cache behaviour

The pipeline is comfortably under disk-bandwidth limits at every reasonable core count. At `--cores 8` on Buckberry, total throughput is ~33 MB/s in + ~33 MB/s out (~7% of a typical SSD ceiling, trivially within spinning-disk capability), with `BufReader` averaging ~33 KB per read syscall and `BufWriter` ~114 KB per write syscall. Neither saturates kernel I/O machinery; disk is not the bottleneck for any realistic deployment.

**L3 cache pressure shows up at high core counts.** Each worker's hot working set (deflate sliding window + hash chain + output batch buffer) is ~200 KB; aggregate through `--cores 16` fits comfortably within typical 16-32 MB L3, but `--cores 32` starts to press at ~13 MB combined. This is one of the mechanisms behind the diminishing returns past `--cores 8`, alongside the gzip-output I/O bottleneck and the single-threaded reader/main-collector serialisation.

## Beyond speed

- **Zero external dependencies:** No Python, no Cutadapt, no pigz. Single static binary.
- **Simpler deployment:** `cargo install` or download a binary. No conda environment needed.
- **Single-pass paired-end:** Both reads processed together, with guaranteed synchronization, no temp files.
- **Lower memory:** 5 MB single-threaded, ~10 MB per additional worker. No Python interpreter, no subprocess pipes.
- **CPU-efficient:** Uses 5.9× to 13.5× less CPU time than Trim Galore (nf-core default to single-thread, on the 84M-read Buckberry fixture). Meaningful on shared HPC clusters where CPU-hours = money.
- **Reproducible:** Pure Rust with deterministic behaviour across platforms.
- **New features:** Poly-G trimming (auto-detected for 2-colour instruments like NovaSeq/NextSeq) and poly-A trimming, both built in without external tools.

## What this means for nf-core / Nextflow

To keep the thread count within a process's CPU allocation, subtract the fixed threads: `--cores task.cpus - 4` for paired-end input (`task.cpus - 5` with `--passthrough`) and `--cores task.cpus - 3` for single-end, with a floor of 1. The nf-core `trimgalore` module does this for paired-end and single-end input, and also caps `--cores` at 8, which is the module's choice rather than a Trim Galore limit. A 12-CPU paired-end process then runs `--cores 8` on 12 threads.

FastQC's budget is N+4 for single-end and paired-end input alike, so a single-end process can run one thread over its allocation while FastQC runs. uBAM input runs 2N+4 threads; pass `(task.cpus - 4).intdiv(2)`, at least 1, for it (see [uBAM input](#ubam-input)).

## Reproducibility

`--cores N` produces byte-identical decompressed output for any N (verified via md5 across the benchmark range). The worker-pool emits independently-compressed gzip blocks in deterministic order, so the gzipped bytes themselves vary by core count, but decompressing them yields the same FASTQ content every time.
