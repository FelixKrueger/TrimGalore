# Trim Galore Changelog

### Unreleased

- `--help` and the threading docs now say single-end FASTQ input runs N+3 threads (paired-end N+4), and the docs advise passing `--cores` as the allocation minus 3 or 4 ([#596](https://github.com/FelixKrueger/TrimGalore/pull/596)).
- `--help` now says `--poly_g` trims 3' poly-G tails on Read 1, Read 2 and single-end reads ([#598](https://github.com/FelixKrueger/TrimGalore/pull/598)).
- `N` in `-a`/`-a2` adapter sequences matches any base again, as in v0.6.x ([#608](https://github.com/FelixKrueger/TrimGalore/pull/608)).

### Version 2.7.0 (Release on 29 November 2026)

#### Changes

- **The bundled FastQC uses the trimming thread budget and analyses both mates at once**
  ([#588](https://github.com/FelixKrueger/TrimGalore/pull/588)). FastQC gets N+4 threads at
  `--cores N` and, from `--cores 4`, analyses the two files of a pair together, which cut Trim
  Galore's wall time by 30% on methylseq's paired-end test data at `--cores 8` with identical reports.

- **The default `--compression` level is now 2**
  ([#587](https://github.com/FelixKrueger/TrimGalore/pull/587)). Gzipped FASTQ output is about 30%
  smaller for up to ~15% more CPU and its checksums change; `--compression 1` restores the old
  default.

- **JSON trimming reports record the executable as `trim_galore`**
  ([#578](https://github.com/FelixKrueger/TrimGalore/issues/578)). Their checksums no longer depend
  on the path the binary was invoked by.

- **`--help` names the files `--basename` produces**
  ([#582](https://github.com/FelixKrueger/TrimGalore/issues/582)), including the paired-end
  `_val_1`/`_val_2` suffix.

### Version 2.6.0 (Release on 19 November 2026)

#### Changes

- **New `--fastqc_raw` runs the bundled FastQC on the input files, before trimming**
  ([#576](https://github.com/FelixKrueger/TrimGalore/pull/576)). Reports are written as
  `*_raw_fastqc.html`/`.zip` and carry the `_raw` marker inside the report itself, so MultiQC reads
  them as separate samples from the trimmed set without any configuration.

- **`rustix` moves to 1.1.6, clearing RUSTSEC-2026-0486**
  ([#575](https://github.com/FelixKrueger/TrimGalore/pull/575)). A transitive dependency; no
  behaviour change.

### Version 2.5.0 (Release on 13 November 2026)

#### Changes

- **A write error on the parallel uBAM output path is now reported instead of aborting the process**
  ([#542](https://github.com/FelixKrueger/TrimGalore/issues/542)). The trim workers now compress
  their own batches, taking a `--cores 8` single-end run from 29 threads to 20 at a cost of about
  15% wall-clock at `--cores 4`.

- **Breaking: `--basename` is now refused by the modes whose output naming ignores it**
  ([#558](https://github.com/FelixKrueger/TrimGalore/pull/558)). `--hardtrim5`, `--hardtrim3`,
  `--clock`, `--implicon` and paired interleaved uBAM input name their output after the input file
  and accepted the flag silently; `--clump_only`, whose namer honours it, still takes it.

- **Breaking: the library's `ParallelBamSink` API changed**
  ([#542](https://github.com/FelixKrueger/TrimGalore/issues/542)). `create` no longer takes a
  `workers` argument and `write_encoded` is now `write_compressed`; the binary is unaffected.

- **`--cores` now applies to uBAM input and output**
  ([#529](https://github.com/FelixKrueger/TrimGalore/pull/529)). Both directions ran single-threaded
  whatever the flag said; decoding, aux-tag extraction and BGZF compression now run on the worker
  pool, at 4-5.4x wall-clock for 11-20% more CPU, with the output records in input order. uBAM
  input converts its records on a pool of its own, so it runs 2N+4 threads at `--cores N` rather
  than FASTQ input's N+4 ([#568](https://github.com/FelixKrueger/TrimGalore/issues/568)).

- **A duplicate barcode in a `--demux` sample sheet is now refused**
  ([#553](https://github.com/FelixKrueger/TrimGalore/pull/553)). The second entry replaced the
  first's writer, so the first sample's reads were written into the second and its own file was left
  empty.

- **A `--demux` sample name that is empty or contains a path separator is now refused**
  ([#554](https://github.com/FelixKrueger/TrimGalore/pull/554)). The name is joined into the output
  path, so `x/../../escaped` wrote outside the output directory.

- **A paired uBAM whose mates have different read names is now refused**
  ([#547](https://github.com/FelixKrueger/TrimGalore/pull/547)). The de-interleaver paired whatever
  sat at the head of each queue, so a single orphan read shifted every pair after it and trimming ran
  on reads from different fragments.

- **FASTQ input must now be one 4-line record per read**
  ([#564](https://github.com/FelixKrueger/TrimGalore/pull/564)). Wrapped (multi-line) FASTQ was cut
  on a four-line stride into records whose header was a sequence line, and a non-ASCII sequence split
  a character when clipped by byte offset; both are refused, which rejects input that previously ran.

- **`-e` and `--max_n` now reject NaN, infinity and negative values**
  ([#556](https://github.com/FelixKrueger/TrimGalore/pull/556)). `--max_n` was unvalidated, and
  `-e`'s range test was a pair of comparisons that NaN fails on both sides.

- **`SEQ = *` uBAM records and `UInt32` aux tags are now accepted**
  ([#548](https://github.com/FelixKrueger/TrimGalore/pull/548)). Both are valid input the reader
  refused, the latter despite the write side emitting it.

- **`--demux` compresses each per-barcode output on a single thread**
  ([#555](https://github.com/FelixKrueger/TrimGalore/pull/555)). Every writer carried its own
  compressor pool sized by `--cores`, so peak memory grew with barcodes × cores; the decompressed
  output is unchanged.

- **The adapter alignment and the 5' clip no longer allocate per read**
  ([#566](https://github.com/FelixKrueger/TrimGalore/pull/566)). One flat matrix buffer and an
  in-place clip cut about 10% off single-core wall-clock on 150 bp reads, with byte-identical output.

#### Bug fixes

- **A reader thread that dies is no longer read as end of input**
  ([#565](https://github.com/FelixKrueger/TrimGalore/pull/565)). The run finished successfully on a
  truncated file and published the output, because nothing had reported a failure.

- **A non-UTF-8 file name no longer aborts the run**
  ([#557](https://github.com/FelixKrueger/TrimGalore/pull/557)). `std::env::args` panics on one, so
  the process died before any of its own diagnostics could name the file.

- **The `--clock` summary line described the opposite of the figure it reported**
  ([#559](https://github.com/FelixKrueger/TrimGalore/pull/559)). The count is of pairs lacking `CAGT`
  in R1 or R2 and the label now says so; Perl v0.6.11 carried the same inverted wording.

- **`--demux` summary rows with equal counts are now ordered by barcode**
  ([#560](https://github.com/FelixKrueger/TrimGalore/pull/560)). They followed hash iteration order,
  so two runs over the same input could write different summary files.

- **The adapter table's `expect` and `max.err` are capped at the adapter length**
  ([#562](https://github.com/FelixKrueger/TrimGalore/pull/562)). Both were computed from the removal
  length, which can exceed the adapter, where Cutadapt's level off.

- **Each paired-end removal reason is reported under its own label**
  ([#561](https://github.com/FelixKrueger/TrimGalore/pull/561)). The length-cutoff line counted every
  removed pair whatever the reason and `--max_length` removals had no line at all; the JSON gains
  `pairs_removed_too_short` beside the other sub-reasons, and `pairs_removed` remains the total.

- **`Unpaired read N kept` is no longer reported for reads that were never written**
  ([#544](https://github.com/FelixKrueger/TrimGalore/issues/544)). At `--cores >= 2` the parallel
  path counted rescuable mates whether or not `--retain_unpaired` had opened a rescue file, so a
  paired run without it printed a count beside no output file and carried the same figure in
  `r1_unpaired` / `r2_unpaired` in the JSON; the counters now track the records actually written, as
  the serial path and Perl v0.6.x already did.

- **`Total written (filtered)` no longer varies with `--cores`**
  ([#541](https://github.com/FelixKrueger/TrimGalore/issues/541)). The parallel path reported the
  post-clip length where the serial paths report the post-adapter length from #232, so the figure
  moved with the core count on any run that trims after the adapter stage — including every
  `--clumpify` run, which requires `--cores >= 2`.

### Version 2.4.0 (Release on 9 November 2026)

#### Changes

- **The bundled FastQC engine moves to Java FastQC 0.13.0, clearing 19 security advisories**
  ([#500](https://github.com/FelixKrueger/TrimGalore/issues/500)). `fastqc-rust` is now pinned to
  1.1.1, which drops `zstd` and `libz-sys` from the dependency graph and moves `zip` to 9.3.0.
  Reports gain `Mean Length` and `Median Length` and lose `Sequences flagged as poor quality`;
  MultiQC parses both shapes without warnings and every statistic it reports is unchanged.

- **`--fastqc_args --png` selects PNG charts; `--svg` is now a no-op**
  ([#500](https://github.com/FelixKrueger/TrimGalore/issues/500)). SVG is the default in FastQC
  0.13.0, so `--svg` is accepted and ignored rather than rejected. Both image sets are written to
  the `.zip` either way; the flag only picks which the HTML embeds.

- **`--phred64` is checked against the input before anything is written, when `--fastqc` is in play**
  ([#532](https://github.com/FelixKrueger/TrimGalore/issues/532)). A Phred+64 file cannot hold a
  quality character below ASCII 64, because Q0 is ASCII 64, so a mislabelled input is refused up
  front rather than part-processed. The check reads the input, where FastQC saw only the trimmed
  output, so it refuses some runs that previously completed — including ones whose low-quality
  tail was trimmed away before FastQC could object. The scan covers the first 10,000 reads; on
  FASTQ output, `--phred64` without `--fastqc` is unaffected.

- **`--phred64` is also checked against the input whenever the output is uBAM**
  ([#532](https://github.com/FelixKrueger/TrimGalore/issues/532)). On uBAM output the declared
  offset feeds the BAM `QUAL` arithmetic, so an input holding any quality character below ASCII 64
  is now refused before anything is written instead of being stored 31 points low with bases under
  Q31 floored to zero; see `docs/guide/quality.md` for what the check can and cannot settle.

- **`--phred64` is declared to the bundled FastQC engine, and mislabelled input is refused**
  ([#500](https://github.com/FelixKrueger/TrimGalore/issues/500)). FastQC 0.13.0 reads Phred+33
  unless told otherwise, where 0.12.1 inferred the encoding from the data, and Trim Galore writes
  FASTQ quality verbatim. A Phred+33 file mistakenly run with `--phred64` and `--fastqc` now fails
  at the FastQC step rather than producing a report; the startup NOTE naming the flag fires on
  every output path.

- **Poly-G is removed before poly-A, so a tail sitting behind a G-run is trimmed**
  ([#504](https://github.com/FelixKrueger/TrimGalore/issues/504)). The poly-A scan is anchored at the
  3' end, and a G-run in front of the tail blocked it; affected reads shift a few bases from the
  poly-G count to the poly-A count in the trimming report. See
  [the poly-X docs](https://trimgalore.com/modes/poly/#stage-order) for the order and its two edge
  cases.

- **The poly-A docs now state what `--poly_a` does and does not remove**
  ([#504](https://github.com/FelixKrueger/TrimGalore/issues/504)). An A-run with sequence behind it is
  left in place by design, because the genome carries genuine runs of ten or more A's; 3' counting
  assays that want the run and everything after it should pass `-a "A{20}"`, as Perl v0.6.x's
  `--polyA` did. Raised by @marenmsk in
  [#504](https://github.com/FelixKrueger/TrimGalore/issues/504).


- **The `--cores N` gzip teardown no longer leaks its compressor to avoid a panic**
  ([#434](https://github.com/FelixKrueger/TrimGalore/issues/434)). Reporting a failed teardown on the
  parallel path relied on a local `std::mem::forget`, which disarmed a double-teardown panic in
  `gzp` at the cost of leaking a `Sender` pair and a `JoinHandle` and parking the compressor threads.
  [gzp 2.0.3](https://github.com/sstadick/gzp/issues/68) fixes that upstream, so the workaround is
  gone and the error propagates normally; the minimum `gzp` is now 2.0.3, because on 2.0.2 the
  regression test panics rather than fails.

- **`--clumpify` keeps peak memory inside the budget it prints on short reads too**
  ([#457](https://github.com/FelixKrueger/TrimGalore/issues/457)). Part of the per-record cost is the
  allocator's, so the bin-pool coefficients now bound it at 25 bp rather than modelling it: bins are
  ~30% smaller at every budget, and `.fq.gz` output differs from earlier releases on identical input
  (same records, different gzip member boundaries — the third such change this cycle, after
  [#442](https://github.com/FelixKrueger/TrimGalore/issues/442) and
  [#446](https://github.com/FelixKrueger/TrimGalore/issues/446)). The minimum budget rises with it, so
  `--fastqc` above `--cores 23` now falls back to plain trimming at the default `--memory 1G`; see
  [the memory section](https://trimgalore.com/performance/clumpy/#memory) for the new floors and the
  `--memory` values that restore the old bin size.

- **The threading docs no longer imply plain-path memory is too small to budget for**
  ([nf-core/rnaseq#1903](https://github.com/nf-core/rnaseq/issues/1903)). The figures are heap, and a
  cgroup scheduler also charges page cache, so the page now says to allocate with headroom.

- **The threading docs name the memory fixture's read length**
  ([nf-core/rnaseq#1903](https://github.com/nf-core/rnaseq/issues/1903)). The 84M-read Buckberry pair
  is 65 bp, not the 150 bp the memory section claimed.

- **The threading docs record the plain-path memory arriving in the next release**
  ([#437](https://github.com/FelixKrueger/TrimGalore/issues/437)). Peak RSS moves from 74 to 146 MiB
  at `--cores 8`, mostly `mimalloc` trading memory for ~30% wall-clock.

- **`--gzip`'s deprecation notice no longer promises gzipped output for a plain-text input**
  ([#453](https://github.com/FelixKrueger/TrimGalore/issues/453)). Output compression follows
  the input, and the notice now says so on that path.

- **The documented memory ceiling now reflects long reads**
  ([#454](https://github.com/FelixKrueger/TrimGalore/issues/454)). `~100 MB` held only for
  short reads; the threading docs now give measured figures up to ~2.3 GiB at 10 kb.

- **`--clump_only` now prints its predicted peak memory, like `--clumpify` does**
  ([#456](https://github.com/FelixKrueger/TrimGalore/issues/456)). All four banners name the
  peak and the `--memory` budget it was sized against.

- **The clumping banners report the encoding they write, not the configured level**
  ([#453](https://github.com/FelixKrueger/TrimGalore/issues/453)). `--clumpify` on a plain input
  prints `(plain output)` plus a warning that the reordering gains nothing without a compressor,
  and `--clump_only --dont_gzip` no longer names a gzip level alongside the flag disabling it.

- **`--rename --output-format ubam` is now refused on the `--rrbs` directional paired path**
  ([#459](https://github.com/FelixKrueger/TrimGalore/issues/459)). That path auto-sets
  `--clip_R2 2`, so the annotation was being appended and then dropped without a word.

- **`--rename --output-format ubam` no longer refuses over a clip flag that applies to no read**
  ([#450](https://github.com/FelixKrueger/TrimGalore/issues/450)). A Read 2 clip flag on a single-end
  run is still warned about and ignored, but no longer blocks the run.

- **`--library <preset>` names a library prep instead of four clip flags**
  ([#440](https://github.com/FelixKrueger/TrimGalore/issues/440)). `emseq`, `accel` (aliases
  `swift`, `xgen`), `zymo`, `scbs` (alias `single_cell`) and `pbat` each expand into
  `--clip_R1` / `--clip_R2` / `--three_prime_clip_R1` / `--three_prime_clip_R2`, and nothing
  else: adapters stay auto-detected and `--length` is untouched. The values match
  nf-core/methylseq's presets of the same names, so a run driven through that pipeline and a
  run driven straight through Trim Galore trim identically.

  A preset is only a clip bundle, which is why `--rrbs`, `--clock` and `--implicon` stay
  separate flags, and why Tecan/NuGEN Ovation RRBS is absent (diversity trimming is a
  different algorithm, and it must run *without* `--rrbs`). For the same reason `--library` is
  refused with `--hardtrim5`, `--hardtrim3`, `--clock` and `--implicon`, which do not honour the
  clip flags — and a clip flag those modes cannot honour, or a Read 2 clip flag on a single-end
  run, now warns instead of passing silently, and neither the log nor the text report announces a
  Read 2 clip the run did not perform. An explicit clip flag wins over the preset value it displaces,
  and both numbers are named in the log; a preset that supplies `--clip_R2` suppresses the
  `--rrbs` directional auto-clip, exactly as an explicit `--clip_R2` already did. Both
  trimming reports record the preset name and the clipping it resolved to — all four values
  in JSON (`parameters.library`, `null` when no preset was used), and in the text report the
  values in force for the run, so a single-end report lists Read 1 only. Preset values can
  change in a future release (each change gets an entry here) without making an old report
  ambiguous. A run that passes no `--library` trims exactly as before and its text report is
  unchanged; the only difference anywhere is the new `"library": null` key in the JSON report.

- **`--clumpify` keeps peak memory inside the `--memory` budget it prints, on reads of ~50 bp
  and longer** ([#439](https://github.com/FelixKrueger/TrimGalore/issues/439)) — peak drops
  13–17% from holding fewer bins in flight and the sizing model is refitted against measured
  peak RSS (paired 10 M-read runs, 2–16 cores, macOS and Linux), so budgets above ~2 GiB and
  `--fastqc` runs now get smaller bins, and `.fq.gz` output differs from earlier releases on
  identical input (same records, different gzip member boundaries). The startup banner now
  names the budget alongside the prediction (`predicted peak ≈ 930 of 1024 MiB budget`) so the
  ~9% headroom is visible. Short reads are covered by
  [#457](https://github.com/FelixKrueger/TrimGalore/issues/457) below.

- **An output file is now published only if every byte it owes was written, including the
  gzip trailer** ([#434](https://github.com/FelixKrueger/TrimGalore/issues/434)). #428 made the
  final name appear only after the writer was closed; it did not make "closed" mean
  "complete". `FastqWriter` held a `Box<dyn Write + Send>`, through which neither
  `GzEncoder::try_finish` nor `gzp`'s `ParCompress::finish` is reachable, so each sink's
  trailer was written by its own `Drop` and the error discarded — an `ENOSPC` or `EIO` in the
  last few bytes of a serial-gzip run left a trailerless `.gz` at its final name and exited 0.
  The boxed writer is now an enum over the three concrete sinks, and `finish()` runs the
  concrete teardown and returns its error *before* the output is published. Two matching
  cases in `--cores N`: a single-end worker error now reaches the main thread through the
  result channel (it was printed and swallowed) instead of ending the run like a clean EOF,
  and both parallel paths join their workers before publishing, so a worker panic can no
  longer commit a short output on its way out.

  **Output bytes are unchanged, deliberately, on both gzip paths.** The old gzip teardown
  flushed the sink twice before writing its trailer — once in `FastqWriter::finish`, once
  again in that type's `Drop` — and each flush emits a deflate sync marker, so the marker
  count is part of the format v2.x has shipped whether or not it was meant to be.
  `Sink::finish` reproduces both (`PRE_434_GZ_SYNC_FLUSHES`), because tools downstream pin the
  *compressed* md5s of our outputs and would see a re-framing that our own tests, which
  compare through `gzip -dc`, cannot. That applies to the parallel compressor as well as the
  serial one: `--cores N` *trimming* never reaches the parallel sink — it writes each batch
  through a raw file handle — but `--hardtrim5`, `--hardtrim3`, the other specialty modes and
  `--demux` do. Verified byte-for-byte against v2.3.0 across single-end, `--paired`, `--rrbs`,
  `--polyA`, `--nextera`, `--compression 6`, `--cores 2`, `--cores 4`, `--hardtrim5` and
  `--hardtrim3` at one, two and four cores, and `--demux` at one and two.

- **A read name that uBAM output cannot encode is now named in the refusal, along with the SAM
  QNAME rule it breaks** ([#429](https://github.com/FelixKrueger/TrimGalore/issues/429)) — FASTQ
  output still accepts those names.

- **A run that is refused part-way through now writes no output file, and leaves a previous
  run's output at that path untouched**
  ([#428](https://github.com/FelixKrueger/TrimGalore/issues/428)) — see `docs/guide/outputs.md`
  for what a leftover `.partial` file means.

- **Breaking: `--fastqc` is now refused on the four specialty modes and on `--paired` with a
  single interleaved uBAM writing FASTQ, instead of being silently ignored**
  ([#421](https://github.com/FelixKrueger/TrimGalore/issues/421)); the same change makes
  `--fastqc_args` alone activate FastQC under `--clump_only`, where it previously did nothing.

- **A BAM read name containing whitespace, or whitespace other than a space inside a preserved
  aux-tag value, is now refused on every output format**
  ([#415](https://github.com/FelixKrueger/TrimGalore/issues/415)) — see the uBAM section of the
  docs for the samtools recipe that rewrites space-bearing names.

- **A paired run now writes every output to one directory**
  ([#398](https://github.com/FelixKrueger/TrimGalore/issues/398)). Without
  `--output_dir`, the validated FASTQs already went to Read 1's directory, but each
  trimming report went beside *its own* mate and `--passthrough`'s carrier output
  went beside the carrier input — so one pair could scatter across three
  directories. Reports and the carrier now follow the primaries into Read 1's
  directory. Filenames are unchanged: each report keeps its own input-derived name,
  so `*_trimming_report.txt` globs and MultiQC still match. This restores the
  one-directory-per-run behaviour of v0.6.11, which stripped the input's directory
  and wrote everything to `--output_dir` — though the anchor differs, since Perl's
  default was the working directory rather than Read 1's.

  **This refuses some invocations that previously ran.** Output names derive from
  the input filename alone, so two inputs sharing a filename now resolve to the same
  report path once co-located, and the run stops before writing anything. The layout
  this affects is reads split by mate rather than by sample —
  `--paired R1/s1.fq R2/s1.fq R1/s2.fq R2/s2.fq` — where the *whole* invocation is
  refused, not just the offending pair. Pass `--output_dir` to collect the outputs
  somewhere unambiguous; `--no_report_file` also clears it but discards the reports.
  The per-sample layout (`sampleA/reads_1.fq sampleA/reads_2.fq sampleB/…`) is
  unaffected, because each pair's Read 1 already sits in its own directory.

  One refusal disappears in the other direction: a single file used as the mate of
  two pairs whose Read 1s live in different directories no longer collides, because
  its two reports now resolve into those two directories. That run previously failed
  and now succeeds; nothing is overwritten.

  Also corrected: the output guide stated that without `--output_dir` files go to
  the current working directory, which was true only of the specialty modes.

- **Output-collision refusals now name the inputs you have to change**
  ([#397](https://github.com/FelixKrueger/TrimGalore/issues/397)). The pre-flight
  compared prospective output paths without recording which input each was named
  from, so a report collision printed the same path twice — `out/reads.fq_trimming_report.txt
  and out/reads.fq_trimming_report.txt would be written to the same file` — and then
  advised "rename one input" without being able to say which. Refusals now carry
  that provenance: two inputs racing for one path name both, aliased spellings show
  both paths *and* both sources, and an output that would clobber an input names the
  input its output was derived from. One case gains genuinely new advice: where a
  single file supplies two colliding candidates (a file passed as a mate of two
  different pairs, which validation permits), "rename one input" was impossible to
  follow, so that branch now says to list each input once. Which runs are accepted
  or refused is unchanged.


- **`--preserve-tags`' help no longer says "ignored" for a case that aborts**
  ([#407](https://github.com/FelixKrueger/TrimGalore/issues/407)). With all-FASTQ
  inputs it is a warning, but combined with `--output-format ubam` it is a hard
  error — the help said only "Ignored for FASTQ input", giving no reason to expect
  the run to stop. Also, `--hardtrim5/3`'s help now shows the output-suffix
  placeholder in backticks (`` `.<N>bp_5prime.fq(.gz)` ``), matching the
  convention the rest of the help text already uses.


- **`--clump_only`'s `--help` text no longer contradicts the shipped uBAM
  support** ([#400](https://github.com/FelixKrueger/TrimGalore/issues/400)). The
  block predated the uBAM arms and still listed `--output-format ubam` among the
  *rejected* flags while closing with "v1 is FASTQ in / FASTQ out only" — so the
  text actively deterred users from a feature that works. Most consequential: the
  output-filename sentence was FASTQ-only, and under `--output-format ubam` a
  paired run writes **one** interleaved `*_clumped.bam`, not two mate files, so
  anyone scripting against `_clumped_{1,2}.fq.gz` was misled. The whole block is
  now format-aware: per-format filenames, `--compression` and `--dont_gzip`
  marked FASTQ-output-only, `--preserve-tags` documented as requiring a uBAM
  input, and uBAM input documented as requiring `--output-format ubam`. The
  `--output-format ubam` value description also gained the two rejections it was
  missing (`--retain_unpaired`, `--dont_gzip`).

  The fidelity claim is now scoped honestly, which is the correction most worth
  reading: FASTQ in / FASTQ out is byte-identical, but **uBAM output is lossless
  per record body and not byte-identical** — the space-separated header
  description is dropped (so a standard Illumina `1:N:0:INDEX` field does not
  survive), bases are uppercased, IUPAC codes become `N`, and aux tags survive
  only when named in `--preserve-tags`. All four are long-standing writer
  behaviours; only the documentation changes here. No behaviour change.

- **The `--passthrough`-matches-R1/R2 message now says what it checks**
  ([#389](https://github.com/FelixKrueger/TrimGalore/issues/389)). The old text
  claimed the passthrough file "aliases an input file" unconditionally — false on
  a case-sensitive filesystem, where the two spellings can be two real files. The
  message is now subcase-specific: pointing at an input directly says the
  passthrough must be a third file (e.g. the index read); a case-variant match
  states the comparison is case-insensitive (APFS/NTFS safety) and suggests a
  rename. Which runs are accepted or rejected is unchanged.

- **A file given twice on one command line is now rejected**
  ([#383](https://github.com/FelixKrueger/TrimGalore/issues/383)).
  `trim_galore sample.fastq.gz sample.fastq.gz` previously trimmed the file
  twice and wrote the same output twice, exiting 0. It is now refused during
  argument validation, matching the duplicate-pair rejection `--paired` has
  always had. `--clock` and `--implicon` keep their own more specific
  "Read 1 and Read 2 appear to be the same file" message.

- **`--hardtrim5` and `--hardtrim3` together are now a usage error**
  ([#386](https://github.com/FelixKrueger/TrimGalore/issues/386)). Previously the
  pair was accepted and only the 5' trim ran — the 3' request was silently
  dropped (Perl v0.6.x behaved the same way). Run the two trims as separate
  invocations.

- **Two collision messages advised `--output-dir`, which is not a valid flag**
  (only `--output_dir` and `-o` are). Both now name `--output_dir`.

- **FASTQ extensions now match case-insensitively**
  ([#384](https://github.com/FelixKrueger/TrimGalore/issues/384)).
  `SAMPLE.FASTQ.GZ` previously kept an inner `.FASTQ` in its output stem while the
  report used the full filename, so the two disagreed about the sample name. The
  extension match (`.fastq`/`.fq`, `.gz`/`.bgz`/`.bgzf`) now folds ASCII case;
  the rest of the name keeps its case. Four visible consequences for
  uppercase-named input:

  - `SAMPLE.FASTQ.GZ` now produces `SAMPLE_trimmed.fq.gz` where it produced
    `SAMPLE.FASTQ_trimmed.fq`.
  - Output for `.GZ`-named input is now **gzip-compressed**, mirroring `.gz`.
    Perl v0.6.11's compression test was case-sensitive, so this knowingly departs
    from v0.6.11 for uppercase names — the alternative was output named like the
    gzipped convention but written plain.
  - Some multi-input runs that used to succeed are now refused: inputs whose
    extensions differ in spelling but whose stems now agree (`SAMPLE.FASTQ.GZ`
    alongside `sample.fq.gz`) collide on the output path and fail loudly before
    any file is written.
  - `--clump_only` reports for `.GZ`-named input now label the input `gzip` and
    include the `Compression ratio:` line; its output stem folds the same way.
  - The specialty modes (`--hardtrim5/3`, `--clock`, `--implicon`) rename and
    newly compress the same way — `SAMPLE_R1.FASTQ.GZ` under `--implicon` now
    yields `SAMPLE_8bp_UMI_R1.fastq.gz`, with the `_R1` de-duplication newly
    applying because the stem now ends in `_R1` (the same mechanism the `.bgz`
    fix documented in #381).

  This makes uppercase output internally consistent; it does not change the
  report filename, which keeps the full input name as before.

- **`--hardtrim5/3`, `--clock` and `--implicon` name output into the current
  working directory**, so on a collision the usual advice — use different source
  directories, or `--output_dir` — is false for them: neither changes the
  outcome. These four modes now get their own remediation instead, replacing the
  generic sentence rather than contradicting it a clause later.

- **One definition of "the same file".** `--paired`'s R1≠R2 check, its
  duplicate-pair check, the duplicate-input check and the `--passthrough` alias
  check all compared paths more weakly than the collision pre-flight did, so
  `trim_galore --paired ./a_R1.fq a_R1.fq` exited 0 and wrote two byte-identical
  files labelled as a validated R1/R2 pair. All four now normalise paths the same
  way as the pre-flight, so any two spellings of one file are caught. They do not
  all use the *same* key: the pre-flight compares output paths case-insensitively
  (`collision_key`), because outputs differing only in case alias each other on
  APFS/NTFS, while the three input-identity checks preserve case
  (`path_identity_key`), because on a case-sensitive filesystem `X` and `x` are
  two real files and folding them would reject valid input. `--passthrough` asks
  both questions and uses both keys.

- **Case-folded paths are treated as colliding**, which is what makes the
  APFS/NTFS guard work. On an opt-in case-sensitive volume two genuinely distinct
  inputs differing only in case are therefore refused. That trade — a loud error
  over a silent overwrite — is unchanged since v2.0; it is recorded here because
  it had never been stated.

- **`--clump_only` now supports uBAM in/out** — extending the mode with
  unaligned BAM support via `--output-format ubam` (input auto-detected
  by content). Aux-tag round-trip via `--preserve-tags TAG1,TAG2,…`
  (A/Z/i/f scalars; B/H tags rejected at BAM-read time, same as trim
  path). PE-uBAM output is ONE interleaved BAM per pair (mate-adjacent,
  matching samtools/Picard/fgbio). Multi-pair input under `--paired`
  supported (N=4, 6, … FASTQ inputs → one output per pair). Output
  BAM's `@PG` line records the invocation; input `@PG` chain preserved.
  `--fastqc` runs on BAM output (fastqc-rust reads BAM natively).
  Byte-identity preserved for record contents (id + seq + qual +
  preserved tags); cross-run byte-identity of the whole file uses
  `@PG`-ignoring comparison (identical to the trim uBAM path's CI
  treatment).
- **`--dont_gzip` + `--output-format ubam` now rejected at CLI
  validation** — closes a pre-existing gap on the trim uBAM path
  where the combination was silently accepted (BAM is always BGZF).
- **`--phred64` is now rejected with unaligned BAM input**
  ([#358](https://github.com/FelixKrueger/TrimGalore/issues/358)). BAM
  stores raw Phred scores by spec, so there is no ASCII encoding to
  declare, and the reader always yields Phred+33 internally. The flag was
  therefore never meaningful for BAM input — and was actively harmful:
  combined with quality trimming it subtracted 64 from Phred+33 data,
  collapsing every score by 31, which discarded effectively the whole
  library as low-quality.

  This removes invocations that previously worked — any BAM-input run in
  which quality trimming was inert, so the flag had nothing to act on:
  the `--clump_only` and `--hardtrim5/3` modes (which perform no quality
  arithmetic at all), and `-q 0` on the ordinary trim path:

  ```
  trim_galore --clump_only --phred64 <input.bam>
  trim_galore --hardtrim5 N --phred64 <input.bam>
  trim_galore --phred64 -q 0 <input.bam>
  ```

  Drop `--phred64` from those commands; their output is unchanged. A
  trimming run with `-q > 0` now produces the result it should have
  produced all along.

  The rejection is uniform across modes rather than mode-dependent,
  because a conditional rule would be one refactor away from being wrong
  — and, post-fix, an unguarded `--clump_only --phred64 <bam>` would
  reduce every quality score by 31 while reporting success, breaking that
  mode's documented lossless guarantee.
- **New `--clump_only` specialty mode** — lossless reorder-only mode
  requested in [#353](https://github.com/FelixKrueger/TrimGalore/issues/353).
  Reorders FASTQ records by canonical 16-mer minimizer for gzip-friendly
  compression, without any trimming, filtering, or adapter detection.
  Output records are byte-identical to input records (header, sequence,
  quality); only file-level order changes. Composes with `--compression`,
  `--memory`, `--cores`, `--paired`, `--fastqc`, `--dont_gzip`, and
  `--basename`. Trim/filter flags (`-a`, `--length`, `--rrbs`, `--polyA`,
  `--polyG`, `--rename`, `--discard_untrimmed`, other specialty modes,
  `--passthrough`, `--retain_unpaired`, `--output-format ubam`) are rejected
  at CLI validation. Produces `*_clumped.fq(.gz)` outputs and a short
  `*_clumping_report.txt` (deliberately distinct from `*_trimming_report.*`
  so downstream nf-core/MultiQC pipelines don't scan an empty-of-trim-stats
  file). Byte-identity + cross-run determinism are enforced by CI (record-
  multiset diff + md5 cross-run check). FASTQ in/out only in v1; uBAM
  in/out is a natural follow-up. Contract-scope note: the byte-identity
  claim covers the three semantic fields — the plus-line (line 3) is
  normalized to bare `+` on output, and CRLF line endings are normalized
  to LF, matching existing codebase-wide `FastqReader`/`FastqWriter`
  behaviour.
- **`trim_galore` with no arguments now prints the full help and exits 0**,
  instead of the terse `error: the following required arguments were not
  provided: <INPUT>...` usage error on stderr with a non-zero status. This
  matches the convention of most modern CLIs (help to stdout, success exit
  code). Explicit `--help` / `--version` are unchanged, and genuine usage
  errors (e.g. an unknown flag, or `--paired` with no input files) still fail
  loudly on stderr with a non-zero status.
- **Tidied the `--help` text**: removed developer-internal references (legacy
  Perl `v0.6.x` version notes and internal `PLAN.md`/`§` pointers) that had
  leaked into user-facing flag descriptions. No behaviour change.

#### Bug fixes

- **`--rename` was neutralised by `--output-format ubam` on FASTQ input, with no
  flag-specific diagnostic**
  ([#408](https://github.com/FelixKrueger/TrimGalore/issues/408)). `--rename`
  appends `:clip5:SEQ`/`:clip3:SEQ` to the end of the read ID. When a FASTQ header
  carries text after the first space the annotation lands inside that text — and
  BAM read names cannot contain whitespace, so the whole tail was discarded and
  the explicitly-requested annotation went with it. The combination is now refused
  when at least one input is FASTQ **and** a clipping flag is set, including on the
  `--hardtrim5`/`--hardtrim3` paths, which reach the same annotation code via
  `specialty.rs`. `--rename` on its own appends nothing, so that case is still
  accepted — a wrapper that passes the flag unconditionally alongside an optional
  `--clip_R1` keeps working in its no-clip configuration. **uBAM input is
  unaffected and keeps working**: BAM read names carry no description by spec, so
  there the annotation lands on the name itself and preserved aux tags round-trip
  intact. Whether a given header loses the annotation is a per-record property, so
  the refusal is deliberately coarser than the loss; deciding per record would mean
  failing part-way through a BAM. The header-description notice added for #406 did
  report the dropped text, but a user who passed `--rename` had no reason to
  connect a general note about header descriptions to their own annotation being
  gone. The output guide is corrected alongside: it described `--rename` as
  `--rename PREFIX` replacing the input filename stem in the output names, which is
  `--basename` — a flag with no dedicated section in the output guide, though it is
  documented on the clump-only and passthrough pages. `--basename`'s own limits are
  now stated too: reports keep input-derived names, and the specialty modes ignore
  it.

- **`--output-format ubam` no longer destroys an input named like a trimming
  report** ([#409](https://github.com/FelixKrueger/TrimGalore/issues/409)).
  `trim_galore --output-format ubam sample.fastq sample.fastq_trimming_report.txt`
  overwrote input 2 with input 1's trimming report and only then failed reading
  it — so the error ("not recognised as FASTQ") described damage the run had just
  caused, and gave the user no hint their file was gone. The single-end uBAM
  arm's collision pre-flight planned only the primary `.bam` outputs; the two
  trimming reports it also writes never entered the candidate list, so the
  output-vs-input check could not see them. The single-end FASTQ path was never
  affected — it routes secondaries through the same helper the pre-flight reads.
  Fifth instance of the family behind #383, #385, #388 and #391.

- **The uBAM path's IUPAC warning told users the wrong direction, and could
  suppress the right one** ([#406](https://github.com/FelixKrueger/TrimGalore/issues/406)).
  One message served two opposite code paths. On FASTQ→uBAM it announced "input
  uBAM … coerced to N for FASTQ output" — both halves false — and on uBAM→uBAM
  the read-side message named a FASTQ output that did not exist. Worse, a single
  process-wide guard meant a run with **mixed FASTQ and uBAM inputs** (legal, and
  the documented remedy for `--preserve-tags` with all-FASTQ input) printed
  whichever message came first and silently suppressed the other: with the FASTQ
  file first, the user was told the wrong direction *and* never told about the
  genuine uBAM coercion. Each direction now has its own text and its own guard,
  and the read-side wording is output-neutral ("coerced to N on read").

- **uBAM output silently dropped FASTQ header descriptions**
  ([#406](https://github.com/FelixKrueger/TrimGalore/issues/406)). BAM read names
  cannot contain whitespace, so everything after the first space is discarded —
  frequently the original instrument identifier or an Illumina `1:N:0:INDEX`
  field. This is required by the format and is not new; it was simply never
  disclosed. A one-time `NOTE:` now reports it and echoes the text that was
  dropped, so what is lost is visible rather than inferred. Nothing fires when
  there is nothing to drop (whitespace-free headers, or a bare trailing space).
  The uBAM section of the output guide and `--output-format`'s own help also
  stated or implied lossless round-tripping; both now name the three FASTQ→uBAM
  normalizations (description dropped, bases uppercased, IUPAC coerced).

- **`--clump_only --paired` no longer silently overwrites one mate's clumping
  report with the other's**
  ([#391](https://github.com/FelixKrueger/TrimGalore/issues/391)). Primaries
  carry `_clumped_1`/`_clumped_2`, but reports are named from the input
  filename alone, so `-o out A/reads.fq B/reads.fq` wrote ONE report at exit 0.
  Clumping-report paths now join the collision pre-flight on every clump arm
  (gated on `--no_report_file`, matching the writers), which also stops a
  clumping report from silently overwriting an *input* named like one — on the
  paired arm and the single-end/uBAM arms alike. The single-interleaved-BAM
  shape gets the same candidate line as defensive symmetry only; with one input
  its report can never alias it. As with #388, two inputs whose filenames differ
  only in case are now refused into a shared output directory even on a
  case-sensitive filesystem, where both reports could in fact coexist.

- **Whether input is gzipped is now decided by reading the file, not by its
  name.** This corrects two opposite failures:

  - `bgzip`-produced input named `.fq.bgz` (or anything else not ending in
    `.gz`) failed with `stream did not contain valid UTF-8`, because the
    compressed bytes were read as text.
  - A plain FASTQ misnamed `.fastq.gz` failed with `invalid gzip header`.
    It now reads successfully.

  Both came from the same cause: the format is detected from file *content*,
  but that verdict was discarded and re-derived from the *filename* by
  `FastqReader`. Detection is now a three-byte gzip-magic check inside
  `FastqReader` itself, so every caller gets it right by default, including
  `--paired` at `--cores 1`, `--passthrough` and `--clump_only`. New
  `open_with` / `open_threaded_with` / `sanity_check_with` constructors let
  callers that have already detected the format pass the verdict in and skip
  the re-check.

  BAM discrimination is unaffected: `detect_input_format` still owns the
  `BAM\1` payload check, and a `.bam` renamed `.fq.gz` is still read as BAM.

  One known limitation remains, left to a separate change: output compression
  still mirrors the input *filename*, so a `.bgz` input produces plain `.fq`
  output. Moving that decision would change behaviour for every run, including
  the misnamed-`.gz` file whose input handling changed above.

- **`.bgz` / `.bgzf` input no longer leaves an inner `.fastq` in the output
  filename** ([#381](https://github.com/FelixKrueger/TrimGalore/issues/381)).
  `sample.fastq.bgz` produced `sample.fastq_trimmed.fq` alongside
  `sample.fastq.bgz_trimming_report.txt`; the two disagreed about the sample
  name, and MultiQC takes that name from the report filename, so a trimmed
  file and its report could land under different samples. The output is now
  `sample_trimmed.fq`, matching what the same bytes under a `.fastq.gz` name
  have always produced.

  `io::strip_fastq_extensions` now removes a gzip-family suffix (`.gz`,
  `.bgz`, `.bgzf`) and then the FASTQ extension, instead of matching an
  enumerated list of combined suffixes. Names with no inner `.fastq`/`.fq`
  are unaffected where they carry a single extension (`sample.bgz` →
  `sample`). A multi-component name now loses one component more than before
  (`sample.txt.bgz` → `sample`, previously `sample.txt`), matching what
  `.gz` has always done. `.bam` inputs and unrelated extensions keep the
  stems they had.

  The specialty modes name their outputs from the same stem, so they shift
  too. `--implicon` on `sample_R1.fastq.bgz` now writes
  `sample_8bp_UMI_R1.fastq` where it wrote `sample_R1.fastq_8bp_UMI_R1.fastq`:
  its R1/R2 de-duplication only fires on a stem ending in `_R1`, which the
  old stem never did, so the doubled read tag disappears as well.
  `--hardtrim5`, `--hardtrim3` and `--clock` shift in the same direction.

  Output *filenames* only: no fixture in `test_files/` or in the
  `validation` matrix is named `.bgz`, so the Perl-0.6.11 byte-identity
  comparison is untouched.

- **Single-end trimming no longer discards one input's reads when two inputs
  share an output name** ([#383](https://github.com/FelixKrueger/TrimGalore/issues/383)).
  `trim_galore sample.fastq.gz sample.fq.gz` produced a single
  `sample_trimmed.fq.gz` and exited 0, having written the second input over the
  first. Two trimming reports were left behind, each stating that all its reads
  had been written, so the arithmetic on disk was wrong and nothing checked it.

  The output-collision pre-flight added for
  [#216](https://github.com/FelixKrueger/TrimGalore/issues/216) already refused
  this on `--paired`, `--clock`, `--implicon` and `--clump_only`. It was missing
  from four dispatch paths, all sharing one shape — a loop over the input list
  with no check in front of it: single-end trim (FASTQ and uBAM output) and
  `--hardtrim5`/`--hardtrim3` (FASTQ and uBAM output). All four now check, and
  every path routes through one shared implementation.

  `--hardtrim5`/`--hardtrim3` were the wider case, because they name output into
  the *current working directory* rather than beside the input: identical input
  basenames collided there even when the inputs came from different directories,
  so `--hardtrim5 30 */*.fastq.gz` over a per-sample layout kept only the last
  sample. Because `--output_dir` cannot resolve that collision, these two modes
  add their own remediation to the error rather than the generic advice.

  Two further defects in the check itself are fixed at the same time:

  - **The key was a raw path string**, so `./sample.fastq.gz` and
    `sample.fastq.gz` — or a list mixing absolute and relative paths, as
    `find`/`xargs` and pipeline staging produce — named one file under two keys
    and passed. The key is now lexically normalised — absolutised, then `..`
    folded against the component stack — so `./x`, `<cwd>/x` and `a/../x` all
    resolve to one key without touching the filesystem. A path reached through a
    **symlink** still aliases undetected; that is the one remaining case, and it
    costs the same silent read loss this entry describes.
  - **The check compared outputs only against other outputs**, never against the
    run's own inputs — and, once that was fixed, only *primary* outputs were
    compared. A trimming report, or a `--demux` per-barcode file, could still
    overwrite a named input while every primary output stayed distinct. Reports
    and `--demux` outputs are now in the checked set, and `--demux`'s barcode
    file is treated as an input that may not be written over. An output path can
    *be* an input:
    `trim_galore sample.fastq.gz sample_trimmed.fq.gz` (reachable by re-running
    over a directory holding an earlier run's output) destroyed the second
    input's reads and wrote a `sample_trimmed_trimmed.fq.gz` containing the
    first sample's — a wrong-sample file, which is harder to notice than a
    missing one. This affected `--paired` as well, and is now refused on every
    path with a message of its own.

  A rejected run still writes nothing, and the diagnostic keeps naming the paths
  as the user spelled them.

- **Paired-end trimming reports can no longer silently overwrite each other**
  ([#388](https://github.com/FelixKrueger/TrimGalore/issues/388)). Paired output
  names carry a positional discriminator (`_val_1`/`_val_2`) that report names do
  not, so two inputs with distinct trimmed outputs could still collide on their
  reports: `--paired -o out A/reads.fq B/reads.fq` exited 0 with one report pair
  for two inputs, and re-using a filename across pairs lost a report the same
  way. The report paths (text and JSON, for both sides of every pair) now join
  the collision pre-flight on the paired FASTQ and paired uBAM-output paths,
  skipped under `--no_report_file` to match the writers.

  Two behaviour changes follow. A pair whose R1 and R2 share a filename written
  to a common output directory is now refused on every filesystem — that run
  previously lost a report. And two genuinely distinct inputs whose filenames
  differ only in case are refused even on a case-sensitive filesystem, where
  both reports could in fact coexist: the same loud-error-over-silent-loss trade
  the pre-flight has made since #216, now extended to paired reports.

- **Piped and stream input is now rejected with an accurate message**
  ([#379](https://github.com/FelixKrueger/TrimGalore/issues/379)). Trim Galore
  reads each input more than once — format detection, the initial sanity check
  and adapter auto-detection each open it independently — so it requires a
  regular file. Streams previously failed as though the *data* were at fault:
  `<(zcat reads.fq.gz)` reported `doesn't seem to be in FastQ format`, a
  gzipped pipe reported `Failed to decompress first block`, and a named FIFO
  hung indefinitely with no message at all. All three now fail immediately,
  naming the real constraint and giving the remedy (`zcat reads.fq.gz >
  reads.fq` first).

  This is a diagnostic change, not a capability change — piped input did not
  work before and still does not. No input that previously succeeded is
  affected: restartability is a property every working run already had.

  Two cases are worth calling out. `--passthrough <stream>` was previously
  unguarded on every layer, so a FIFO there hung *after* the R1/R2 output
  files had been created, leaving partial output on disk; it is now rejected
  before any output file is written. And `trim_galore /dev/stdin` typed at an
  interactive terminal still waits for input rather than erroring — that is a
  terminal, not a pipe, and telling them apart needs `isatty`.

  Two smaller behaviour changes come with it. A `--demux` barcode file that is
  a pipe or FIFO is now rejected: it is only read once, so restartability does
  not apply, but a FIFO with no writer blocked with no message *after* trimming
  and reporting had finished. And `--passthrough <uBAM>` is now rejected up
  front rather than failing mid-run with `stream did not contain valid UTF-8`
  — the existing uBAM rejection only inspected the R1/R2 inputs, never the
  passthrough file.

- **Documentation site: `$` in prose is no longer eaten as maths.** The docs
  pipeline enables `remark-math`, which by default treats single dollars as
  inline-maths delimiters. Prices in the changelog and benchmark pages were
  being consumed: `~$7 vs ~$41 per 1000-sample cohort at AWS $0.05/vCPU-hour`
  rendered with two `$` deleted and `7vs` italicised, and a whole sentence on
  the benchmarks page rendered in red as a KaTeX parse error. Single-dollar
  inline maths is now disabled; `$$` display maths is unaffected.

- **Documentation site: the multi-threading benchmark image now loads.** The
  v0.6.0 entry pointed at `docs/Images/pigz_bench.png`, a path that exists in
  neither the repository nor the built site, so the image was broken in both
  GitHub and web renderings. The asset now lives in `docs/public/images/` and
  is referenced by absolute URL so one tag serves both renderers.

- **`-a2`/`--adapter2` is no longer ignored unless `-a` is also given**
  ([#369](https://github.com/FelixKrueger/TrimGalore/issues/369), reported by
  @MathieuUm). Adapter resolution was an early-return chain in which only the
  explicit-`-a` branch read `-a2`. Every preset (`--illumina`, `--nextera`,
  `--stranded_illumina`, `--small_rna`, `--bgiseq`) and the **default
  auto-detection path** returned a hardcoded Read 2 adapter and silently
  discarded the flag. Read 2 then fell back to Read 1's adapter, so
  `--illumina -a2 SEQ` trimmed Read 2 with `AGATCGGAAGAGC` instead of `SEQ`.

  Restores the v0.6.11 contract: a user-supplied `-a2` always determines the
  Read 2 adapter, and presets or auto-detection supply a default only in its
  absence.

  **This affects every v2 release** (v2.1.0 through v2.3.0), not only v2.3.0, so
  downgrading within v2 is not a workaround. The reporter measured a ~20% drop
  in mapping rate and properly-paired alignments after moving from 0.6.11 —
  consistent with a pair-retention change, since trimming Read 2 correctly also
  alters which pairs survive the joint `--length` filter.

  **Trimmed output changes for affected invocations, on both reads.** Read 1's
  per-read trimming is untouched, but the joint pair-length filter retains a
  different set of pairs once Read 2 is trimmed correctly, so `_val_1.fq.gz`
  differs too. Invocations that already passed `-a` are unchanged, as are all
  invocations that do not pass `-a2`.

  Also in this fix:

  - `-a2` is now validated on every path, so a malformed value (invalid
    characters, an empty string, a missing `file:` FASTA) is **rejected** rather
    than silently discarded. Previously only the `-a` path checked it.
  - `-a2` given where it cannot apply — single-end input, or `--hardtrim5/3`,
    `--clock`, `--implicon`, which perform no adapter trimming — now warns
    instead of being silently dropped. A malformed `-a2` is *not* fatal in those
    modes: a value the run has already announced it will ignore should not fail
    the run.
  - Single-end runs no longer print an `Adapter 2 (Read 2):` line for an adapter
    they will not use. This also applies to single-end `--small_rna` and
    `--bgiseq` runs that pass no `-a2` at all, since those presets set a Read 2
    default regardless of pairing.
  - Displacing a preset's own Read 2 default (`--small_rna`, `--bgiseq`) prints
    a NOTE naming the default that was not used.
  - `--consider_already_trimmed` keeps precedence: when it suppresses adapter
    trimming, `-a2` is not applied either, so both reads stay untrimmed and the
    mode's "only quality trimming" statement remains true.
  - `A{N}` brace expansion, repeated `-a2`, and `-a2 file:adapters.fa` now work
    on every path; the documentation had described these as supported since v2,
    but they only ever worked alongside `-a`. Two documented examples in the
    adapter guide were consequently no-ops and are correct as written from this
    release.

  The Perl-parity CI matrix never passed `-a2`, which is why byte-identity
  checks did not catch this. A validation case covering `-a2` with a preset and
  with auto-detection is added, and was confirmed to fail against a pre-fix
  binary.

- **`--fastqc` now runs on `--output-format ubam` output** for both single-end
  and paired-end runs. The uBAM-output path previously silently skipped the
  bundled FastQC pass even when `--fastqc` (or `--fastqc_args`) was requested;
  the FASTQ-output path already honoured it. `fastqc-rust` reads BAM natively,
  so the report is generated directly from the trimmed `*_trimmed.bam` (SE) or
  the single interleaved `*_val.bam` (PE) — one FastQC report per output BAM,
  covering both mates in the PE case.
- **`--phred64` now writes correct quality scores to uBAM output**
  ([#358](https://github.com/FelixKrueger/TrimGalore/issues/358)). The BAM
  writer subtracted a hardcoded 33 regardless of the input encoding, so
  Phred+64 input was stored under-subtracted by 31 — a `'h'` (ASCII 104,
  Q40 under Phred+64) was written as raw 71 instead of 40. Because 71 is
  inside the SAM-legal 0–93 range, no consumer errored; quality was
  silently inflated. Affected every uBAM-output path: normal trimming,
  `--hardtrim5/3`, and `--clump_only`.

  `--fastqc` on uBAM output was **mislabelled rather than misplotted**: the
  inflated `QUAL` pushed every byte above ASCII 64, so FastQC's encoding
  heuristic guessed `Illumina 1.5` and subtracted 64, cancelling the
  writer's 31-point inflation. The plotted means were therefore coincidentally
  correct while the reported `Encoding` was wrong. Consumers that read BAM
  `QUAL` as raw Phred — samtools, aligners, Bismark — saw the inflated values
  directly, with no cancellation.

  **Archived output is recoverable**, though not in a single invocation
  (`--phred64` is now rejected for BAM input). Round-trip through
  `samtools fastq`, which reproduces the original Phred+64 ASCII verbatim,
  then re-run:

  ```bash
  samtools fastq -n affected.bam > recovered.fq
  trim_galore --phred64 --output-format ubam recovered.fq
  ```

  This yields output byte-identical to a correct first run, and needs no
  access to the original FASTQ.

  Also hardens the read side: converting BAM raw Phred to ASCII used
  unchecked `+`, which overflowed `u8` for any raw byte above 222 — the
  plausible instance being the `0xFF` missing-quality sentinel in a record
  that mixes real scores with sentinels, since the existing sentinel check
  only fires when *every* byte is `0xFF`. Such bytes are now mapped to
  `'!'` per byte, matching the all-`0xFF` path, and any other out-of-spec
  value is clamped to the SAM maximum of 93.
- **A `--paired` pair containing one FASTQ and one uBAM is now diagnosed
  correctly** ([#363](https://github.com/FelixKrueger/TrimGalore/issues/363)).
  The guard reported *"--paired with two BAM files is not supported"* for any
  pair containing at least one BAM, and offered the single-interleaved-file
  remediation. For a mixed pair both statements were false, and the advice was
  misdirection: the cause is usually a mis-typed filename or an intent to pass
  two FASTQ files, neither of which is fixed by interleaving. Mixed pairs now
  report which input is which format and are not offered that remediation; a
  genuine two-BAM pair keeps the message, now naming both files.

  The check also moved into input validation, ahead of dispatch. Three
  consequences on rejected runs, all improvements but all observable:

  - `--output_dir` is no longer created. This applies to every affected mode.
  - On the ordinary trimming path, adapter auto-detection no longer runs
    first. It previously scanned up to 1 M reads per input before the
    guaranteed rejection. The `--output-format ubam` and `--clump_only` paths
    already rejected before detection, or perform none at all.
  - **Multi-pair runs on the trimming and `--clump_only` FASTQ paths now fail
    before any pair is processed.** The check previously sat inside the
    per-pair loop there, so pairs preceding the offending one were fully
    trimmed and their `*_val_{1,2}.fq.gz` files and trimming reports written
    to disk. A pipeline that consumed whatever pairs succeeded before the
    failure now gets nothing. The `--output-format ubam` paths already
    validated every pair up-front.

  The two-BAM message now also names a command that combines the two files:
  `samtools merge -n -o interleaved.bam r1.bam r2.bam`, verified to produce a
  mate-adjacent file TrimGalore accepts. Previously the message said only that
  an interleaved file was expected, without saying how to make one. Note that
  `samtools collate` is not the tool for this — it takes a single input and
  treats its second argument as a temp-file prefix, so `collate -O r1.bam
  r2.bam` exits successfully having written only the first file's records.

  `--clump_only` on the FASTQ-output path keeps its own diagnosis (uBAM input
  requires `--output-format ubam`, because the FASTQ output path would drop
  aux tags): there the fix is a flag, not a re-shaped input. Behaviour is
  unchanged for `--hardtrim5/3`, which process each input independently and so
  are unaffected by a mixed pair, and for `--clock` / `--implicon`, which
  continue to report their own (separate) error on such input.

#### Infrastructure (contributor-facing)

- **New `docs-build` CI job.** Every pull request now builds the Astro docs site
  and asserts the build produced HTML pages and non-empty satori OG images.
  Previously `docs.yml` triggered only on `push` to `master`/`dev`, so a docs
  change — or a docs dependency bump — was first validated by the live deploy on
  the trunk. Found while merging a `satori` 0.28 → 0.29 bump whose eight green
  checks were all Rust.

  The OG-image assertion is the part worth having: a renderer failure can leave a
  zero-byte PNG while the build still exits 0, so build status alone is not
  evidence. The check uses a byte floor rather than a zero-size test, because
  `find -size -1k` rounds up to a block and misses a truncated file.

- **`justfile` docs recipes fixed.** `logos`, `docs` and `docs-dev` ran
  `cd Docs`; the directory is `docs/`. These worked on case-insensitive
  filesystems and failed on Linux, which defeated the recipes' purpose of giving
  contributors local CI parity.


### Version 2.3.0 (Release on 27 June 2026)

**The Formats Edition.** Both directions of unaligned BAM (uBAM) now ship: TrimGalore reads uBAM transparently (auto-detected by content, paired-interleaved supported via a bounded de-interleaver, BAM aux tags fold into FASTQ headers via `--preserve-tags`) and emits uBAM via `--output-format ubam` (SE → `*_trimmed.bam`, PE → ONE interleaved `*_val.bam` matching samtools/Picard/fgbio convention, aux tags round-trip A/Z/i/f scalars). Pairs with Bismark's uBAM input support ([Bismark#1026](https://github.com/FelixKrueger/Bismark/pull/1026) + [#1027](https://github.com/FelixKrueger/Bismark/pull/1027)) — the cross-tool TrimGalore-emits → Bismark-reads handshake is now first-class, and Bismark's test suite confirms byte-identity between TrimGalore's uBAM output and `samtools fastq` on real BS-seq data (SE + PE), so the transcoder is hermetically guarded at the byte level.

Also ships `--passthrough` for 10X Multiome cell-barcode carrier reads (paired-end + a third inline FASTQ kept in lockstep), and a corrected R2 poly-G trimming behaviour for 2-colour instruments (the artifact is sequencer-side and appears at the 3' end of both reads — was incorrectly trimming 5' poly-C on R2 before; reported by @K81ta in [#321](https://github.com/FelixKrueger/TrimGalore/issues/321)).

#### Fixes

- **`--poly_g` now correctly trims the 3' end of Read 2** (was trimming
  the 5' end as poly-C — wrong location for the 2-colour artifact).
  Reported by @K81ta in
  [#321](https://github.com/FelixKrueger/TrimGalore/issues/321).
  The 2-colour poly-G artifact is sequencer-induced (the instrument
  calls "no signal" as a high-quality G when it overruns the template),
  which happens at the 3' end of every read regardless of strand
  orientation — unlike poly-A, which is a template feature (mRNA tail
  on the forward strand) and presents at opposite ends of R1 vs R2 in
  the reverse-complement orientation. The original code copied the
  poly-A `revcomp = is_r2` pattern, addressing the wrong location on
  R2. Stat labels and reports also updated from "R2 poly-C" to "R2
  poly-G".

  Behaviour change: R2 records with 3' poly-G tails are now trimmed
  (previously untouched); R2 records that happened to start with a
  poly-C run on their 5' end are no longer trimmed by `--poly_g` (that
  was the bug). No effect on `--poly_a` / poly-T handling. No effect on
  R1 / single-end (only the R2 path changed). v0.6.x Perl byte-identity
  unaffected (`--poly_g` is a v2.x-only feature, no Perl baseline).

#### New input formats

- **uBAM (unaligned BAM) input support**
  ([#316](https://github.com/FelixKrueger/TrimGalore/issues/316)). Trim Galore
  now accepts unaligned BAM (uBAM) alongside FASTQ. Auto-detection is content-
  based — first byte for plain FASTQ, decompressed-payload `BAM\1` magic for
  uBAM (so `bgzip x.fq` BGZF-framed FASTQ is correctly classified as FASTQ,
  not BAM). Works at single-end (`trim_galore sample.bam`) and paired-end
  with a single interleaved BAM file (`trim_galore --paired interleaved.bam`);
  the paired-end de-interleaver streams the BAM through a bounded-buffer
  (per-side cap of 1024 records) and errors loudly with a `samtools collate`
  remediation pointer on grouped (non-mate-adjacent) input. All standard
  uBAM-emitting tools — samtools sort `-n` / collate, Picard `FastqToSam`,
  fgbio `FastqToBam` — produce mate-adjacent output and work transparently.

  Aligned BAM is rejected per-record (not only at the first record) so
  mixed-aligned inputs cannot silently produce wrong output. The
  implementation uses the pure-Rust `noodles` 0.88 umbrella crate
  (exact-pinned, BAM feature only — no async, no tokio) sharing the version
  already pulled transitively via `fastqc-rust 1.0.1`, so the release-binary
  size delta is zero. Output defaults to FASTQ; opt-in uBAM output is
  available via `--output-format ubam` (see below).

#### New output formats

- **uBAM (unaligned BAM) output via `--output-format ubam`**
  ([#315](https://github.com/FelixKrueger/TrimGalore/issues/315)).
  Single-threaded in v1; `--cores N` is silently ignored on this path
  (uBAM-in → uBAM-out is bottlenecked by single-threaded BGZF decompression
  anyway). Single-end output is `<stem>_trimmed.bam`; paired output is
  **ONE interleaved BAM** (`<stem>_val.bam`) with `FREAD1`/`FREAD2` flag
  bits per record, matching samtools/Picard/fgbio/CellRanger convention
  and TrimGalore's own paired-uBAM-input de-interleaver expectation.

  The input SAM header (`@HD`/`@PG`/`@CO`/`@RG`) is propagated as-is and
  a `trim_galore @PG VN:<version> CL:<command-line> PP:<prev-pg-id>` line
  is appended on every run — output is NOT byte-identical to input, but
  provenance is preserved by adding to history. For FASTQ input, a
  minimal `@HD VN:1.6` + trim_galore `@PG` header is synthesised.

  Aux tags from uBAM input round-trip through trimming when
  `--preserve-tags` is set: BamReader folds the tag-list into a textual
  `\tTAG:TYPE:VALUE` tail on the FastqRecord id; BamWriter parses it
  back into typed BAM aux fields. Only A (char), Z (string), i (i32),
  and f (f32) scalar types round-trip; B (array) and H (hex) types are
  rejected at the writer with an explicit error. BAM `i:` tags originally
  stored as int8/int16/int64 are re-emitted as int32 (lossless for all
  biologically meaningful tag values).

  Specialty modes `--hardtrim5/3` are supported with `--output-format ubam`
  (output: `<stem>.<N>bp_{5,3}prime.bam`). The following are rejected at
  the CLI layer in v1: `--clumpify`, `--passthrough`, `--clock`,
  `--implicon`, `--demux`, `--retain_unpaired` — each produces multiple
  output files or encodes metadata in FASTQ headers in ways that don't
  translate cleanly to BAM in v1.

#### New flags

- **`--preserve-tags TAG1,TAG2,…` — fold BAM aux tags into the FASTQ header**
  ([#316](https://github.com/FelixKrueger/TrimGalore/issues/316)). Tab-separated,
  samtools `-T`-compatible. Each tag must be a valid 2-character SAM tag name
  (`[A-Za-z][A-Za-z0-9]`); the reserved `ALL` keyword is rejected in v1.
  Tag order in the output header matches the user-specified order, NOT the
  BAM file's aux-field order. Missing per-record tags are silently skipped.
  Ignored for FASTQ input (emits a stderr warning).

- **`--passthrough <FILE>` — Multiome / scATAC cell-barcode carrier mode**
  ([#305](https://github.com/FelixKrueger/TrimGalore/pull/305)). Adds a third
  FASTQ input that is carried through unchanged but kept in lockstep with R1
  and R2 — any pair dropped by length / quality / N filters also drops the
  matching record from the passthrough output. Designed for 10X Multiome
  ATAC-seq workflows where the modified ATAC adapter is opaque to Cellranger
  Arc; users can now trim R1 / R2 against their own `-a` / `-a2` while the
  cell-barcode (I1 / I2 / R3) read stays aligned to the survivors in a
  single invocation. Per-record three-way header sync check across the three
  streams (handles both modern Illumina `@HEADER 1:N:0:CGATCG` and legacy
  `@read/1` `@read/2` `@read/3` styles), with a row-numbered hard-error on
  any mid-stream desync. Works at `--cores 1` (serial) and `--cores N`
  (parallel worker pool). Adds a `=== Passthrough file ===` block to the
  R2 trimming report and a `"passthrough"` object to the JSON report.
  Requires `--paired` + exactly one R1/R2 pair; incompatible in v1 with
  `--retain_unpaired`, `--clumpify`, and all specialty modes (`--clock`,
  `--implicon`, `--hardtrim5/3`, `--demux`). See
  [Multiome passthrough](https://www.trimgalore.com/modes/passthrough/) for
  the full guide.


### Version 2.2.0 (Release on 7 May 2026)

**The Clumpify Edition.** Opt-in read-reordering for tighter `.fq.gz` output via canonical 16-mer minimizer sort, with empirically-validated guidance on which data types benefit and which are hurt. Ships alongside a new `--compression` knob that decouples gzip level from reordering, and a new tool-wide `--memory` budget. Co-developed with Phil Ewels (PR [#282](https://github.com/FelixKrueger/TrimGalore/pull/282)) — see [Clumpy compression](https://www.trimgalore.com/performance/clumpy/) for the full benchmark table and use-case guidance, and [`docs/perf_data/clumpify-{buckberry,rrbs}-2026-05-07/`](https://github.com/FelixKrueger/TrimGalore/tree/master/docs/perf_data) for the WGBS-vs-RRBS contrast that motivated the per-data-type recommendations.

The headline rule of thumb (in `clumpy.md`'s When-to-use section): clumpify helps on **low-complexity** paired-end data where biology produces fragment-level clustering (ATAC, Ribo, RRBS, RNA-seq, WES, MiSeq amplicons — savings ~15–55%), and **hurts** on high-complexity coverage-diverse paired-end data (WGBS PE, scRNA-seq R2 — output grows because R2 follows R1's minimizer order and loses its natural flowcell-cluster locality). The split is driven by the same R2-disruption mechanism that affects 10x scRNA-seq.

#### New flags

- **`--clumpify` opt-in compression mode.** Boolean flag that reorders reads
  inside each gzip member of the trimmed output by canonical 16-mer
  minimizer so reads sharing similar sequence land adjacent on disk;
  gzip's 32 KB dictionary then finds long redundant runs and shrinks the
  `.fq.gz` by 15–55% depending on data type (see
  [Clumpy compression](https://www.trimgalore.com/performance/clumpy/) for
  the full benchmark table). No information loss — only the on-disk order
  of records changes; trimming reports are byte-identical.
- **`--compression <N>` (1–9, default 1).** New flag that controls the
  output gzip level independently of `--clumpify`. Use `--compression 6` or
  `--compression 9` for smaller files at higher CPU cost; combine with
  `--clumpify` for maximum compression. Replaces the earlier
  `--clumpy=<LEVEL>` optional-value form, which conflated reordering with
  level selection.
- **`--memory <SIZE>` global memory budget** (default `1G`). Currently used
  only by `--clumpify` for bin buffer sizing. The layout formula now
  targets predicted peak RSS ≤ `--memory` (bin pool + worker batches +
  static overhead all accounted), so the budget is honest rather than
  notional — measured peak matches predicted peak within 1% on
  31 M-record paired-end runs. A fixed 512 MiB is reserved up front for
  FastQC + allocator + runtime; the rest funds the bin pool and worker
  batches. Bigger budgets give bigger per-gzip-member sort runs and
  better compression. Diminishing returns are sharp — going from 1G to 8G
  adds only ~4 percentage points of saving on typical short-read data.
  If `--memory` is below the floor (~552 MiB at `--cores 6`), Trim Galore
  prints a loud warning and **falls back to plain mode** rather than
  refusing the job. Replaces the `--clumpy_memory` flag from earlier
  development branches.
- **`--high_compression` removed.** Subsumed by the new `--compression <N>`
  flag. Users who previously passed `--high_compression` for level-6
  archival output should switch to `--compression 6` (or
  `--clumpify --compression 6` to also benefit from reordering).
  `--high_compression` shipped in v2.1.0 GA — this is a real removal,
  not a pre-release shim. Existing pipelines that pass it will need to
  swap; the rewrite is a one-line CLI change.

#### Other changes

- **Integer-arithmetic `max_errors` in adapter alignment** ([#287](https://github.com/FelixKrueger/TrimGalore/pull/287), [#262 Item A](https://github.com/FelixKrueger/TrimGalore/issues/262)). Replaced four call sites of `(max_error_rate * len as f64).floor() as usize` in `find_3prime_adapter` and `myers_proves_no_match` with integer math, eliminating a per-read libm `floor()` call that pprof attributed at 0.21% leaf self-time on the Buckberry fixture. Byte-identical to the float form for any non-negative integer length; determinism is *better* (no f64 rounding-mode dependency). Win: ~0.2% wall — small but it's free, and the parity matrix confirms byte-identity across all 19 flag paths.
- **Memory & I/O reference data added to the [Threading model](https://www.trimgalore.com/performance/threading/) docs page** ([#287](https://github.com/FelixKrueger/TrimGalore/pull/287)). Memory profile section now contextualises TG v2's <100 MB peak vs Cutadapt 100–300 MB / fastp 100+ MB / BBDuk 1–4 GB, plus a new "I/O and cache behaviour" subsection covering disk-bandwidth-comfortable I/O and the L3-cache-pressure mechanism behind the `--cores ≥ 16` diminishing-returns plateau. Audit-trail data captured by [@an-altosian](https://github.com/an-altosian)'s [#263](https://github.com/FelixKrueger/TrimGalore/issues/263) and [#264](https://github.com/FelixKrueger/TrimGalore/issues/264) characterization reports.


### Version 2.1.0 (Release on 4 May 2026)

**First stable release of the Oxidized Edition** — a complete Rust rewrite
of the original Perl Trim Galore. Drop-in compatible with v0.6.x scripts
and pipelines (same CLI, same output filenames, same report format).
Single static binary, zero external runtime dependencies — no Python,
Perl, Cutadapt, Java, igzip, or pigz required.

#### Highlights

- **Built-in FastQC** via the bundled
  [`fastqc-rust`](https://crates.io/crates/fastqc-rust) library. Pass
  `--fastqc` and it just works (no external `fastqc` binary, no Java
  runtime).
- **Adapter auto-detection** for Illumina, Nextera, Small RNA, and
  BGI/DNBSEQ on the first 1M reads. Per-pair detection in paired-end
  mode (intentional improvement over Perl v0.6.x's once-per-run
  detection).
- **Multi-adapter support** via repeatable `-a`/`-a2` or
  `-a "file:adapters.fa"` to load adapter sets from FASTA. Optional
  multi-round trimming (`-n N`).
- **Poly-G trimming** for 2-colour instruments (NovaSeq, NextSeq,
  NovaSeq X), auto-detected from the data; opt-out with `--no_poly_g`.
- **Generic poly-A trimming** for mRNA-seq libraries (`--poly_a`).
- **Worker-pool parallelism** via `--cores N` — near-linear speedup up
  to ~8 cores on Buckberry-scale data; saturation point depends on
  per-thread compute vs gzip-output I/O bandwidth on your storage.
- **Reproducible builds** via `SOURCE_DATE_EPOCH`; release binaries are
  bit-identical when built twice with the same input. CI verifies this.
- **Byte-identity to Perl v0.6.11** asserted by the CI validation
  matrix across SE, PE, RRBS, hardtrim5, Clock, and demux flag paths.

#### Performance vs Trim Galore 0.6.11 + Cutadapt 5.2

Headline numbers from the
[Buckberry-scale benchmarks](https://www.trimgalore.com/performance/benchmarks/)
on 84M paired-end reads (Intel Xeon 6975P-C, Granite Rapids):

- **5.93× less CPU time at `--cores 8`** (the nf-core `process_high`
  default) — ~$7 vs ~$41 per 1000-sample cohort at AWS $0.05/vCPU-hour
- **13.49× less CPU time at single-thread**
- **4.54× faster wall time at `--cores 8`**: 57s vs 257s on the 84M
  paired-end fixture

#### Opt-in flags

- `--high_compression` — gzip output level 6 instead of the default
  level 1 (~75% smaller files, ~2× slower trimming). For archival
  workflows where trimmed reads are deliberately retained downstream;
  the dominant nf-core / Snakemake / CWL use case keeps trimmed FASTQs
  ephemeral and benefits from the faster default level 1.

#### Migration from v0.6.x

The CLI surface is unchanged from v0.6.x for the dominant workflows.
Most users will see no behavioural changes — the biggest visible change
is performance. A few minor differences (mostly improvements: brace
expansion `-a A{N}`, `-r1`/`-r2` short flags now parse cleanly,
multi-pair specialty modes) are documented in the
[v2 migration notes](https://www.trimgalore.com/reference/migration/).

#### Cumulative changes from the v2.1.0 beta arc

This GA release ships the cumulative changes from v2.1.0-beta.1 through
v2.1.0-beta.8. The Buckberry-scale performance audit (#248, co-authored
with [@an-altosian](https://github.com/an-altosian) — Dongze He, Altos
Labs) drove the headline performance wins:

- **beta.6**: gzip output level 6 → 1 (~−23% wall, ~−43% CPU at
  saturation; output bytes ~75% larger; decompressed bytes
  byte-identical)
- **beta.6**: single buffered write per FASTQ record (~−10% wall)
- **beta.7**: Myers' bit-parallel adapter alignment prefilter
  (~−13% wall, byte-identity-preserving by construction)
- **beta.8**: `--high_compression` opt-in flag for storage-bound users

See the per-beta release notes below for full per-step detail.


### Version 2.1.0-beta.8 (Release on 30 Apr 2026)

#### New feature

- **`--high_compression` opt-in flag.** Sets gzip output level to 6
  (smaller files, slower trimming) instead of the default level 1
  (faster trimming, ~75% larger output bytes). Useful when storage
  cost or transfer bandwidth matters more than runtime — archival
  workflows, shared object stores. Decompressed output is
  byte-identical regardless of level (gzip levels 1 and 6 are both
  lossless; only the framing differs). The flag flows through
  `TrimConfig`, the worker pool's per-batch `GzEncoder` callsites,
  the sequential output writer, every specialty mode
  (`--hardtrim5`/`--hardtrim3`/`--clock`/`--implicon`), and
  `--demux`. Counter-lever to the v2.1.0-beta.6 default of level 1.
  Trade quantified by the v2.1.0-beta.7 Buckberry benchmark: at
  saturation (cores=8) on the 84M-read fixture, lowering level 6 →
  level 1 saved ~−23% wall and ~−43% CPU; `--high_compression`
  reverses that trade for users who want the smaller files back.


### Version 2.1.0-beta.7 (Release on 29 Apr 2026)

#### Performance (since v2.1.0-beta.6) — third Buckberry-scale win (#248 #4)

- **Myers' bit-parallel adapter alignment prefilter.** Wraps an O(n)
  bit-vector approximate-matching pass (Hyyrö 2001 formulation) in
  front of the existing scalar DP in `find_3prime_adapter`. The
  prefilter is conservative by design — it short-circuits ONLY when
  it can rigorously prove that no adapter match exists, considering
  both the full-match (last DP row) and partial-match (last DP
  column) cases. False positives fall through to the unchanged
  scalar DP, keeping the byte-identity invariant intact by
  construction. Limited to adapters ≤ 64 bp (single u64 bit-vector;
  the project's adapters are all ≤ 32 bp). End-to-end byte-identity
  verified locally and by the CI validation matrix; Dongze's
  Buckberry-scale measurement (84M reads, 38% adapter rate, cores=8)
  was −13.6% wall on his prototype, so this lands the third and
  final perf win from the #248 audit. Co-authored with @an-altosian
  (Dongze He). (#258)

#### Documentation (since v2.1.0-beta.6)

- **Migration guide note on `-a 'A{N}'` poly-A divergence.** Closes
  #245 item B as intentional / not-pursued: brace expansion is
  byte-identical between Perl and Rust, but the alignment DP's
  tie-break behaviour on highly-repetitive adapter patterns differs
  between Cutadapt and our reimplementation. Both produce valid
  global-best alignments. The dedicated `--poly_a` flag is the
  right v2 path for poly-A trimming; the `-a 'A{N}'` form remains
  supported as a v0.6.x compat shim. (#257)
- **GHCR tag prefix correction.** Docker images carry the `v` prefix
  (`:v2.1.0-beta.6`), not bare semver — verified against
  `/v2/.../tags/list`. Docs install table fixed; the prior
  `:2.1.0-beta.6` example was 404. README Docker example switched
  from implicit `:latest` (which doesn't exist during prerelease) to
  `:beta`, with the full tag set documented inline. (#256)


### Version 2.1.0-beta.6 (Release on 29 Apr 2026)

#### Performance (since v2.1.0-beta.5) — Buckberry-scale audit (#248)

Profiled, prototyped, and benchmarked by @an-altosian against an
84M-read single-end Bisulfite-Seq fixture (Buckberry et al. 2023,
SRR24827373, 2.1 GiB gzipped, 38% adapter rate) using `hyperfine`
with 10 trials per condition. Two of the three confirmed wins from
that audit landed here; item #4 (Myers' bit-parallel adapter
alignment, ~13% additional reduction) is queued for a separate PR
from @an-altosian.

- **Output gzip compression level lowered 6 → 1.** Compression CPU
  was the dominant wall-time consumer on saturated workers
  (cores=8) — at level 6, gzip output dwarfed actual trimming work.
  Lowering to level 1 (fastest) measured −23.3% wall-clock
  (69.693 ± 0.200 s → 53.471 ± 2.135 s) and −43% user-CPU
  (593.9 s → 338.7 s) at Buckberry scale. Trade: output `.fq.gz`
  files are roughly 75% larger (273 KB → 479 KB on the local
  BS-seq_10K_R1 smoke). Decompressed content is byte-identical to
  the previous output — the CI validation matrix's `gzip -dc |
  md5sum` comparisons against Perl v0.6.11 still pass on every
  flag path. New `pub const OUTPUT_GZIP_LEVEL` in `src/fastq.rs`
  centralises the level so a future `--high-compression` opt-in
  flag is a one-line change for storage-conscious users. (#248 #1)
- **Single buffered write per FASTQ record.** Pre-format the
  4-line record into a `Vec<u8>`, then issue one `write_all`
  instead of four separate `writeln!` calls. Byte-identical output
  (md5 match verified end-to-end on BS-seq_10K_R1). At Buckberry
  scale this measured 9.8% wall-clock reduction
  (69.693 ± 0.200 s → 62.862 ± 0.352 s) by amortising the per-call
  Write-trait overhead. (#248 #2)

#### Bug fixes (since v2.1.0-beta.5) — Perl-parity regressions (contributor-reported)

- **`--basename foo --paired` now produces `foo_val_1.fq.gz` /
  `foo_val_2.fq.gz`, not `foo_R1_val_1.fq.gz` / `foo_R2_val_2.fq.gz`.**
  The `_R{1,2}` segment was interpolated between the basename and the
  `_val_{1,2}` suffix in `io::paired_end_output_names` and
  `io::unpaired_output_names`, breaking the documented Perl v0.6.5+
  filename contract — every nf-core / Snakemake pipeline globbing
  the documented `${basename}_val_*` path silently missed outputs
  under v2.1.0-beta.5. Trimmed read content was unaffected, only the
  filenames differed. Two regression tests added covering the
  basename branches of both functions. Reported by @an-altosian
  during the Phase-1C parity hunt. (#244)

- **Lowercase clip-flag spellings (`--clip_r1`, `--clip_r2`,
  `--three_prime_clip_r1`, `--three_prime_clip_r2`) are now accepted.**
  Perl `trim_galore` accepted both lowercase and uppercase spellings;
  the Rust port matched the uppercase canonical only and rejected the
  lowercase forms with a clap parse error (exit 2). Every Perl-era
  pipeline using the documented lowercase spelling broke under v2.x.
  Added lowercase aliases on all four flags. Reported and diagnosed by
  @an-altosian during a Phase-1B Perl-parity hunt. (#242)

- **Output gzip compression now mirrors input compression by default.**
  Plain `.fastq` input → plain `.fq` output; `.fastq.gz` → `.fq.gz`.
  Restores Perl v0.6.x behaviour. Rust v2.1.0-beta.5 always emitted
  gzipped output regardless of input, breaking pipelines that globbed
  `*.fq` (no `.gz`) for outputs from plain-text inputs. `--dont_gzip`
  still works as the explicit "always plain" override. The first input
  determines the mode for the whole run; mixing plain and gzipped
  inputs in one invocation isn't a supported configuration. Reported
  by @an-altosian via #245 (item A).

- **`--retain_unpaired` now routes both mates independently to their
  unpaired files when both mates fail the discard `--length` cutoff,
  if each is individually long enough for the per-side `--length_{1,2}`
  threshold.** Rust v2.1.0-beta.5 had an extra `!r{1,2}_short` clause in
  `filters::filter_paired_end` that gated unpaired rescue on the read
  itself passing the discard cutoff, which silently dropped reads when
  both mates failed `--length` together but were individually long
  enough. Matches Perl `master:trim_galore:2325-2343`. Slight caveat:
  Perl's behaviour diverges from its own user-guide wording ("rescue
  the surviving mate"); we match the implementation, not the docs, to
  preserve byte-identity for the documented byte-identity flag paths.
  Regression test added. Reported by @an-altosian via #245 (item C).

#### Behavioural notes (v2.x intentional widenings, since v2.1.0-beta.5)

- **`--clock` and `--implicon` now imply `--paired`** — passing either
  flag without `--paired` is no longer rejected. Both modes are
  inherently paired-end specialty modes; requiring users to pass
  `--paired` redundantly was noise. Pipelines using the explicit Perl
  form (`--clock --paired` / `--implicon --paired`) continue to work
  unchanged. Consistent with the multi-pair widening pattern documented
  for these specialty modes in beta.4. Surfaced by @an-altosian via
  #245 (item D).

#### Bug fixes (since v2.1.0-beta.5) — Perl-parity regressions (contributor-reported, continued)

- **`--max_n` fraction-mode now logs the Perl-style notice on entry**
  ("`--max_n will be interpreted as a fraction of the read length
  (0.5)`"). Investigating @an-altosian's #243 confirmed the dispatch
  and filter chain behave correctly: values in `(0.0, 1.0)` already
  build `MaxNFilter::Fraction` and `n_count/length > threshold`
  filtering matches Perl v0.6.8+ behaviour byte-for-byte. The
  reproducer-fixture's max-N fraction (3/153 ≈ 0.02) just doesn't
  exceed the 0.5 threshold, so neither implementation filters
  anything — *not* a bug. Adding the same warning Perl prints
  (`master:trim_galore:3328`) makes the selected mode visible at
  runtime so users don't have to derive it from output statistics.
  (#243)

#### Bug fixes (since v2.1.0-beta.5)

- **`-o/--output_dir DIR` no longer hangs when `DIR` doesn't exist.** The
  parallel paired-end path opened output files via raw `File::create`,
  which fails immediately on a missing parent — but by then reader and
  worker threads were already spawned, the `?` exit dropped the receiver
  channel, and the process deadlocked at near-zero CPU (workers stuck
  producing into a queue with no consumers). Reported via beta.5 user
  feedback (24h wall / 4s CPU on a SLURM cluster). Fix: hoist
  `create_dir_all` into `main()` immediately after CLI parse, covering
  every downstream code path (parallel, single-threaded, paired,
  single-end, every specialty mode) in one place. Restores Perl v0.6.x
  behaviour ("If an output directory which was specified with -o
  output_directory did not exist, it will be created for you", v0.6.0
  changelog).

#### Tests (since v2.1.0-beta.5) — coverage gaps closed (#246)

Five new unit tests landed across `report.rs`, `demux.rs`, `fastq.rs`,
and `adapter.rs`. Closes 5 of the 6 `§5.x` items from the test-coverage
audit. Total test count: 171 → 177. Items still open from #246:
parallel/serial stat-tracking parity (§5.2), comprehensive
`parallel.rs` coverage, optional upstreaming of @an-altosian's
proptest harness — tracked as separate followups.

- **§5.4 PE param-summary `removed-end:` regression guard**
  (`report.rs::tests`). Beta.3 fixed a stray `-end` suffix in the
  paired-end parameter-summary line (`...sequence pair gets
  removed-end: 20 bp` → `...removed: 20 bp`); MultiQC parsers grep
  for the literal `removed:` form. Test renders the PE header and
  asserts both `!contains("removed-end")` and the canonical phrase —
  any reintroduction of the typo class fails the assertion.

- **§5.5 Demux CRLF samplesheet handling** (`demux.rs::tests`).
  Windows-authored barcode sheets use `\r\n` line endings; without
  the `trim_end_matches('\r')` strip in `read_barcode_file`, the
  trailing `\r` would pollute the parsed barcode and fail the
  ACGTN-only validator with a confusing "barcode must contain only
  A, C, T, G, N" error. Test writes a CRLF samplesheet and asserts
  no stray `\r` survives on any parsed entry.

- **§5.6 Demux short-read NoCode routing** (`demux.rs::tests`).
  When a trimmed read is shorter than the barcode length,
  `demultiplex` (`src/demux.rs:178-187`) routes it to the NoCode
  bucket instead of slicing past the read end. End-to-end test:
  fixture with one 5 bp read, one non-matching 16 bp read, and one
  matching 16 bp read; asserts both NoCode-bound reads land in
  `*_NoCode.fq` (with cleared seq+qual for the too-short one) and
  the matching read lands in the per-sample bucket. Together with
  §5.5 closes the `demux.rs` zero-tests module gap.

- **§5.1 Multi-member gzip reader round-trip** (`fastq.rs::tests`).
  The parallel writer (`--cores N`) emits each worker's chunk as
  its own gzip member; the concatenated stream is a valid RFC 1952
  multi-member gzip file. Test crafts a 2-member buffer with
  `GzEncoder::finish` twice, concatenates, and asserts
  `FastqReader` (using `MultiGzDecoder`) yields records from BOTH
  members in order. Originally fixed in `9dcf519` (pre-beta.1) but
  never had a unit-level regression test.

- **§5.3 Adapter auto-detect `MAX_SCAN_READS` boundary**
  (`adapter.rs::tests`). The 1M-read scan cap was unverified at the
  unit level; generating a >1M-read fixture per test run is too
  slow. Refactored: extracted `autodetect_adapter_with_max_scan`
  (crate-private) so tests can exercise the same `increment-then-
  break` control flow at scale 7. Two paired tests: cap-bounded
  (input has 100 records, max_scan=7, asserts `reads_scanned == 7`
  and matches < 100) and cap-unbounded (input has 50 records,
  max_scan=1M, asserts full-file scan). Public `autodetect_adapter`
  API unchanged.

#### Tests (since v2.1.0-beta.5) — parallel/serial stats parity (#246 §5.2)

- **`parallel::run_single_end_parallel` and `trimmer::run_single_end`
  must yield field-identical `TrimStats` on the same input.** First
  unit test in `src/parallel.rs` (closes the zero-tests module gap
  noted in #246). Beta.0/1 had per-field stat drift between the two
  paths (commits 82d1e34, 3996fc5 fixed `total_bp_after_trim` /
  `rrbs_r2_clipped_5prime`); this test locks the invariant down at
  the unit level. `TrimStats` gained a `PartialEq` derive so a
  single `assert_eq!` covers every field — any future field added
  to the struct is automatically covered without test edits.
  Closes #246 §5.2.

#### Infrastructure (contributor-facing, since v2.1.0-beta.5) — CI hardening (#247)

The five remaining deferred items from the original CI audit landed
in this round (items 2, 3, 4, 7 — item 8 cargo-nextest deferred
pending a focused per-test-isolation audit since some existing tests
share `std::env::temp_dir().join(...)` paths):

- **#247 item 2 — macOS matrix on `rust-tests`.** Job now runs on
  both `ubuntu-latest` and `macos-latest` (Apple Silicon hosted
  runner). Catches Apple-Silicon-specific regressions before
  release-tag time. `fail-fast: false` so an OS-specific failure on
  one entry doesn't kill the other.
- **#247 item 3 — release-profile test step.** New `Run tests
  (release)` step alongside the existing debug-profile run. Catches
  LTO + `codegen-units=1` interactions that the default debug build
  doesn't see. Cheap because the next step (`cargo build --release`)
  was already populating the same target dir.
- **#247 item 4 — line/branch coverage reporting via
  `cargo-llvm-cov`.** New `coverage` job emits an LCOV file as a
  CI artifact (downloadable from the Actions run UI) plus a text
  summary in the job log. No third-party uploader integration —
  Codecov / Coveralls is a separate decision.
- **#247 item 7 — `justfile` for local CI parity.** New top-level
  `justfile` with targets `fmt`, `clippy`, `test`, `test-release`,
  `ci`, `reproduce`, `validate-paired-end`, `logos`, `docs`. Run
  `just` (or `just ci`) to execute the same portable checks CI
  runs on every push. Pairs cleanly with the contributor docs
  flow.



Three CI improvements landed from @an-altosian's audit (#247). Touches
only `.github/workflows/ci.yml`; no runtime change.

- **Validation outputs uploaded on failure.** When any md5 oracle
  step fails, the `/tmp/tg`, `/tmp/op*`, and `/tmp/*.log` paths that
  triggered the mismatch were previously lost when the runner cleaned
  up. New `if: failure()` step uploads them as a 7-day artifact under
  `validation-outputs-<run_id>-<attempt>`. Especially useful for
  reviewing perf PRs that intentionally change output bytes (e.g. a
  default gzip-level change) — the new artefacts can be diffed
  against the Perl baseline directly.
- **Perl Trim Galore source fetched from local `master` instead of
  `raw.githubusercontent`.** The Perl v0.6.x release line lives at
  `master:trim_galore` in this repo; replacing the curl with
  `git fetch --depth=1 origin master && git show
  origin/master:trim_galore` gives byte-identical content with zero
  external network dependency, eliminating a class of CI flake.
- **Cutadapt bioconda revision pinned (`cutadapt=5.2=*_0`).** The
  validation matrix uses Cutadapt's output as the Perl-side oracle,
  so an unannounced bioconda revision bump (5.2-1, etc.) could
  silently shift the md5 baseline. Pin to the first build of 5.2 so
  any rev bump becomes a visible CI failure rather than invisible
  drift.

#### Bug fixes (since v2.1.0-beta.5) — surfaced by the nf-core pre-GA validation review

- **RRBS samples: `Total written (filtered)` cutadapt-section line now matches
  Perl v0.6.x byte-for-byte.** Beta.4's `eedbc66` MultiQC-parity fix introduced
  `total_bp_after_trim` (incremented after the full per-read trimming pipeline)
  but didn't account for the `--rrbs` 2 bp 3' truncation. The reported value
  drifted from v0.6.x by `RRBS-trimmed-reads × 2 bp`. `TrimResult` now carries
  a `bp_after_cutadapt` field captured immediately after quality + adapter
  trimming and before RRBS / poly-A/G / N-trim / clipping, and that's what
  drives `total_bp_after_trim` in both single-end and paired-end pipelines.
  Trimmed FASTQ output is unchanged — this fix only affects the reported
  count. (#232)
- **`RUN STATISTICS` filter-removed lines are now always emitted, even when
  the count is 0.** The `if stats.too_short > 0` / `too_long` / `too_many_n`
  guards (and the PE counterpart `pairs_removed_n` line) caused MultiQC's
  canonical fallback parser to break on samples that pass 100% of reads
  through length / max-N filters — the parser greps for the exact line and
  treats absence as a parse failure. v0.6.x always emits the line. Now we do
  too, with zero-protected percentage display. (#233)

#### Documentation (since v2.1.0-beta.5)

- **Migration notes: trimming-report behaviour changes vs Perl v0.6.x.** The
  pre-GA review surfaced four intentional report-text changes that were not
  filed because they match the v2.x reference report attached to MultiQC #3529.
  Documented for users / parsers expecting the v0.6.x shape:
  - **RRBS quality-trim line shape** changed from `Sequences were truncated to
    a varying degree because of deteriorating qualities …: N (P%)` (counts
    *reads*, v0.6.x RRBS only) to the cutadapt-style `Quality-trimmed: N bp
    (P%)` (counts *bp*, v2.x both modes). Non-RRBS mode is unchanged in both
    implementations. v2.x is more consistent across modes, but a regex tuned
    to one shape won't match the other. (#234)
  - **Adapter family-name annotation** dropped — v2.x emits the bare
    sequence (e.g. `'AGATCGGAAGAGC'`) where v0.6.x emitted family names
    (Illumina TruSeq, Nextera, smallRNA). The family is still tracked
    internally but not rendered in the report.
  - **"Bases preceding removed adapters" histogram** omitted from the
    `=== Adapter N ===` block.
  - **Per-adapter "Minimum overlap" line** not repeated under each adapter
    block (the same datum is in the parameter summary at the top).
  - **Length-distribution `max.err` column** uses the modern Cutadapt formula
    `floor(L × error_rate)`. v0.6.x's display capped this at 1 in many
    positions. The `count` column is unchanged byte-for-byte.


### Version 2.1.0-beta.5 (Release on 27 Apr 2026)

#### Bug fixes (since v2.1.0-beta.4)
- **Bundled FastQC: percentage precision in `>>Overrepresented sequences`.**
  Bumps `fastqc-rust` dep from v1.0.0 to v1.0.1, which restores Java
  FastQC 0.12.1 byte-identity in that section. v1.0.0 rounded the
  percentage column to 2 decimals (`7.16`) instead of emitting Java's
  full `Double.toString()` precision (`7.160449112640348`). Detected
  during the `nf-core/rnaseq#1789` integration matrix on NF 25.04.3,
  where the older pinned MultiQC preserves the literal percentage
  string when aggregating into `fastqc_trimmed_overrepresented_sequences_plot.txt`,
  so the truncated value cascaded into a downstream MD5 mismatch. Fix
  filed and merged upstream as
  [ewels/FastQC-Rust#2](https://github.com/ewels/FastQC-Rust/pull/2).
  Detected sequences, counts, and source classification were always
  correct — this was a cosmetic formatting deviation, not a scientific
  one.


### Version 2.1.0-beta.4 (Release on 26 Apr 2026)

#### New features (since v2.1.0-beta.3)
- **Bundled FastQC.** `--fastqc` now uses the
  [fastqc-rust](https://crates.io/crates/fastqc-rust) library directly
  instead of shelling out to an external `fastqc` binary. Removes Java
  and the FastQC tarball as runtime dependencies — completes the
  "single static binary, zero external runtime deps" story for v2.x.
  Output files (`*_fastqc.html`, `*_fastqc.zip`) are FastQC 0.12.1-
  compatible (the same version we previously bundled in the Docker
  image), so MultiQC parsers and downstream pipelines see identical
  structure. The Docker image is correspondingly slimmer (no
  `default-jre-headless`, no `perl`, no FastQC tarball; saves
  approximately 350 MB at the runtime layer). (#226)
  - `--fastqc_args` continues to accept the common subset (`--nogroup`,
    `--expgroup`, `--quiet`, `--svg`, `--nano`, `--nofilter`,
    `--casava`, `-t`/`--threads`, `-o`/`--outdir`); other flags emit a
    warning and are ignored — forward-compat with future fastqc-rust
    additions.
  - `--help` text for `--fastqc` and `--fastqc_args` refreshed to
    describe the bundled integration and enumerate the translated flag
    set; `docs/SUMMARY.md` architecture-shift paragraph and parity
    table updated accordingly. (#227)

#### Bug fixes (since v2.1.0-beta.3)
- `--clock` and `--implicon` now accept multi-pair input (an even
  number of files as consecutive R1/R2 pairs), restoring v0.6.x
  semantics that the v2.x rewrite had narrowed to "exactly 2 input
  files". Same widening as the `--paired` fix in beta.2 — the two
  specialty run-and-exit modes had their own validation that wasn't
  updated at the time. Each pair gets a per-pair header
  (`=== Clock pair N of M ===` / `=== IMPLICON pair N of M ===`) and
  the same output-collision pre-flight (case-insensitive on full path)
  that `--paired` runs. (#224)

#### Infrastructure (contributor-facing)
- `rust-version` bumped from 1.85 → 1.88 (required by fastqc-rust).
- `.gitattributes` added so the GitHub repo language bar reflects the
  actual Rust content rather than HTML in `docs/`. (#225, contributed
  by @ewels)


### Version 2.1.0-beta.3 (Release on 24 Apr 2026)

#### New features (since v2.1.0-beta.2)
- **BGI/DNBSEQ added to adapter auto-detection.** Users running
  BGI/MGI/DNBSEQ data no longer need to pass `--bgiseq` explicitly; the
  32 bp BGI adapter is now probed alongside Illumina, Nextera, and
  smallRNA on the first 1 M reads. Stranded Illumina stays
  explicit-only (`--stranded_illumina`) because its sequence differs
  from Nextera by a single A-tail base and would produce constant
  ambiguous ties if probed. Tie-break semantics unchanged — the
  zero-count fallback is still Illumina.
- **Repeatable `-a` / `-a2` multi-adapter syntax.** `-a SEQ1 -a SEQ2`
  now works directly — no need for the v0.6.x embedded-string
  (`-a " SEQ -a SEQ"`) or FASTA file workaround. Embedded-string and
  `file:adapters.fa` forms still work and can be mixed with repeated
  flags in a single invocation (e.g. `-a " SEQ1 -a SEQ2" -a SEQ3`).
- **Perl-style `A{N}` single-base expansion** for `-a` / `-a2` — e.g.
  `-a A{10}` expands to `-a AAAAAAAAAA`, matching Perl v0.6.x syntax.
  Only applied to the single-adapter case (not to multi-adapter or
  FASTA entries), mirroring Perl behaviour.
- **Perl-era `-r1` / `-r2` / `-a2` short-flag forms are accepted.**
  Clap's single-character short-flag rule meant `-r1 40` previously
  parsed as `-r=1` with `40` becoming a stray positional (producing
  a confusing "odd count" error). A small pre-parse hook now
  transparently rewrites the exact tokens `-r1`, `-r2`, `-a2` (and
  their `=VALUE` variants) to the existing `--r1`, `--r2`, `--a2`
  long-alias forms so Perl-era scripts keep working.

#### Bug fixes (since v2.1.0-beta.2)
- `--trim-n` is now suppressed under `--rrbs`, restoring Perl v0.6.x
  byte-identical output for users who combine both flags. Perl's RRBS
  code path omitted `$trim_n` from its Cutadapt invocations; beta.2
  was applying N-trimming unconditionally, which narrowly violated the
  byte-identity guarantee for that specific flag combination.
- The paired-end parameter-summary line in the text trimming report
  previously emitted a stray `-end` suffix
  (`...before a sequence pair gets removed-end: 20 bp`). Now correctly
  emits `...before a sequence pair gets removed: 20 bp`. Single-end
  output (`...length single-end: 20 bp`) is unchanged.

#### Documentation
- **Flag-by-flag help-text polish (#221).** 25 docstring edits across
  `src/cli.rs`. Most notable: `--paired` no longer claims "exactly 2
  input files" (the multi-pair fix from beta.2 made this stale);
  `--rrbs` help now warns against Tecan Ovation kit incompatibility;
  `--small_rna` surfaces its length auto-lowering side-effect;
  `--bgiseq` notes it is also probed by auto-detection.
- **Positioning reframed from "byte-identical" to "faithful rewrite
  with useful additions" (#222).** The original framing no longer held
  given new capabilities (poly-G handling, generic poly-A trimmer,
  per-pair adapter detection, the above BGI auto-detect, etc.).
  Updated in README, SUMMARY, User Guide, CHANGELOG, and the
  `--help` preamble. Benchmarks' "byte-identical across core counts"
  claims (which are about `--cores` determinism, not Perl equivalence)
  are retained where accurate.
- **User guide refreshed (#223).** 534 → 325 lines. Dropped a ~220-line
  duplicate of `--help` that had been drifting out of sync on every
  polish cut; replaced with a curated "Flag reference" section on
  cross-flag interactions, RRBS-specific guidance (Tecan, MseI), and
  adapter-specification recap. Added IMPLICON coverage (missing from
  the original guide). Modernised the intro/framing, removed the
  floating Babraham logo (project now maintained solo outside
  Babraham), dropped the hand-maintained "Last update" line, and
  renamed the `Version 0.6.11` section heading to `Introduction`.
  Historical attribution preserved as a footer credit.

#### Infrastructure
- Test count grew from **106 → 147** across the beta.2→beta.3 window.
  New coverage: multi-pair validation branches, specialty modes
  (`--clock`, `--implicon` end-to-end), adapter brace expansion,
  four-probe auto-detection set, Perl-era flag rewriting,
  `--trim-n`/`--rrbs` interaction, `parse_adapter_specs` mixed-form
  path.


### Version 2.1.0-beta.2 (Release on 20 Apr 2026)

#### New features (since v2.1.0-beta.1)
- `--version` now prints build provenance on a second line: `<git-hash> — <target>
  — built <ISO-8601 UTC timestamp>`. The short form `-V` remains unchanged (one
  line, matches the original terse format). Useful for bug reports — users can
  paste `trim_galore --version` to pinpoint the exact build.
- Builds are now **reproducible**: setting `SOURCE_DATE_EPOCH` to a fixed Unix
  timestamp (Debian reproducible-builds spec) produces a bit-identical binary
  across runs. Unset, the build stamps the current wall-clock time as before.
  Malformed values hard-fail the build rather than silently falling back.

#### Infrastructure (contributor-facing, no runtime effect)
- New CI gates on every PR: `cargo fmt --check` + `cargo clippy -D warnings`
  (lint), a dedicated reproducibility job that builds the release binary twice
  under a fixed `SOURCE_DATE_EPOCH` and asserts bit-identity, and a weekly
  `rustsec/audit-check` for dependency advisories.
- Dependabot enabled for cargo + github-actions ecosystems (weekly, Monday,
  limit 5, routed to `@FelixKrueger`).

#### Bug fixes (since v2.1.0-beta.1)
- `--paired` now accepts any even number of input files and processes them as
  consecutive R1/R2 pairs, restoring v0.6.x Perl behaviour. Beta 1 rejected
  more than 2 files with "Paired-end mode requires exactly 2 input files".
  Common shell-glob invocations like `trim_galore --paired *fastq.gz` now
  work again. Adapter auto-detection and poly-G scanning run **per pair**
  (intentional deviation from Perl v0.6.x, which detected once on the first
  input file). This is safer for shell-glob invocations that mix library
  types or 2-colour/4-colour chemistries across samples, at negligible cost
  (header-only peek, dominated by FASTQ I/O). The paired-end loop is now
  symmetrical with the single-end loop, which has always detected per file.
- Paired-end validation catches when R1 and R2 are the exact same filename
  (byte-equal path comparison; does not follow symlinks or canonicalise —
  matches v0.6.x behaviour).
- Paired-end invocations pre-flight-check for output-path collisions across
  pairs and abort before writing rather than silently overwriting. Comparison
  is case-insensitive (ASCII) so filenames differing only in letter-case are
  caught on APFS/NTFS (macOS/Windows default) as well as ext4 (Linux). Fixes
  issue #216.
  - On opt-in case-sensitive APFS/ZFS volumes, filenames differing only in
    letter-case are legitimately distinct; the pre-flight will still reject
    them. Use distinct base names or `--basename` per sample to work around
    this.
  - On partial failure at pair K, pairs 1..K&#8722;1 retain their complete
    outputs on disk and pair K may have a partial output file; pairs
    K+1..N are not attempted. Inspect and re-run only the failing pair —
    matches v0.6.x Perl behaviour (no rollback across pairs).


### Version 2.1.0 (Beta, Release on 18 Apr 2026)

**Major release — Rust rewrite (Oxidized Edition).** Faithful Rust rewrite of Trim Galore, delivered as a single binary with zero external dependencies and designed as a drop-in replacement for v0.6.x workflows. Outputs match v0.6.x for the core feature set; new capabilities beyond the Perl version include poly-G auto-detection and trimming, a generic poly-A trimmer, per-pair adapter auto-detection, cleaner multi-adapter invocation, a JSON MultiQC-native report, and other extensions. Built from `src/main.rs` (Cargo crate at repo root); the historical Perl script will be preserved at `legacy/trim_galore` once v2.1.0 GA ships (retained in the `0.6.11` tag during the beta window).

**Note on v2.0.0:** v2.0.0 was a pre-release cut inadvertently published to crates.io on 13 Apr 2026. It will be yanked when v2.1.0 GA ships. Users should install v2.1.0 or later.

#### Features (since v2.0.0)
- Multi-adapter support for both R1 and R2 via repeated `-a`/`-a2` flags and `file:adapters.fa` (c36b7fe)
- `--discard-untrimmed` flag (b0db3db)
- Multi-file single-end input (b0db3db)
- JSON trimming report for MultiQC native parsing (efedb95)
- MultiQC-compatible Cutadapt section in text trimming reports (121b821)

#### Bug fixes (since v2.0.0)
- Parallel-path `total_bp_after_trim` and `r2_clipped_5prime` stats now tracked correctly (82d1e34, 3996fc5)
- Cutadapt-section report values match v0.6.x MultiQC-parsed values (eedbc66)
- `--fastqc_args` accepts hyphenated values like `--nogroup` (def0344)
- Multi-member gzip FASTQ files decode correctly (9dcf519)
- Adapter auto-detection scans exactly 1M reads (9129650)

### Version 0.6.11 (Release on 24 Feb 2026)

- Added option `--rename` to write clipped bases to the read ID. Works in all modes with options `--clip_(r1/r2)` and `--three_prime_clip_(r1/r2)`, as well as `--hardtrim5` and `--hardtrim3`. Requested in [this issue](https://github.com/FelixKrueger/TrimGalore/issues/166).

- Added option `--bgiseq` to trim BGISEQ/DNBSEQ/MGISEQ adapters instead of the default auto-detection. Uses `AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA` for Read 1 (BGI/MGI forward), and
 `AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG` for Read 2 (BGI/MGI reverse). Requested in [issue#196](https://github.com/FelixKrueger/TrimGalore/issues/196)

- Added option  `--demux <barcode_file>` to demultiplex files from a 3'-end barcode after trimming is completed. Requested in [#199](https://github.com/FelixKrueger/TrimGalore/issues/199)

- Added option `--cutadapt_args "<ARGS>"` to pass extra arguments to Cutadapt, enabling use of advanced Cutadapt options without modifying Trim Galore.

- Changed `--clock` Epigenetic Clock processing behaviour for the 5' end of Read 2.

- Fixed `--demux` handling of CR (carriage return) characters in barcode files; fixed barcode length issue with NoCode; added barcode description to demux summary output.

- Fixed RRBS-specific trimming being silently bypassed when `--nextseq` and `--rrbs` are used together ([#210](https://github.com/FelixKrueger/TrimGalore/issues/210)).

### Version 0.6.10 (Release on 02 Feb 2023)

- Fixed a missing default value of `gzip` as the default decompression path (see [here](https://github.com/FelixKrueger/TrimGalore/commit/a3c6a64ae71657f1a282e01134293e424177a7d5)).

### Version 0.6.9 (Release on 29 Jan 2023)

- Fixed a declaration bug for `maxn_fraction` which had crept in during merging of different branches (see [here](https://github.com/FelixKrueger/TrimGalore/commit/cf9a9d97b723d3829dd902f1229d9c9b7cff8ba0)).

### Version 0.6.8 (Release on 28 Jan 2023)

- Added new option `--stranded_illumina` to allow trimming of the adapter sequence `ACTGTCTCTTATA` (whick looks like the Nextera sequence but with an additional A from A-tailing). See also here: https://github.com/FelixKrueger/TrimGalore/issues/127.

- Trim Galore will now preferentially use `igzip` for decompression, if installed. [More info here](https://github.com/FelixKrueger/TrimGalore/pull/149)

- finally dropped the option `--trim1` entirely. It wasn't useful beyond Bowtie 1 paire-end mode, and hence people should cease using it

- the option `--max_n COUNT` now interprets value between 0 and 1 as fraction of the read length (see [here](https://github.com/FelixKrueger/TrimGalore/issues/137))

- enabled the option `--max_length` also for paired-end trimming (of small RNAs)


### Version 0.6.7 (Release on 23 Jul 2021)

- just to get a DOI via Zenodo

### Version 0.6.6 (Release on 04 Sep 2020)

- Changed the way in which we test for the version of Cutadapt, more here: https://github.com/FelixKrueger/TrimGalore/issues/85

- Allowed specifying of multiple adapters for special cases. Works either via the command line, e.g.: `-a  " AGCTCCCG -a TTTCATTATAT -a TTTATTCGGATTTAT"` or via a FastA file, like so: `-a "file:multiple_adapters.fa"`  More info here: https://github.com/FelixKrueger/TrimGalore/issues/86.

- Added new special trimming mode for UMIs for the IMPLICON method ([`--implicon`](https://github.com/FelixKrueger/TrimGalore/issues/90)). In this mode, an 8bp UMI (unique molecular identifier) sequence is transferred from the start of Read 2 to the readID of both reads to allow UMI-aware deduplication (e.g. with `deduplicate_bismark --barcode` or [UmiBam](https://github.com/FelixKrueger/Umi-Grinder). Following this, Trim Galore will exit.

### Version 0.6.5 (Release on 19 Nov 2019)

- Added checks for whitespace(s) within input filenames, or a potential output folder name (supplied with `-o`). `[FATAL ERROR]` messages will advise users to use `_` instead.

- In a `--paired --basename BASE` scenario, the output files will now be called `BASE_val_1.fq.gz BASE_val_2.fq.gz` as described in the documentation (we previously also added `_R1` and `_R2`). This had to be addressed twice (0f631e5f979281fd4f18faef39818399a068a4b3 and 9ad019635a8a7f1aebb56f309889a7841a0ae42e) as the first approach was generating the Read 1 twice.

- removed a superflous warning statement for directional RRBS mode


### Version 0.6.4 (Release on 01 Aug 2019)

- Changed the adapter auto-detection procedure so that inconclusive detection always defaults to `--illumina`, unless none of the top 2, equal contaminants was 'Illumina', in which case it now defaults to `--nextera`. A warning message about this is now printed to the screen as well as to the trimming report.

- In addition to that, added the option `--consider_already_trimmed INT`. If no specific adapter exceeds this limit during the adapter auto-detection, the file is considered 'already adapter-trimmed' and will not be adapter trimmed again. Quality trimming is carried out as usual (technically, the adapter sequence is set to `-a X`). This option was added so that pipelines that are being fed either already-trimmed or untrimmed data will do the right thing in both cases.

- Changed the trimming mode for paired-end `--rrbs` in conjunction with `--non_directional`: previously, Read 2 was only trimmed for `CGA` or `CAA` at the 5' end, but not trimmed for read-through contamination at the 3' end if no 5' contamination had been removed. This problem had been introduced in v0.4.3, but since non-directional RRBS is not very common it had not been spotted so far. 

- File names for single-end trimming are now changed correctly when both `--output_dir` and `--basename` were specified together (was working correctly for PE mode already) 

### Version 0.6.3 (Release on 27 06 2019)

- Also added the number of PolyA trimmed bases to the start of the read in the format `trimmed_bases:A:`

So an example trimmed read would look like this:
```
 @READ-ID:1:1102:22039:36996 1:N:0:CCTAATCC
GCCTAAGGAAACAAGTACACTCCACACATGCATAAAGGAAATCAAATGTTATTTTTAAGAAAATGGAAAATAAAAACTTTATAAACACCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA

@32:A:READ-ID:1:1102:22039:36996_1:N:0:CCTAATCC_PolyA:32
GCCTAAGGAAACAAGTACACTCCACACATGCATAAAGGAAATCAAATGTTATTTTTAAGAAAATGGAAAATAAAAACTTTATAAACACC

```


### Version 0.6.2 (Release on 08 05 2019)

- Changed the version checking mechanism so that Trim Galore even works in single-core mode if the version of Cutadapt was 7 years old...

- Fixed setting `-j $cores` for Cutadapt versions 2.X or above.


### Version 0.6.1 (Release on 20 Mar 2019)

* Added a check for very old versions Cutadapt, so that single-core trimming still works with Cutadapt versions prior to 1.15. 

- Fixed the way single-core trimming was dealt with in paired-end mode (which was introduced by the above 'fix')

- the option `--basename preferred_name` should now correctly work when specified in conjunction with `--output_dir`

### Version 0.6.0 (Release on 1 Mar 2019)

* Added option `--hardtrim3 INT,` which allows you to hard-clip sequences from their 5' end. This option processes one or more files (plain FastQ or gzip compressed files) and produces hard-trimmed FastQ files ending in .{INT}bp_3prime.fq(.gz). We found this quite useful in a number of scenarios where we wanted to remove biased residues from the start of sequences. Here is an example :

```
before:         CCTAAGGAAACAAGTACACTCCACACATGCATAAAGGAAATCAAATGTTATTTTTAAGAAAATGGAAAAT
--hardtrim3 20:                                                   TTTTTAAGAAAATGGAAAAT
```

* Added new option `--basename <PREFERRED_NAME>` to use `PREFERRED_NAME` as the basename for output files, instead of deriving the filenames from the input files. Single-end data would be called `PREFERRED_NAME_trimmed.fq(.gz)`, or `PREFERRED_NAME_val_1.fq(.gz)` and `PREFERRED_NAME_val_2.fq(.gz)` for paired-end data. `--basename` only works when 1 file (single-end) or 2 files (paired-end) are specified, but not for longer lists (see #43).

* Added option `--2colour/--nextseq INT` whereby INT selects the quality cutoff that is normally set with `-q`, only that qualities of G bases are ignored. `-q` and `--2colour/--nextseq INT` are mutually exclusive (see [#41](https://github.com/FelixKrueger/TrimGalore/issues/41))

* Added check to see if Read 1 and Read 2 files were given as the very same file.

* If an output directory which was specified with `-o output_directory` did not exist, it will be created for you.

* The option `--max_n INT` now also works in single-end RRBS mode.

* Added multi-threading support with the new option `-j/--cores INT`; many thanks to Frankie James for initiating this. Multi-threading support works effectively if Cutadapt is run with Python 3, and if parallel gzip (`pigz`) is installed:

<img title="Multi-threading benchmark" alt="Runtime versus core count for SE and PE trimming with Python 3 and pigz" style="float:right;margin:20px 20 20 600px" id="Multi-threading support" src="https://www.trimgalore.com/images/pigz_bench.png" >

For Cutadapt to work with multiple cores, it requires Python 3 as well as parallel gzip (pigz) installed on the system. The version of Python used is detected from the shebang line of the Cutadapt executable (either 'cutadapt', or a specified path). If Python 2 is detected, `--cores` is set to 1 and multi-core processing will be disabled. If `pigz` cannot be detected on your system, Trim Galore reverts to using `gzip` compression. Please note however, that `gzip` compression will slow down multi-core processes so much that it is hardly worthwhile, please see: [here](https://github.com/FelixKrueger/TrimGalore/issues/16#issuecomment-458557103) for more info).

Actual core usage: It should be mentioned that the actual number of cores used is a little convoluted. Assuming that Python 3 is used and `pigz` is installed, `--cores 2` would use:

- 2 cores to read the input (probably not at a high usage though)
- 2 cores to write to the output (at moderately high usage)
- 2 cores for Cutadapt itself
- 2 additional cores for Cutadapt (not sure what they are used for)
- 1 core for Trim Galore itself

So this can be up to 9 cores, even though most of them won't be used at 100% for most of the time. Paired-end processing uses twice as many cores for the validation (= writing out) step as Trim Galore reads and writes from and to two files at the same time, respectively.

`--cores 4` would then be: 4 (read) + 4 (write) + 4 (Cutadapt) + 2 (extra Cutadapt) +     1 (Trim Galore) = ~15 cores in total.

From the graph above it seems that `--cores 4` could be a sweet spot, anything above appear to have diminishing returns.


### 28-06-18: Version 0.5.0 

* Adapters can now be specified as single bases with a multiplier in squiggly brackets, e.g. -a "A{10}" to trim poly-A tails

* Added option `--hardtrim5 INT` to enable hard-clipping from the 5' end. This option processes one or more files (plain FastQ or gzip compressed files) and produce hard-trimmed FastQ files ending in `.{INT}bp.fq(.gz)`. 

* Added option `--clock` to trim reads in a specific way that is currently used for the Mouse Epigenetic Clock (see here: [Multi-tissue DNA methylation age predictor in mouse, Stubbs et al., Genome Biology, 2017 18:68](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-017-1203-5)). Following the trimming, Trim Galore exits.

In it's current implementation, the dual-UMI RRBS reads come in the following format:

```
Read 1  5' UUUUUUUU CAGTA FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF TACTG UUUUUUUU 3'
Read 2  3' UUUUUUUU GTCAT FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF ATGAC UUUUUUUU 5'
```

Where UUUUUUUU is a random 8-mer unique molecular identifier (UMI), CAGTA is a constant region,
and FFFFFFF... is the actual RRBS-Fragment to be sequenced. The UMIs for Read 1 (R1) and
Read 2 (R2), as well as the fixed sequences (F1 or F2), are written into the read ID and
removed from the actual sequence. Here is an example:

```
R1: @HWI-D00436:407:CCAETANXX:1:1101:4105:1905 1:N:0: CGATGTTT
    ATCTAGTTCAGTACGGTGTTTTCGAATTAGAAAAATATGTATAGAGGAAATAGATATAAAGGCGTATTCGTTATTG
R2: @HWI-D00436:407:CCAETANXX:1:1101:4105:1905 3:N:0: CGATGTTT
    CAATTTTGCAGTACAAAAATAATACCTCCTCTATTTATCCAAAATCACAAAAAACCACCCACTTAACTTTCCCTAA

R1: @HWI-D00436:407:CCAETANXX:1:1101:4105:1905 1:N:0: CGATGTTT:R1:ATCTAGTT:R2:CAATTTTG:F1:CAGT:F2:CAGT
                 CGGTGTTTTCGAATTAGAAAAATATGTATAGAGGAAATAGATATAAAGGCGTATTCGTTATTG
R2: @HWI-D00436:407:CCAETANXX:1:1101:4105:1905 3:N:0: CGATGTTT:R1:ATCTAGTT:R2:CAATTTTG:F1:CAGT:F2:CAGT
                 CAAAAATAATACCTCCTCTATTTATCCAAAATCACAAAAAACCACCCACTTAACTTTCCCTAA
```
Following clock trimming, the resulting files (.clock_UMI.R1.fq(.gz) and .clock_UMI.R2.fq(.gz))
should be adapter- and quality trimmed with Trim Galore as usual. In addition, reads need to be trimmed
by 15bp from their 3' end to get rid of potential UMI and fixed sequences. The command is:

`trim_galore --paired --three_prime_clip_R1 15 --three_prime_clip_R2 15 *.clock_UMI.R1.fq.gz *.clock_UMI.R2.fq.gz`

Following this, reads should be aligned with Bismark and deduplicated with UmiBam in `--dual_index` mode (see here: https://github.com/FelixKrueger/Umi-Grinder). UmiBam recognises the UMIs within this pattern: R1:(**ATCTAGTT**):R2:(**CAATTTTG**): as (UMI R1=**ATCTAGTT**) and (UMI R2=**CAATTTTG**).


### 13-11-17: Version 0.4.5 released

* Trim Galore now dies during the validation step when it encounters paired-end files that are not equal in length


### 28-03-17: Version 0.4.4 released

* Reinstated functionality of option `--rrbs` for single-end RRBS reads which had gone amiss in the previous release. What happened in detail was that RRBS trimming was de facto skipped if there was only a single file specified.

* Updated User Guide and Readme documents, added Installation instruction and Travis functionality - thanks Phil!


### 25-01-17: Version 0.4.3 released

* Changed the option `--rrbs` for paired-end libraries from removing 2 additional base pairs from the 3' end of both reads to trim 2 bp from the 3' end only for Read 1 and set `--clip_r2 2` for Read 2 instead. This is because Read 2 does not technically need 3' trimming since the end of Read 2 is not affected by the artificial methylation states introduced by the [end-repair] fill-in reaction. Instead, the first couple of positions of Read 2 suffer from the same fill-in problems as standard [paired-end libraries](https://sequencing.qcfail.com/articles/library-end-repair-reaction-introduces-methylation-biases-in-paired-end-pe-bisulfite-seq-applications/). Also see [this issue](https://github.com/FelixKrueger/TrimGalore/issues/3).

* Added a closing statement for the REPORT filehandle since it occasionally swallowed the last line...

* Setting `--length` now takes priority over the smallRNA adapter (which would set the length cutoff to 18 bp).


### 07-09-16: Version 0.4.2 released
* Replaced `zcat` with `gunzip -c` so that older versions of Mac OSX do not append a .Z to the end of the file and subsequently fail because the file is not present. Dah...
*	Added option `--max_n COUNT` to remove all reads (or read pairs) exceeding this limit of tolerated Ns. In a paired-end setting it is sufficient if one read exceeds this limit. Reads (or read pairs) are removed altogether and are not further trimmed or written to the unpaired output
* Enabled option `--trim-n` to remove Ns from both end of the reads. Does currently not work for RRBS-mode
* Added new option `--max_length INT` which removes reads that are longer than INT bp after trimming. This is only advised for smallRNA sequencing to remove non-small RNA sequences

### 12-11-15: Version 0.4.1 released: Essential update for smallRNA libraries!
*	Changed the Illumina small RNA sequence used for auto-detection to `TGGAATTCTCGG` (from formerly `ATGGAATTCTCG`). The reason for this is that smallRNA libraries have ssRNA adapters ligated to their -OH end, a signature of dicer cleavage, so there is no A-tailing involved. Thanks to Q. Gouil for bringing this to our attention
*	Changed the length cutoff for sequences to 16bp (down from 20bp) for smallRNA libraries before sequences get removed entirely. This is because some 20-23bp long smallRNAs species that had removed T, TG, or TGG etc. might just about pass the 20bp cutoff
*	Added a small description to the `--help` message for users of the NuGEN Ovation RRBS kit as to *NOT* use the `--rrbs` option (see `--help`)

### 06-05-15: Version 0.4.0 released
*	Unless instructed otherwise Trim Galore will now attempt to auto-detect the adapter which had been used for library construction (choosing from the Illumina universal, Nextera transposase and Illumina small RNA adapters). For this the first 1 million sequences of the first file specified are analysed. If no adapter can be detected within the first 1 million sequences Trim Galore defaults to --illumina. The auto-detection behaviour can be overruled by specifying an adapter sequence or using `--illumina`, `--nextera` or `--small_rna`
*	Added the new options `--illumina`, `--nextera` and `--small_rna` to use different default sequences for trimming (instead of `-a`): Illumina: `AGATCGGAAGAGC`; Small RNA: `TGGAATTCTCGG`; Nextera: `CTGTCTCTTATA`
*	Added a sanity check to the start of a Trim Galore run to see if the (first) FastQ file in question does contain information at all or appears to be in SOLiD colorspace format, and bails if either is true. Trim Galore does not support colorspace trimming, but users wishing to do this are kindly referred to using Cutadapt as a standalone program
*	Added a new option `--path_to_cutadapt /path/to/cudapt`. Unless this option is specified it is assumed that Cutadapt is in the PATH (equivalent to `--path_to_cutadapt cutadapt`). Also added a test to see if Cutadapt seems to be working before the actual trimming is launched
*	Fixed an open command for a certain type of RRBS processing (was open() instead of open3())

### 16-07-14: Version 0.3.7 released
*	Applied small change that makes paired-end mode work again (it was accidentally broken by changing @ARGV for @filenames when looping through the filenames...)

### 11-07-14: Version 0.3.6 released
*	Added the new options `--three_prime_clip_r1` and `--three_prime_clip_r2` to clip any number of bases from the 3' end after adapter/quality trimming has completed
* Added a check to see if Cutadapt exits fine. Else, Trim Galore will bail a well
*	The option `--stringency` needs to be spelled out now since using `-s` was ambiguous because of `--suppress_warn`

### late 2013: Version 0.3.5 released
*	Added the Trim Galore version number to the summary report

### 19-09-13: Version 0.3.4 released
*	Added single-end or paired-end mode to the summary report
*	In paired-end mode, the Read 1 summary report will no longer state that no sequence have been discarded due to trimming. This will be stated in the trimming report of Read 2 once the validation step has been completed

### 10-09-13: Version 0.3.3 released
*	Fixed a bug what was accidentally introduced which would add an additional empty line in single-end trimming mode

### 03-09-13: Version 0.3.2 released
*	Specifying `--clip_R1` or `--clip_R2` will no longer attempt to clip sequences that have been adapter- or quality-trimmed below the clipping threshold
*	Specifying an output directory with `--rrbs` mode should now correctly create temporary files

### 15-07-13: Version 0.3.1 released
*	The default length cutoff is now set at an earlier timepoint to avoid a clash in paired-end mode when `--retain_unpaired` and individual read lengths for read 1 and read 2 had been defined

### 15-07-13: Version 0.3.0 released
*	Added the options `--clip_R1` and `--clip_R2` to trim off a fixed amount of bases at from the 5' end of reads. This can be useful if the quality is unusually low at the start, or whenever there is an undesired bias at the start of reads. An example for this could be PBAT-Seq in general, or the start of read 2 for every bisulfite-Seq paired-end library where end repair procedure introduces unmethylated cytosines. For more information on this see the M-bias section of the Bismark User Guide.

### 10-04-13: Version 0.2.8 released
* Trim Galore will now compress output files with GZIP on the fly instead of compressing the trimmed file once trimming has completed. In the interest of time temporary files are not being compressed
*	Added a small sanity check to exit if no files were supplied for trimming. Thanks to P. for 'bringing this to my attention'

### 01-03-13: Version 0.2.7 released
*	Added a new option `--dont_gzip` that will force the output files not to be gzip compressed. This overrides both the `--gzip` option or a .gz line ending of the input file(s)

### 07-02-13: Version 0.2.6 released
*	Fixes some bugs which would not gzip or run FastQC correctly when the option `-o` had been specified
*	When `--fastqc` is specified in paired-end mode the intermediate files '_trimmed.fq' are no longer analysed (only files '_val_1' and '_val_2')

### 19-10-12: Version 0.2.5 released
*	Added option `-o/--output_directory` to redirect all output (including temporary files) to another folder (required for implementation into Galaxy)
*	Added option `--no_report_file` to suppress a report file
*	Added option `--suppress_warn` to suppress any output to STDOUT or STDERR

### 02-10-12: Version 0.2.4 released
*	Removed the shorthand `-l` from the description as it might conflict with the paired-end options `-r1/--length1` or `-r2/--length2`. Please use `--length` instead
*	Changed the reporting to show the true Phred score quality cutoff
*	Corrected a typo in stringency...

### 31-07-12: Version 0.2.3 released
* Added an option `-e ERROR RATE` that allows one to specify the maximum error rate for trimming manually (the default is 0.1)

### 09-05-12: Version 0.2.2 released
*	Added an option `-a2/--adapter2` so that one can specify individual adapter sequences for the two reads of paired-end files; hereby the sequence provided as `-a/--adapter` is used to trim read 1, and the sequence provided as `-a2/--adapter2` is used to trim read 2. This option requires `--paired` to be specified as well

### 20-04-12: Version 0.2.1 released
*	Trim Galore! now has an option `--paired` which has the same functionality as the validate_paired_ends script we offered previously. This option discards read pairs if one (or both) reads of a read pair became shorter than a given length cutoff
*	Reads of a read-pair that are longer than a given threshold but for which the partner read has become too short can optionally be written out to single-end files. This ensures that the information of a read pair is not lost entirely if only one read is of good quality
*	Paired-end reads may be truncated by a further 1 bp from their 3' end to avoid problems with invalid alignments with Bowtie 1 (which regards alignments that contain each other as invalid...)
*	The output may be gzip compressed (this happens automatically if the input files were gzipped (i.e. end in .gz))
*	The documentation was extended substantially. We also added some recommendations for RRBS libraries for MseI digested material (recognition motif TTAA)

### 21-03-12: Version 0.1.4 released
* Phred33 (Sanger) encoding is now the default quality scheme
*	Fixed a bug for Phred64 encoding that would occur if several files were specified at once

### 14-03-12: Version 0.1.3 released
*	Initial stand-alone release; all basic functions working
*	Added the option `--fastqc_args` to pass extra options to FastQC

