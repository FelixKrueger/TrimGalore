//! FastQC integration via the bundled `fastqc-rust` library.
//!
//! Replaces the v0.6.x-style shell-out to an external `fastqc` binary
//! with an in-process call. Targets byte-equivalent output to Java
//! FastQC 0.13.0 — see <https://github.com/ewels/FastQC-Rust> for the
//! upstream crate. The bundled approach removes Java + the FastQC
//! tarball as runtime dependencies, completing the "single static
//! binary, zero deps" story for the v2.x rewrite.
//!
//! [`run`] analyses one call's files and [`run_all`] batches them; [`batch_budget`]
//! and [`batches`] decide the grouping. Paths are FASTQ, or BAM on the
//! `--output-format ubam` path (`fastqc-rust` dispatches on file
//! extension and reads `.bam` natively). Output `*_fastqc.html` and
//! `*_fastqc.zip` land in the trim-galore `--output_dir` (or, when unset,
//! beside each analysed file).

use std::path::{Path, PathBuf};

use anyhow::Result;
use fastqc_rust::{config::FastQCConfig, runner};

/// A format declared to the engine, overriding its filename-extension sniffing.
///
/// fastqc-rust reads `.bam`/`.ubam` as BAM, `.sam` as SAM, `.fast5` as Fast5 and
/// assumes FASTQ for everything else without erroring. Trim Galore classifies
/// input by content, so a uBAM may carry any name; declaring the format keeps the
/// two from disagreeing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqFormat {
    Fastq,
    Bam,
}

impl SeqFormat {
    fn as_config_str(self) -> &'static str {
        match self {
            SeqFormat::Fastq => "fastq",
            SeqFormat::Bam => "bam",
        }
    }
}

/// Whether `--fastqc_args` carries an `-o`/`--outdir` that would take effect.
///
/// Mirrors [`apply_fastqc_args`]: same whitespace tokenisation, and a trailing
/// `-o` with no value is ignored there, so it is ignored here too.
pub fn args_set_outdir(raw: &str) -> bool {
    let tokens: Vec<&str> = raw.split_whitespace().collect();
    tokens
        .iter()
        .enumerate()
        .any(|(i, tok)| matches!(*tok, "-o" | "--outdir") && tokens.get(i + 1).is_some())
}

/// The last numeric `-t`/`--threads` in `--fastqc_args`, at least 1.
fn explicit_threads(fastqc_args: Option<&str>) -> Option<usize> {
    let tokens: Vec<&str> = fastqc_args?.split_whitespace().collect();
    let mut threads = None;
    for (i, tok) in tokens.iter().enumerate() {
        if matches!(*tok, "-t" | "--threads")
            && let Some(v) = tokens.get(i + 1).and_then(|t| t.parse::<usize>().ok())
        {
            threads = Some(v.max(1));
        }
    }
    threads
}

/// FastQC's thread budget, the trimming model's N + 4: `-t` wins, else 1 at `--cores` ≤ 1.
pub fn run_threads(fastqc_args: Option<&str>, cores: usize) -> usize {
    explicit_threads(fastqc_args).unwrap_or(if cores <= 1 {
        1
    } else {
        cores.saturating_add(4)
    })
}

/// Threads the clumpify memory model charges for FastQC: `-t` wins, else `--cores`.
pub fn charged_threads(fastqc_args: Option<&str>, cores: usize) -> usize {
    explicit_threads(fastqc_args).unwrap_or(cores.max(1))
}

/// Smallest budget at which two files analysed together beat one at a time.
pub const MIN_BATCH_THREADS: usize = 8;

/// The budget [`batches`] groups by: `--casava` merges same-named files in one call,
/// so it never batches.
pub fn batch_budget(fastqc_args: Option<&str>, cores: usize) -> usize {
    let casava = fastqc_args.is_some_and(|raw| raw.split_whitespace().any(|t| t == "--casava"));
    if casava {
        1
    } else {
        run_threads(fastqc_args, cores)
    }
}

/// Group files for one `run` call each: at most two per group, never mixing formats,
/// and one per group below [`MIN_BATCH_THREADS`].
pub fn batches<T: Clone>(items: &[(T, Option<SeqFormat>)], budget: usize) -> Vec<Vec<T>> {
    let width = if budget >= MIN_BATCH_THREADS { 2 } else { 1 };
    let mut groups: Vec<Vec<T>> = Vec::new();
    let mut last_format = None;
    for (item, format) in items {
        match groups.last_mut() {
            Some(group) if group.len() < width && last_format == Some(*format) => {
                group.push(item.clone())
            }
            _ => groups.push(vec![item.clone()]),
        }
        last_format = Some(*format);
    }
    groups
}

/// Run FastQC on one or more files in a single call, analysed concurrently up to the
/// thread budget.
///
/// `paths`       — the files to analyse (FASTQ, or BAM when
///                 `--output-format ubam` is in effect). Must not be empty.
/// `fastqc_args` — raw user-supplied `--fastqc_args` string. A subset
///                 of common FastQC CLI flags is translated to
///                 [`FastQCConfig`] mutations; unknown flags emit a
///                 warning and are ignored.
/// `output_dir`  — where the `*_fastqc.html` / `*_fastqc.zip` artifacts
///                 land. `None` falls back to the analysed file's parent
///                 directory (fastqc-rust's default).
/// `cores`       — the run's `--cores`; the budget is [`run_threads`] of it.
/// `phred64`     — declares Phred+64 input for the FASTQ output path. BAM
///                 declares its own encoding, so pass `false` there.
/// `sequence_format` — declared format for every path; `None` leaves the
///                 engine to sniff each extension.
pub fn run(
    paths: &[&Path],
    fastqc_args: Option<&str>,
    output_dir: Option<&Path>,
    cores: usize,
    phred64: bool,
    sequence_format: Option<SeqFormat>,
) -> Result<()> {
    anyhow::ensure!(
        !paths.is_empty(),
        "internal error: FastQC was given no files"
    );
    // One file per engine call below the batching budget, which `--casava` forces.
    if paths.len() > 1 && batch_budget(fastqc_args, cores) < MIN_BATCH_THREADS {
        return paths.iter().try_for_each(|path| {
            run(
                &[path],
                fastqc_args,
                output_dir,
                cores,
                phred64,
                sequence_format,
            )
        });
    }
    let config = config_for(fastqc_args, output_dir, cores, phred64, sequence_format);

    for path in paths {
        eprintln!("\nRunning FastQC on {}", path.display());
    }
    let files: Vec<PathBuf> = paths.iter().map(|p| p.to_path_buf()).collect();
    runner::run(&config, &files).map_err(|code| {
        if config.phred64 {
            anyhow::anyhow!(
                "FastQC analysis failed (exit code {code}). --phred64 declares the \
                 input as Phred+64, and FastQC rejects a file holding any quality \
                 character below ASCII 64 rather than reporting scores 31 too high. \
                 Drop --phred64 if the data is really Phred+33."
            )
        } else {
            anyhow::anyhow!("FastQC analysis failed (exit code {})", code)
        }
    })
}

/// The engine configuration for one call: `--fastqc_args` applied, then the thread budget.
fn config_for(
    fastqc_args: Option<&str>,
    output_dir: Option<&Path>,
    cores: usize,
    phred64: bool,
    sequence_format: Option<SeqFormat>,
) -> FastQCConfig {
    let mut config = FastQCConfig {
        output_dir: output_dir.map(|p| p.to_path_buf()),
        phred64,
        sequence_format: sequence_format.map(|f| f.as_config_str().to_string()),
        // trim-galore prints "Running FastQC on …" itself; suppress
        // fastqc-rust's per-file progress chatter to avoid
        // double-logging.
        quiet: true,
        ..FastQCConfig::default()
    };
    if let Some(args) = fastqc_args {
        apply_fastqc_args(&mut config, args);
    }
    config.threads = Some(run_threads(fastqc_args, cores));
    config
}

/// Run FastQC over `paths` in order, two per call wherever [`batches`] allows.
pub fn run_all(
    paths: &[&Path],
    fastqc_args: Option<&str>,
    output_dir: Option<&Path>,
    cores: usize,
    phred64: bool,
    sequence_format: Option<SeqFormat>,
) -> Result<()> {
    let items: Vec<(&Path, Option<SeqFormat>)> =
        paths.iter().map(|p| (*p, sequence_format)).collect();
    for batch in batches(&items, batch_budget(fastqc_args, cores)) {
        run(
            &batch,
            fastqc_args,
            output_dir,
            cores,
            phred64,
            sequence_format,
        )?;
    }
    Ok(())
}

/// Translate a subset of Java FastQC CLI flags into [`FastQCConfig`]
/// mutations.
///
/// Supports the common flags users pass via `--fastqc_args`. Unknown
/// flags emit a warning and are ignored — deliberate forward-compat:
/// `fastqc-rust` may add flags we don't list yet, and we don't want
/// every new upstream flag to require a trim-galore release.
///
/// Flags handled:
///   `--nogroup`, `--expgroup`, `--quiet`, `--png`, `--svg` (no-op),
///   `--nano`, `--nofilter`, `--casava`, `-t`/`--threads`, `-o`/`--outdir`.
fn apply_fastqc_args(config: &mut FastQCConfig, raw: &str) {
    let tokens: Vec<&str> = raw.split_whitespace().collect();
    let mut i = 0;
    while i < tokens.len() {
        match tokens[i] {
            "--nogroup" => config.nogroup = true,
            "--expgroup" => config.expgroup = true,
            "--quiet" => config.quiet = true,
            // SVG graphs are the default; `--svg` is kept as a no-op so the
            // flag that used to select them is not an error.
            "--svg" => {}
            "--png" => config.png_output = true,
            "--nano" => config.nano = true,
            "--nofilter" => config.nofilter = true,
            "--casava" => config.casava = true,
            "-t" | "--threads" => {
                // `config_for` replaces this with `run_threads`; the arm consumes the value.
                if let Some(v) = tokens.get(i + 1).and_then(|t| t.parse::<usize>().ok()) {
                    config.threads = Some(v);
                    i += 1;
                }
            }
            "-o" | "--outdir" => {
                if let Some(v) = tokens.get(i + 1) {
                    config.output_dir = Some(std::path::PathBuf::from(v));
                    i += 1;
                }
            }
            unknown => {
                eprintln!(
                    "Warning: --fastqc_args flag '{}' is not translated to the bundled FastQC; ignored",
                    unknown
                );
            }
        }
        i += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(args: &str) -> FastQCConfig {
        let mut config = FastQCConfig::default();
        apply_fastqc_args(&mut config, args);
        config
    }

    #[test]
    fn test_apply_fastqc_args_nogroup() {
        let config = parse("--nogroup");
        assert!(config.nogroup);
    }

    #[test]
    fn test_apply_fastqc_args_threads() {
        let config = parse("-t 4");
        assert_eq!(config.threads, Some(4));
    }

    #[test]
    fn test_apply_fastqc_args_threads_long_form() {
        let config = parse("--threads 8");
        assert_eq!(config.threads, Some(8));
    }

    #[test]
    fn test_apply_fastqc_args_outdir() {
        let config = parse("-o /tmp/somewhere");
        assert_eq!(
            config.output_dir,
            Some(std::path::PathBuf::from("/tmp/somewhere"))
        );
    }

    #[test]
    fn test_apply_fastqc_args_combined() {
        let config = parse("--nogroup --svg -t 2");
        assert!(config.nogroup);
        // SVG is the default, so --svg sets nothing.
        assert!(!config.png_output);
        assert_eq!(config.threads, Some(2));
    }

    #[test]
    fn test_apply_fastqc_args_unknown_flag_ignored() {
        // --quiet + an unknown flag: the unknown one warns and is
        // skipped; the known one still applies.
        let config = parse("--unknown-flag --quiet");
        assert!(config.quiet);
    }

    #[test]
    fn test_apply_fastqc_args_threads_without_value() {
        // `-t` with no following token: leave threads unchanged.
        let config = parse("-t");
        assert_eq!(config.threads, FastQCConfig::default().threads);
    }

    #[test]
    fn test_apply_fastqc_args_threads_non_numeric() {
        // `-t abc` — non-numeric value; leave threads unchanged.
        // (The token "abc" then becomes a positional in the next loop
        // iteration and falls through to the unknown-flag branch.)
        let config = parse("-t abc");
        assert_eq!(config.threads, FastQCConfig::default().threads);
    }

    // `charged_threads` feeds the clumpify memory model's FastQC reservation,
    // so a wrong answer makes the printed prediction stop being a bound (#439).

    #[test]
    fn charged_threads_defaults_to_cores() {
        assert_eq!(charged_threads(None, 4), 4);
        assert_eq!(charged_threads(Some("--nogroup"), 8), 8);
    }

    #[test]
    fn charged_threads_takes_an_explicit_count_over_cores() {
        assert_eq!(charged_threads(Some("-t 16"), 2), 16);
        assert_eq!(charged_threads(Some("--threads 16"), 2), 16);
        assert_eq!(charged_threads(Some("--nogroup -t 6 --quiet"), 2), 6);
    }

    #[test]
    fn charged_threads_is_never_zero() {
        assert_eq!(charged_threads(None, 0), 1);
        assert_eq!(charged_threads(Some("-t 0"), 4), 1);
    }

    #[test]
    fn charged_threads_ignores_an_unparsable_count() {
        assert_eq!(charged_threads(Some("-t abc"), 4), 4);
        assert_eq!(charged_threads(Some("-t"), 4), 4);
    }

    #[test]
    fn charged_threads_takes_the_last_explicit_count() {
        assert_eq!(charged_threads(Some("-t 2 -t 9"), 4), 9);
    }

    #[test]
    fn run_threads_follows_the_trimming_model() {
        assert_eq!(run_threads(None, 0), 1);
        assert_eq!(run_threads(None, 1), 1);
        assert_eq!(run_threads(None, 2), 6);
        assert_eq!(run_threads(None, 8), 12);
        assert_eq!(run_threads(Some("--nogroup"), 4), 8);
        assert_eq!(run_threads(None, usize::MAX), usize::MAX);
    }

    #[test]
    fn run_threads_takes_an_explicit_count() {
        assert_eq!(run_threads(Some("-t 3"), 8), 3);
        assert_eq!(run_threads(Some("-t 3"), 1), 3);
        assert_eq!(run_threads(Some("-t 0"), 8), 1);
        assert_eq!(run_threads(Some("-t abc"), 8), 12);
    }

    fn fq(name: &'static str) -> (&'static str, Option<SeqFormat>) {
        (name, Some(SeqFormat::Fastq))
    }

    fn bam(name: &'static str) -> (&'static str, Option<SeqFormat>) {
        (name, Some(SeqFormat::Bam))
    }

    #[test]
    fn batches_pair_consecutive_files() {
        let b = MIN_BATCH_THREADS;
        assert_eq!(batches(&[fq("a"), fq("b")], b), vec![vec!["a", "b"]]);
        assert_eq!(
            batches(&[fq("a"), fq("b"), fq("c"), fq("d")], b),
            vec![vec!["a", "b"], vec!["c", "d"]]
        );
        assert_eq!(
            batches(&[fq("a"), fq("b"), fq("c")], b),
            vec![vec!["a", "b"], vec!["c"]]
        );
        assert_eq!(batches(&[fq("a")], b), vec![vec!["a"]]);
        assert_eq!(batches::<&str>(&[], b), Vec::<Vec<&str>>::new());
        assert_eq!(
            batches(&[("a", None), ("b", None)], b),
            vec![vec!["a", "b"]]
        );
    }

    #[test]
    fn batches_never_mix_formats() {
        let b = MIN_BATCH_THREADS;
        assert_eq!(batches(&[fq("a"), bam("b")], b), vec![vec!["a"], vec!["b"]]);
        assert_eq!(
            batches(&[fq("a"), bam("b"), bam("c")], b),
            vec![vec!["a"], vec!["b", "c"]]
        );
    }

    #[test]
    fn batches_are_singletons_below_the_batching_budget() {
        assert_eq!(
            batches(&[fq("a"), fq("b")], MIN_BATCH_THREADS - 1),
            vec![vec!["a"], vec!["b"]]
        );
        assert_eq!(batches(&[fq("a"), fq("b")], 1), vec![vec!["a"], vec!["b"]]);
    }

    // Help, docs and CHANGELOG say batching starts at --cores 4.
    #[test]
    fn batching_starts_at_cores_four() {
        assert!(run_threads(None, 4) >= MIN_BATCH_THREADS);
        assert!(run_threads(None, 3) < MIN_BATCH_THREADS);
    }

    #[test]
    fn casava_never_batches() {
        assert_eq!(batch_budget(None, 4), 8);
        assert_eq!(batch_budget(Some("--nogroup"), 8), 12);
        assert_eq!(batch_budget(Some("--casava"), 8), 1);
        assert_eq!(batch_budget(Some("--nogroup --casava -t 16"), 8), 1);
        assert_eq!(
            batches(&[fq("a/s"), fq("b/s")], batch_budget(Some("--casava"), 8)),
            vec![vec!["a/s"], vec!["b/s"]]
        );
    }

    #[test]
    fn the_engine_gets_the_run_budget() {
        let threads = |args, cores| config_for(args, None, cores, false, None).threads;
        assert_eq!(threads(None, 1), Some(1));
        assert_eq!(threads(None, 2), Some(6));
        assert_eq!(threads(Some("-t 0"), 8), Some(1));
        assert_eq!(threads(Some("-o /tmp/x -t 5"), 2), Some(5));
        assert_eq!(threads(Some("--nogroup"), 8), Some(12));
    }
}
