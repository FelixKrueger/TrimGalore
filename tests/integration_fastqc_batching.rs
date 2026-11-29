//! Batching must not change a report or cross the mates; BS-seq R1 is C-depleted
//! and R2 G-depleted at base 1, so a swapped file shows up in the content.

use std::io::Read;
use std::path::Path;
use std::process::Command;

use tempfile::tempdir;
use trim_galore::fastqc;

const R1: &str = "test_files/BS-seq_10K_R1.fastq.gz";
const R2: &str = "test_files/BS-seq_10K_R2.fastq.gz";
const I1: &str = "test_files/BS-seq_10K_I1.fastq.gz";

fn archive_entry(zip_path: &Path, stem: &str, entry: &str) -> String {
    let file = std::fs::File::open(zip_path)
        .unwrap_or_else(|e| panic!("opening {}: {e}", zip_path.display()));
    let mut archive = zip::ZipArchive::new(file).expect("valid zip");
    let mut data = String::new();
    archive
        .by_name(&format!("{stem}_fastqc/{entry}"))
        .unwrap_or_else(|e| panic!("{entry} in {}: {e}", zip_path.display()))
        .read_to_string(&mut data)
        .expect("readable");
    data
}

fn stat(zip_path: &Path, stem: &str, measure: &str) -> String {
    let data = archive_entry(zip_path, stem, "fastqc_data.txt");
    data.lines()
        .find(|l| l.starts_with(measure))
        .unwrap_or_else(|| panic!("no '{measure}' in {}", zip_path.display()))
        .split('\t')
        .nth(1)
        .unwrap()
        .to_string()
}

/// Percent `(G, A, T, C)` at base 1, from Per base sequence content.
fn base_one_content(zip_path: &Path, stem: &str) -> (f64, f64, f64, f64) {
    let data = archive_entry(zip_path, stem, "fastqc_data.txt");
    let section = data
        .split(">>Per base sequence content")
        .nth(1)
        .expect("per-base content module");
    let header = section.lines().find(|l| l.starts_with("#Base")).unwrap();
    assert_eq!(header, "#Base\tG\tA\tT\tC", "column order changed");
    let row: Vec<f64> = section
        .lines()
        .find(|l| l.starts_with("1\t"))
        .expect("base 1 row")
        .split('\t')
        .skip(1)
        .map(|v| v.parse().unwrap())
        .collect();
    (row[0], row[1], row[2], row[3])
}

fn assert_mates_not_crossed(dir: &Path, r1_stem: &str, r2_stem: &str) {
    let (_, _, _, c1) = base_one_content(&dir.join(format!("{r1_stem}_fastqc.zip")), r1_stem);
    let (g2, _, _, _) = base_one_content(&dir.join(format!("{r2_stem}_fastqc.zip")), r2_stem);
    assert!(c1 < 5.0, "{r1_stem} is not R1: base-1 C = {c1}%");
    assert!(g2 < 5.0, "{r2_stem} is not R2: base-1 G = {g2}%");
}

/// `symlink_metadata` sees a link even when its target is gone.
fn assert_no_alias(path: &Path) {
    assert!(
        std::fs::symlink_metadata(path).is_err(),
        "staged alias {} must be removed",
        path.display()
    );
}

fn trim_galore(cwd: &Path, args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_trim_galore"))
        .current_dir(cwd)
        .args(args)
        .output()
        .expect("trim_galore runs");
    assert!(
        out.status.success(),
        "run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

fn abs(rel: &str) -> String {
    std::fs::canonicalize(rel)
        .unwrap()
        .to_str()
        .unwrap()
        .to_string()
}

/// Two same-named inputs, `a/s.fastq.gz` (R1 content) and `b/s.fastq.gz` (R2 content).
fn same_named_inputs(root: &Path) {
    for (sub, src) in [("a", R1), ("b", R2)] {
        std::fs::create_dir(root.join(sub)).unwrap();
        std::fs::copy(src, root.join(sub).join("s.fastq.gz")).unwrap();
    }
}

#[test]
fn a_batched_call_writes_the_same_reports_as_one_call_per_file() {
    let batched = tempdir().unwrap();
    let separate = tempdir().unwrap();
    let (r1, r2) = (Path::new(R1), Path::new(R2));

    fastqc::run(&[r1, r2], None, Some(batched.path()), 4, false, None).unwrap();
    fastqc::run(&[r1], None, Some(separate.path()), 1, false, None).unwrap();
    fastqc::run(&[r2], None, Some(separate.path()), 1, false, None).unwrap();

    for stem in ["BS-seq_10K_R1", "BS-seq_10K_R2"] {
        let zip = format!("{stem}_fastqc.zip");
        // The HTML embeds the run time; these two carry every computed value.
        for entry in ["fastqc_data.txt", "summary.txt"] {
            assert_eq!(
                archive_entry(&batched.path().join(&zip), stem, entry),
                archive_entry(&separate.path().join(&zip), stem, entry),
                "{stem} {entry} differs between a batched call and one call per file"
            );
        }
    }
    assert_mates_not_crossed(batched.path(), "BS-seq_10K_R1", "BS-seq_10K_R2");
}

#[test]
fn run_refuses_an_empty_batch() {
    assert!(fastqc::run(&[], None, None, 4, false, None).is_err());
}

#[test]
fn concurrent_raw_and_trimmed_reports_keep_each_mate() {
    let dir = tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    trim_galore(
        dir.path(),
        &[
            "--paired",
            "--fastqc_raw",
            "--fastqc",
            "--cores",
            "4",
            "--output_dir",
            out,
            &abs(R1),
            &abs(R2),
        ],
    );

    assert_mates_not_crossed(dir.path(), "BS-seq_10K_R1_raw", "BS-seq_10K_R2_raw");
    assert_mates_not_crossed(dir.path(), "BS-seq_10K_R1_val_1", "BS-seq_10K_R2_val_2");
    for mate in ["R1", "R2"] {
        assert_no_alias(&dir.path().join(format!("BS-seq_10K_{mate}_raw.fastq.gz")));
    }
}

#[test]
fn a_multi_pair_raw_pass_reports_every_input() {
    let inputs = tempdir().unwrap();
    let dir = tempdir().unwrap();
    let mut args: Vec<String> = ["--paired", "--fastqc_raw", "--cores", "4", "--output_dir"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    args.push(dir.path().to_str().unwrap().to_string());
    for sample in ["a", "b"] {
        for (mate, src) in [("R1", R1), ("R2", R2)] {
            let dest = inputs.path().join(format!("{sample}_{mate}.fastq.gz"));
            std::fs::copy(src, &dest).unwrap();
            args.push(dest.to_str().unwrap().to_string());
        }
    }
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    trim_galore(dir.path(), &args);

    for sample in ["a", "b"] {
        let (r1, r2) = (format!("{sample}_R1_raw"), format!("{sample}_R2_raw"));
        assert_mates_not_crossed(dir.path(), &r1, &r2);
        for stem in [&r1, &r2] {
            let zip = dir.path().join(format!("{stem}_fastqc.zip"));
            assert_eq!(stat(&zip, stem, "Filename"), format!("{stem}.fastq.gz"));
            assert_no_alias(&dir.path().join(format!("{stem}.fastq.gz")));
        }
    }
}

// Batched raw reports without --output_dir still land beside each input.
#[test]
fn batched_raw_reports_land_beside_each_input() {
    let root = tempdir().unwrap();
    same_named_inputs(root.path());
    trim_galore(
        root.path(),
        &[
            "--fastqc_raw",
            "--cores",
            "4",
            "a/s.fastq.gz",
            "b/s.fastq.gz",
        ],
    );

    for sub in ["a", "b"] {
        let zip = root.path().join(sub).join("s_raw_fastqc.zip");
        assert_eq!(stat(&zip, "s_raw", "Total Sequences"), "10000", "{sub}");
        assert_no_alias(&root.path().join(sub).join("s_raw.fastq.gz"));
    }
    assert!(!root.path().join("s_raw_fastqc.zip").exists());
    let (_, _, _, c) = base_one_content(&root.path().join("a/s_raw_fastqc.zip"), "s_raw");
    let (g, _, _, _) = base_one_content(&root.path().join("b/s_raw_fastqc.zip"), "s_raw");
    assert!(
        c < 5.0 && g < 5.0,
        "a/ must hold R1 and b/ R2 (C {c}%, G {g}%)"
    );
}

// --casava groups same-named files of one call into one report.
#[test]
fn casava_keeps_same_named_raw_reports_apart() {
    let root = tempdir().unwrap();
    same_named_inputs(root.path());
    trim_galore(
        root.path(),
        &[
            "--fastqc_raw",
            "--fastqc_args",
            "--casava",
            "--cores",
            "4",
            "a/s.fastq.gz",
            "b/s.fastq.gz",
        ],
    );

    for sub in ["a", "b"] {
        let zip = root.path().join(sub).join("s_raw_fastqc.zip");
        assert!(zip.exists(), "no raw report in {sub}/");
        assert_eq!(stat(&zip, "s_raw", "Total Sequences"), "10000", "{sub}");
    }
}

#[test]
fn the_passthrough_carrier_is_reported_alongside_concurrent_mates() {
    let dir = tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    trim_galore(
        dir.path(),
        &[
            "--paired",
            "--fastqc",
            "--cores",
            "4",
            "--output_dir",
            out,
            &abs(R1),
            &abs(R2),
            "--passthrough",
            &abs(I1),
        ],
    );

    assert_mates_not_crossed(dir.path(), "BS-seq_10K_R1_val_1", "BS-seq_10K_R2_val_2");
    let carrier = dir.path().join("BS-seq_10K_I1_passthrough_fastqc.zip");
    assert_eq!(
        stat(&carrier, "BS-seq_10K_I1_passthrough", "Filename"),
        "BS-seq_10K_I1_passthrough.fq.gz"
    );
}

#[test]
fn clump_only_paired_reports_keep_each_mate() {
    let dir = tempdir().unwrap();
    let out = dir.path().to_str().unwrap();
    trim_galore(
        dir.path(),
        &[
            "--clump_only",
            "--paired",
            "--fastqc",
            "--cores",
            "4",
            "--output_dir",
            out,
            &abs(R1),
            &abs(R2),
        ],
    );

    assert_mates_not_crossed(
        dir.path(),
        "BS-seq_10K_R1_clumped_1",
        "BS-seq_10K_R2_clumped_2",
    );
}

fn run_raw_expecting_refusal(cwd: &Path, inputs: &[&str], message: &str) {
    let out = Command::new(env!("CARGO_BIN_EXE_trim_galore"))
        .current_dir(cwd)
        .args(["--fastqc_raw", "--cores", "4"])
        .args(inputs)
        .output()
        .expect("trim_galore runs");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "run must be refused");
    assert!(
        stderr.contains(message),
        "expected '{message}' in:\n{stderr}"
    );
    let reports: Vec<_> = std::fs::read_dir(cwd)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .filter(|n| n.ends_with("_fastqc.zip"))
        .collect();
    assert!(reports.is_empty(), "a refused run wrote {reports:?}");
}

// The leftover alias belongs to the second batch; the first must not run.
#[test]
fn a_leftover_alias_in_a_later_batch_refuses_before_any_report() {
    let dir = tempdir().unwrap();
    for name in ["x", "y", "z"] {
        std::fs::copy(R1, dir.path().join(format!("{name}.fastq.gz"))).unwrap();
    }
    std::os::unix::fs::symlink("gone.fastq.gz", dir.path().join("z_raw.fastq.gz")).unwrap();
    run_raw_expecting_refusal(
        dir.path(),
        &["x.fastq.gz", "y.fastq.gz", "z.fastq.gz"],
        "a file is already there",
    );
}

// `y`'s alias is the input `y_raw`, which sits in the second batch.
#[test]
fn an_alias_that_is_another_input_refuses_before_any_report() {
    let dir = tempdir().unwrap();
    for name in ["x", "z", "y_raw", "y"] {
        std::fs::copy(R1, dir.path().join(format!("{name}.fastq.gz"))).unwrap();
    }
    run_raw_expecting_refusal(
        dir.path(),
        &["x.fastq.gz", "z.fastq.gz", "y_raw.fastq.gz", "y.fastq.gz"],
        "that name is already an input",
    );
}

// `run` itself never puts two files in one engine call under --casava.
#[test]
fn run_keeps_same_named_files_apart_under_casava() {
    let root = tempdir().unwrap();
    same_named_inputs(root.path());
    let (a, b) = (
        root.path().join("a/s.fastq.gz"),
        root.path().join("b/s.fastq.gz"),
    );
    fastqc::run(&[&a, &b], Some("--casava"), None, 8, false, None).unwrap();
    for sub in ["a", "b"] {
        let zip = root.path().join(sub).join("s_fastqc.zip");
        assert_eq!(stat(&zip, "s", "Total Sequences"), "10000", "{sub}");
    }
}
