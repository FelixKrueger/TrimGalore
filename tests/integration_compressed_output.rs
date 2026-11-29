//! The **compressed** bytes of gzip output, pinned.
//!
//! Everything else here compares output through `gzip -dc`, as do the CI validation
//! job and nf-test snapshots (which hash `.gz` by decompressed content), so these
//! are the only tests that pin the binary's compressed output.
//!
//! `fastq::PRE_434_GZ_SYNC_FLUSHES` fixes the serial teardown's flush count, and
//! the test that used to guard it inferred that count from the bytes — which
//! stopped working when flate2 1.1.11 began coalescing sync flushes across an
//! output buffer boundary, making one flush and two produce identical output.
//! These assertions infer nothing; they pin the bytes a consumer sees.
//!
//! **If one of these fails, do not just re-pin it.** Find what changed the output,
//! and re-pin only for a deliberate change, noting in the CHANGELOG that gzip
//! checksums change.

use std::path::Path;
use std::process::Command;

use tempfile::tempdir;

/// CRC32 and length of a file's bytes. Reproduce by hand with:
/// `python3 -c "import zlib,sys; b=open(sys.argv[1],'rb').read(); print(hex(zlib.crc32(b)), len(b))" FILE`
fn digest(path: &Path) -> (u32, usize) {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
    let mut h = crc32fast::Hasher::new();
    h.update(&bytes);
    (h.finalize(), bytes.len())
}

fn trim(dir: &Path, extra: &[&str]) -> std::path::PathBuf {
    let mut args: Vec<&str> = vec!["--output_dir", dir.to_str().unwrap()];
    args.extend_from_slice(extra);
    args.push("test_files/illumina_10K.fastq.gz");
    let out = Command::new(env!("CARGO_BIN_EXE_trim_galore"))
        .args(&args)
        .output()
        .expect("trim_galore runs");
    assert!(
        out.status.success(),
        "run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    dir.join("illumina_10K_trimmed.fq.gz")
}

// `illumina_10K_trimmed.fq.gz` at the default `--compression`, serial and `--cores 2`.
const SERIAL_GZ: (u32, usize) = (0xb512_0631, 984_382);
const PARALLEL_GZ: (u32, usize) = (0x4f8c_b318, 984_635);

#[test]
fn serial_gzip_output_bytes_are_pinned() {
    let dir = tempdir().unwrap();
    let gz = trim(dir.path(), &[]);
    assert_eq!(
        digest(&gz),
        SERIAL_GZ,
        "compressed bytes of the serial path changed; see this file's header \
         before re-pinning"
    );
}

#[test]
fn parallel_gzip_output_bytes_are_pinned() {
    let dir = tempdir().unwrap();
    let gz = trim(dir.path(), &["--cores", "2"]);
    assert_eq!(
        digest(&gz),
        PARALLEL_GZ,
        "compressed bytes of the --cores path changed; see this file's header \
         before re-pinning"
    );
}

#[test]
fn the_two_paths_differ_in_framing_but_not_in_payload() {
    // `--cores N` concatenates one gzip member per batch, so its framing differs
    // from the serial path by design. Pinned so the reason stays visible: equal
    // bytes here would mean the parallel path had stopped batching.
    assert_ne!(
        SERIAL_GZ, PARALLEL_GZ,
        "the parallel path emits its own member framing"
    );

    let serial = tempdir().unwrap();
    let parallel = tempdir().unwrap();
    let s = trim(serial.path(), &[]);
    let p = trim(parallel.path(), &["--cores", "2"]);

    // And the payload must not depend on --cores — the invariant CI checks through
    // `gzip -dc`, asserted here too so both halves live in one place.
    assert_eq!(
        gunzip(&s),
        gunzip(&p),
        "decompressed output must not depend on --cores"
    );
}

fn gunzip(path: &Path) -> Vec<u8> {
    use std::io::Read;
    let f = std::fs::File::open(path).expect("output exists");
    let mut d = flate2::read::MultiGzDecoder::new(f);
    let mut v = Vec::new();
    d.read_to_end(&mut v).expect("valid gzip");
    v
}
