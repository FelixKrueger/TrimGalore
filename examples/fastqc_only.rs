// Diagnostic: run the bundled fastqc-rust on paths, batched as Trim Galore batches them.
use std::path::Path;

fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: fastqc_only <outdir> <cores> <input>...");
        std::process::exit(1);
    }
    let cores: usize = args[2].parse()?;
    let paths: Vec<&Path> = args[3..].iter().map(Path::new).collect();
    trim_galore::fastqc::run_all(
        &paths,
        None,
        Some(Path::new(&args[1])),
        cores,
        false,
        // Sniff the format from the extension, as the trimmed-output sites do.
        None,
    )?;
    Ok(())
}
