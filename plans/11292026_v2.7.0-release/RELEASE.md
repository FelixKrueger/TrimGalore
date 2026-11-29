# v2.7.0 release (2026-11-29)

Requested by Felix 2026-11-29 ("let's start a new release, 2.7.0 … the whole shebang").
Process: `.github/workflows/release.yml` header + `.github/release-notes/README.md`.

## Contents (origin/master `a77e643` = v2.6.0 → dev)

| PR | Change | User-visible |
| --- | --- | --- |
| #588 | Bundled FastQC on N+4 threads, two files per call from `--cores 4` | 30% less TRIMGALORE wall time on methylseq test_full (bismark-e5), reports identical |
| #587 | Default `--compression` 1 → 2 | ~30% smaller `.fq.gz`, checksums change |
| #579 / #578 | JSON report command line uses `trim_galore` | JSON checksums path-independent |
| #586 / #582 | `--help` names `--basename` outputs | docs |
| #580, #581 | Dependency bumps (cargo patch group; docs-site npm, clears an i18next advisory in the docs build) | none for the binary |
| e0f997d | CITATION.cff / credits DOIs | none |

Open issues: #583 (chrono unmaintained, via fastqc-rust; not blocking). Open PRs: none.
First-time contributors since v2.6.0: none (generate-notes preview).

## Checklist

- [ ] `Cargo.toml` 2.6.0 → 2.7.0; `Cargo.lock` synced by a real build (check-release hard-fails if they differ)
- [ ] `CHANGELOG.md`: `### Unreleased` → `### Version 2.7.0 (Release on 29 November 2026)` + `#### Changes`, entries in house style
- [ ] `docs/.../reference/changelog.md`: same section, byte-identical from the version heading down
- [ ] `.github/release-notes/v2.7.0.md`: framing line, highlights, CHANGELOG anchor link, install block
- [ ] `CITATION.cff`: `version: 2.7.0`, `date-released: 2026-11-29`
- [ ] Gates: fmt, release clippy `-D warnings`, `cargo test`
- [ ] Commit on `dev`, push `dev`
- [ ] FF `master` to `dev`, push `master` (push-only run skips release jobs)
- [ ] Dispatch `release.yml --ref master` with `dry_run: true`; verify green
- [ ] Dispatch `release.yml --ref master` (real); **no manual tag**
- [ ] Verify `conclusion` and all 4 channels: tag `v2.7.0` at master HEAD, GitHub Release with curated body, crates.io 2.7.0, GHCR `:latest`/`:2.7.0`
- [ ] Docs site: changelog anchor `#version-270-release-on-29-november-2026` resolves
- [ ] Post-release: Zenodo DOI → `CITATION.cff` identifiers + `credits.md` (on dev); bioconda autobump; nf-core/modules bump (module + `fastq_fastqc_umitools_trimgalore` subworkflow snapshots need regenerating: #587 changes compressed md5s); methylseq can drop `--compression 2`

## Log
