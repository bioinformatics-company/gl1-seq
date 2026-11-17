//! gl1seq: the gl1-seq engine (engine/DESIGN.md).
//!
//! Subcommands read a plan derived from verified certificates (`gsq engine-export`), the reads, the
//! minimap2 indexes and the original analysis, and write the pieces of an updated analysis that
//! equal full recomputation. Every subcommand writes a JSON report; exit status 2 means bad input,
//! 3 a failed check.

#[macro_use]
pub mod util;
pub mod alnreads;
pub mod bai;
pub mod bam;
pub mod bamout;
pub mod bgzf;
pub mod callplan;
pub mod classify;
pub mod compare;
pub mod diffreads;
pub mod deflate;
pub mod digest;
pub mod fastq;
pub mod hash;
pub mod hset;
pub mod inflate;
pub mod intervals;
pub mod json;
pub mod kmer;
pub mod merge;
pub mod mmi;
pub mod pairs;
pub mod plan;
pub mod prep;
pub mod reach;
pub mod sam;
pub mod select;
pub mod sidecar;
pub mod tiles;
pub mod vcf;
pub mod vmap;
pub mod zmap;
pub mod foot;
pub mod replay;
pub mod restore;
pub mod chain;

use util::{Args, Result};

/// The engine's version (Cargo.toml).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

const USAGE: &str = "certified reuse of read alignments and variant calls (engine/DESIGN.md)

usage: gl1seq <command> [options]

  prep            block, moved, near sets and the vanish map of an update from both minimap2 indexes
  classify        decide per read pair: reuse or re-map; stream the pairs to re-map
  tag             check minimap2's output for re-mapped pairs and tag records with pair ordinals
  original-tee    filter the original mapping: strip tie tags, keep tie bits, names and sort keys
                  (--reports-only: the reports alone, for gsq-ht5's report on an existing original)
  foot-compare    compare two footprint files pair by pair (gsq-ht5's against the original's)
  replay-dump     each pair's anchors per pass by the port of minimap2's seed merge (a test of /7)
  replay-bench    the replay alone (/7 anchors, /8 regions) on a sample of deferred pairs: times, verdicts
  sidecar-build   the ordinal sidecar of a coordinate-sorted BAM (from original-tee's keys)
  merge           merge kept old records and re-mapped records in samtools order; regions; audits
  tiles           content-defined calling tiles of a FASTA reference
  select-regions  pairs with an old record in a changed interval (the region re-mapping competitor)
  reach           per calling tile, how far outside it the caller's indel scans read the reference
  call-plan       which tiles of the new reference reuse old calls
  vcf-assemble    the final VCF from per-tile parts and reused tiles
  compare-bam     compare two BAM files record by record (in order and as multisets)
  compare-pairs   compare two BAM files read by read, any order (accuracy of inexact arms)
  diff-reads      the reads whose records differ between two BAM files, any order, named
  digest          content digests of a BAM or VCF file (exactness against a file no longer kept)
  compare-vcf     compare two VCF files record by record
  fastq-names     name fingerprints of a read set (per pair ordinal)
  fastq-sample    a keyed random subsample of read pairs (plain FASTQ)
  reads-from-bam  the pairs of an alignment (BAM and its ordinal sidecar) in the aligner's order,
                  as FASTQ: an archive needs no FASTQ files
  reads-digest    the record of the reads of two FASTQ files: their reads digest (what an alignment
                  gives back is checked by), each file's digest, how the names end (/1, /2)
  bam-restore     a BAM decoded from CRAM put back to the original BAM's bytes (the RG tag first,
                  the header text the original's) and checked against the original's digest
  inflate         decompress a gzip/BGZF file to standard output (self-test)
  version         print the version
";

fn run(argv: &[String]) -> Result<()> {
    if argv.len() < 2 {
        eprint!("gl1seq {} — {}", VERSION, USAGE);
        std::process::exit(1);
    }
    let cmd = argv[1].as_str();
    let rest = &argv[2..];
    match cmd {
        "version" | "--version" => {
            println!("gl1seq {}", VERSION);
            Ok(())
        }
        "help" | "--help" | "-h" => {
            print!("gl1seq {} — {}", VERSION, USAGE);
            Ok(())
        }
        "prep" => prep::main(&Args::parse(cmd, rest, &["no-vanish"])?),
        "classify" => classify::main(&Args::parse(cmd, rest, &["no-output", "debug-kmers", "diagnose", "no-replay-prefilter"])?),
        "tag" => sam::tag_main(&Args::parse(cmd, rest, &[])?),
        "original-tee" => sam::tee_main(&Args::parse(cmd, rest, &["reports-only"])?),
        "foot-compare" => foot::compare_main(&Args::parse(cmd, rest, &[])?),
        "replay-dump" => replay::dump_main(&Args::parse(cmd, rest, &[])?),
        "replay-bench" => replay::bench_main(&Args::parse(cmd, rest, &[])?),
        "sidecar-build" => sidecar::build_main(&Args::parse(cmd, rest, &[])?),
        "merge" => merge::main(&Args::parse(cmd, rest, &["wait-classify", "no-block-copy"])?),
        "tiles" => tiles::main(&Args::parse(cmd, rest, &[])?),
        "select-regions" => select::main(&Args::parse(cmd, rest, &[])?),
        "reach" => reach::main(&Args::parse(cmd, rest, &[])?),
        "call-plan" => callplan::main(&Args::parse(cmd, rest, &[])?),
        "vcf-assemble" => vcf::assemble_main(&Args::parse(cmd, rest, &[])?),
        "compare-bam" => compare::bam_main(&Args::parse(cmd, rest, &[])?),
        "compare-pairs" => pairs::main(&Args::parse(cmd, rest, &[])?),
        "diff-reads" => diffreads::main(&Args::parse(cmd, rest, &[])?),
        "digest" => digest::main(&Args::parse(cmd, rest, &[])?),
        "compare-vcf" => vcf::compare_main(&Args::parse(cmd, rest, &[])?),
        "fastq-names" => fastq::names_main(&Args::parse(cmd, rest, &[])?),
        "fastq-sample" => fastq::sample_main(&Args::parse(cmd, rest, &[])?),
        "reads-from-bam" => alnreads::from_bam_main(&Args::parse(cmd, rest, &[])?),
        "reads-digest" => alnreads::digest_main(&Args::parse(cmd, rest, &[])?),
        "bam-restore" => restore::main(&Args::parse(cmd, rest, &["check-only"])?),
        "debug-candidates" => {
            // candidate minimizer hashes of each line of standard input (for checking against
            // minimap2's mm_sketch; engine/tests/sketch_check.py)
            let a = Args::parse(cmd, rest, &[])?;
            let k: usize = a.num("k", 21)?;
            let w: usize = a.num("w", 11)?;
            a.finish()?;
            let mut sk = kmer::Sketcher::new(k, w);
            let stdin = std::io::stdin();
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            let mut v = Vec::new();
            for line in std::io::BufRead::split(stdin.lock(), b'\n') {
                let line = line?;
                v.clear();
                sk.candidates(&line, &mut v);
                let s: Vec<String> = v.iter().map(|x| x.to_string()).collect();
                std::io::Write::write_all(&mut out, s.join(" ").as_bytes())?;
                std::io::Write::write_all(&mut out, b"\n")?;
            }
            std::io::Write::flush(&mut out)?;
            Ok(())
        }
        "inflate" => {
            let a = Args::parse(cmd, rest, &[])?;
            let threads = util::threads(&a)?;
            a.finish()?;
            let path = a.pos.first().cloned().unwrap_or_else(|| "-".to_string());
            let mut s = bgzf::Stream::open_opts(&path, threads, false)?;
            let mut out = std::io::BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
            while let Some(c) = s.next_chunk()? {
                std::io::Write::write_all(&mut out, &c)?;
            }
            std::io::Write::flush(&mut out)?;
            s.finish()
        }
        _ => {
            eprint!("gl1seq {} — {}", VERSION, USAGE);
            Err(util::Error::new(format!("unknown command {}", cmd)))
        }
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    if let Err(e) = run(&argv) {
        eprintln!("gl1seq: {}", e);
        std::process::exit(e.code);
    }
}
