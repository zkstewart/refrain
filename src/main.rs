//! refrain: one genome in, one finished repeat annotation out.
use clap::Parser;
use refrain::{output, pipeline::*, seq::Genome};

/// De novo repeat annotation of a genome: transposable elements of every major class, satellites and
/// simple repeats, with a classified library, in one step.
#[derive(Parser)]
#[command(version)]
struct Args {
    /// genome FASTA (may be gzipped)
    #[arg(short, long)]
    genome: String,
    /// prefix of the output files
    #[arg(short, long)]
    output: String,
    /// threads (default: all)
    #[arg(short, long, default_value_t = 0)]
    threads: usize,
    /// additional library to annotate with (FASTA; names as id#class)
    #[arg(short, long)]
    library: Option<String>,
    /// additional profile database for classification (HMMER3 text format, e.g. REXdb)
    #[arg(long)]
    hmm: Option<String>,
    /// use this profile database in place of the built-in one (HMMER3 text format, with FILE.tsv giving the
    /// class and role of each profile, as in assets/profiles.tsv)
    #[arg(long, value_name = "FILE")]
    profiles: Option<String>,
    /// leave out families less likely than this to be genuine repeats (0-1)
    #[arg(long, default_value_t = 0.8)]
    min_confidence: f32,
    /// do not write the soft-masked genome
    #[arg(long)]
    no_masked: bool,
    /// replace existing output files
    #[arg(long)]
    force: bool,
}

fn main() {
    let a = Args::parse();
    if let Err(e) = go(a) { eprintln!("error: {e}"); std::process::exit(1); }
}

fn go(a: Args) -> Result<(), String> {
    if !a.force {
        for s in output::SUFFIXES { let p = format!("{}.{s}", a.output); if std::path::Path::new(&p).exists() { return Err(format!("{p} exists; use --force to replace earlier results")); } }
    }
    // better now than after hours
    if let Some(d) = std::path::Path::new(&a.output).parent().filter(|d| !d.as_os_str().is_empty()) { std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?; }
    // idle workers pick up further tasks while waiting inside one, so stacks can grow deep
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).stack_size(256 << 20).build_global().map_err(|e| e.to_string())?;
    let log = Log::new();
    let g = Genome::read(&a.genome)?;
    run(&g, &Config { genome: a.genome, prefix: a.output, hmm: a.hmm, profiles: a.profiles, library: a.library, masked: !a.no_masked, min_confidence: a.min_confidence }, &log)
}
