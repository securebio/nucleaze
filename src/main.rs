//! Argument parsing & validation
mod core;

use std::env;
use std::fs;
use std::io;
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Parser;
use rlimit::{Resource, setrlimit};

const ABOUT: &str = concat!(
    "Nucleaze ",
    env!("CARGO_PKG_VERSION"),
    "
Written by Jack Douglass & Evan Fields

Filter FASTA or FASTQ reads by matching k-mers against a reference.
By default, one hit is enough. Paired reads stay together.

USAGE
    nucleaze --ref <sequences> [--in <reads>] [options]
    nucleaze --binref <index> [--in <reads>] [options]
    nucleaze --indexinfo <index>

READS
    --in <file>         Read FASTA or FASTQ. Omit or use - for standard input.
    --in2 <file>        Read second mates from a separate file in the same order.
    --interinput        (-i) Read alternating mates from one input instead.
    --outm <file>       Write matches. Use .fa, .fna or .fasta for FASTA.
                        Other extensions select FASTQ.
    --outu <file>       Write nonmatches using the same format rules.
    --outm2 <file>      Write matched second mates separately.
    --outu2 <file>      Write unmatched second mates separately.
    --order             (-o) Preserve input order within each output.

    Paired output is interleaved by default. Use both --outm2 and --outu2
    with two input files to split mates. Use file paths for clean sequence
    output. stdout.fa and stdout.fq share standard output with run messages.

REFERENCE INDEX
    --ref <file>        (-r) Build an index from FASTA or FASTQ sequences.
    --saveref <file>    (-s) Save the new or modified index for later runs.
    --binref <file>     (-b) Load a saved index. With --ref, Nucleaze can
                        rebuild an incompatible primary index.
    --indexinfo <file>  Show saved index metadata and exit.

    Exact indexes with a header supply k, alphabet and strand settings.
    For older files without a header, repeat the original settings.

MATCHING
    --k <int>           (-k) Letters per k-mer. Default 21 for nucleotides.
                        Use 1 to 32 for nt. Other limits appear below.
    --canonical         (-c) Match nucleotide k-mers on either strand.
    --minhits <int>     Hits required per read (default 1). In exact mode,
                        zero means one. Either mate can meet the threshold.
    --pairhits          Sum hits across both mates before applying --minhits.
                        Has no effect on single reads. Exact mode only.
    --alphabet <name>   nt (default), wobble, aa20, murphy10 or dayhoff6.
                        Only nt supports Bloom filters.

    Wobble reads two bases and skips one. k counts two-base letters (max 16).
    Translation uses all six reading frames. k counts residues. The maximum
    is 12 for aa20, 16 for murphy10 and 21 for dayhoff6. Choose k explicitly
    when building an index with a maximum below 21.

    By default, a stop codon breaks a translated k-mer. Use aa20-stop,
    murphy10-stop or dayhoff6-stop to count all stops as one extra letter.

INDEX FILTERS (exact mode, primary index only)
    --mindistinct <int> Keep k-mers with at least this many distinct letters.
    --minentropy <bits> Keep k-mers at or above this Shannon entropy.
    --sharedwith <file> Find index k-mers that also occur in this FASTA.
    --sharedout <file>  With --sharedwith, write those k-mers as little-endian
                        u64 values and exit without processing reads.
    --subtract <file>   Remove k-mers listed by --sharedout. Use a list made
                        with the same k, alphabet and strand settings.
                        Use --saveref to keep the filtered index.

SECOND INDEX (exact mode)
    --binref2 <file>    Load a second saved index. Either index can accept
                        the read or pair. Each counts hits independently.
                        Cannot be combined with --profile.
    --k2 <int>          Second k. Required if the index has no header.
    --alphabet2 <name>  Second alphabet. Defaults to nt without a header.
    --minhits2 <int>    Second hit threshold (default 1). Zero means one.
    --pairhits2         Sum mate hits for the second index.

DIAGNOSTICS
    --profile <file>    Scan every window and write a TSV row for each read
                        with a hit, even below the threshold. See the README
                        for column definitions and memory use.
    --seqidmap <file>   With --ref, map each k-mer to the first reference
                        sequence that contains it. Write little-endian records
                        (u64 k-mer, u32 sequence number) and <file>.names.tsv,
                        then exit without processing reads.

RESOURCES
    --threads <int>     (-t) Limit worker threads. Default: all available.
    --maxmem <size>     (-m) Request an address space limit, such as 5G or
                        500M. No limit by default.
    --fpr <rate>        Use a Bloom filter for approximate nucleotide matches.
                        Zero selects exact matching (default).

    -h, --help          Show this help.
    -V, --version       Print the version.
"
);

#[derive(Parser)]
#[command(version, override_help = ABOUT)]
struct Args {
    /// Number of letters in a k-mer
    #[arg(short, long)]
    k: Option<usize>,

    /// Min number of k-mer hits to match a read
    #[arg(long)]
    minhits: Option<u8>,

    /// Max amount of threads to use
    #[arg(short, long)]
    threads: Option<usize>,

    /// Memory cap in human-readable format
    #[arg(short, long)]
    maxmem: Option<String>,

    /// FASTA/FASTQ path for reference sequences
    #[arg(short, long)]
    r#ref: Option<String>,

    /// FASTA/FASTQ path for read sequences (defaults to stdin)
    #[arg(long)]
    r#in: Option<String>,

    /// FASTA/FASTQ path for second mates
    #[arg(long)]
    in2: Option<String>,

    /// Path to store serialized reference index
    #[arg(short, long)]
    saveref: Option<String>,

    /// Binary file containing serialized ref k-mers
    #[arg(short, long)]
    binref: Option<String>,

    /// Output file of matched reads
    #[arg(long)]
    outm: Option<String>,

    /// Output file of unmatched reads
    #[arg(long)]
    outu: Option<String>,

    /// Output file for matched second mates
    #[arg(long)]
    outm2: Option<String>,

    /// Output file for unmatched second mates
    #[arg(long)]
    outu2: Option<String>,

    /// Enabling flag signals interleaved input
    #[arg(short, long)]
    interinput: bool,

    /// Enabling flag causes ordered output
    #[arg(short, long)]
    order: bool,

    /// Enabling flag uses canonical k-mers for comparison
    #[arg(short, long)]
    canonical: bool,

    /// False positive rate for bloom filter mode (0 = lossless mode)
    #[arg(long)]
    fpr: Option<f64>,

    /// Write every k-mer hit of every read to this TSV file
    #[arg(long)]
    profile: Option<String>,

    /// Write each reference k-mer with the first reference sequence containing it, then exit
    #[arg(long)]
    seqidmap: Option<String>,

    /// K-mer alphabet for the primary index
    #[arg(long)]
    alphabet: Option<String>,

    /// FASTA whose k-mers are looked up in the index; needs --sharedout
    #[arg(long)]
    sharedwith: Option<String>,

    /// Output file for --sharedwith
    #[arg(long)]
    sharedout: Option<String>,

    /// File of k-mers (as written by --sharedout) to remove from the index
    #[arg(long)]
    subtract: Option<String>,

    /// Paired input: a pair matches when both reads' k-mer hits together reach minhits
    #[arg(long)]
    pairhits: bool,

    /// Remove index k-mers with fewer different letters than this
    #[arg(long)]
    mindistinct: Option<u32>,

    /// Remove index k-mers whose letters have less entropy (bits) than this
    #[arg(long)]
    minentropy: Option<f64>,

    /// Second saved index; a read matches when either index matches it
    #[arg(long)]
    binref2: Option<String>,

    /// K-mer size of the second index
    #[arg(long)]
    k2: Option<usize>,

    /// Alphabet of the second index
    #[arg(long)]
    alphabet2: Option<String>,

    /// Min number of k-mer hits for the second index
    #[arg(long)]
    minhits2: Option<u8>,

    /// --pairhits for the second index
    #[arg(long)]
    pairhits2: bool,

    /// Print the header of a saved index, then exit
    #[arg(long)]
    indexinfo: Option<String>,
}

fn main() -> io::Result<()> {
    let start_time = Instant::now();

    let args = Args::parse();

    if let Some(path) = &args.indexinfo {
        match core::index_info(path) {
            Ok(info) => print!("{info}"),
            Err(reason) => {
                eprintln!("Error: cannot read index {path}: {reason}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    let version = env!("CARGO_PKG_VERSION");
    let user_args: Vec<String> = env::args().skip(1).collect();
    println!("Nucleaze v{} [{}]", version, user_args.join(" "));

    if let Some(maxmem_str) = &args.maxmem {
        match parse_size(maxmem_str) {
            Ok(size_bytes) => {
                let soft_limit = size_bytes;
                let hard_limit = size_bytes;
                println!("Setting memory limit to {} bytes", size_bytes);
                if let Err(e) = setrlimit(Resource::AS, soft_limit, hard_limit) {
                    eprintln!("Failed to set memory limit: {}", e);
                    std::process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("Could not parse --maxmem value: {}, exiting.", e);
                std::process::exit(1);
            }
        }
    }

    match validate_args(&args) {
        Ok(()) => {}
        Err(e) => {
            eprintln!("{}", e);
            std::process::exit(1);
        }
    }

    core::run(args, start_time)?;

    Ok(())
}

fn parse_size(input: &str) -> Result<u64, String> {
    let s = input.trim().to_uppercase();

    // Split into (number, suffix)
    let (num_str, multiplier) = match s.strip_suffix('G') {
        Some(n) => (n, 1024u64.pow(3)),
        None => match s.strip_suffix('M') {
            Some(n) => (n, 1024u64.pow(2)),
            None => match s.strip_suffix('K') {
                Some(n) => (n, 1024u64),
                None => match s.strip_suffix('B') {
                    Some(n) => (n, 1),
                    None => (s.as_str(), 1), // no unit
                },
            },
        },
    };

    num_str
        .parse::<u64>()
        .map(|n| n * multiplier)
        .map_err(|_| format!("Invalid size format: '{}'", input))
}

/// Validate command-line arguments to catch common errors early
fn validate_args(args: &Args) -> io::Result<()> {
    // Assert at least one of --ref or --binref is present
    if args.r#ref.is_none() && args.binref.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Provide --ref <sequences> or --binref <index>. Reads default to standard input.",
        ));
    }

    if args.seqidmap.is_some() && args.r#ref.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --seqidmap needs --ref <refs.fastx>",
        ));
    }

    if args.sharedwith.is_some() != args.sharedout.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --sharedwith and --sharedout must be given together",
        ));
    }

    if args.sharedwith.is_some() && args.fpr.unwrap_or_default() > 0.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --sharedwith and --sharedout need exact mode (--fpr 0)",
        ));
    }

    if (args.seqidmap.is_some() && args.sharedout.is_some())
        || ((args.seqidmap.is_some() || args.sharedout.is_some())
            && (args.profile.is_some() || args.binref2.is_some()))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Argument error: --seqidmap and --sharedout each select a separate mode and conflict with --profile and --binref2",
        ));
    }

    // Validate k-mer size (must fit in 64-bit encoding: 32 bases * 2 bits = 64 bits)
    if let Some(k) = args.k {
        if k > 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Argument error: k-mer size {} is too large. Maximum supported k-mer size is 32 \
                     (k-mers are encoded as 64-bit integers using 2 bits per base).",
                    k
                ),
            ));
        }
        if k == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: k-mer size must be at least 1",
            ));
        }
    }

    // Prevent using same file for both inputs
    if let (Some(in1), Some(in2)) = (&args.r#in, &args.in2) {
        if in1 == in2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: both inputs (--in and --in2) cannot be the same file",
            ));
        }
    }

    // Prevent using same file for matched and unmatched outputs
    if let (Some(outm), Some(outu)) = (&args.outm, &args.outu) {
        if outm == outu {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: matches (--outm) and non-matches (--outu) cannot have the same output path",
            ));
        }
    }

    // Prevent using same file for paired matched and unmatched outputs
    if let (Some(outm2), Some(outu2)) = (&args.outm2, &args.outu2) {
        if outm2 == outu2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Argument error: matches (--outm2) and non-matches (--outu2) cannot have the same output path",
            ));
        }
    }

    validate_output_paths(args)
}

fn validate_output_paths(args: &Args) -> io::Result<()> {
    let map_names = args
        .seqidmap
        .as_ref()
        .map(|path| format!("{path}.names.tsv"));
    let bloom = args.fpr.unwrap_or_default() > 0.0;
    let index_path = |path: &String| {
        if bloom {
            format!("{path}.nkb")
        } else {
            path.clone()
        }
    };
    let binref = args.binref.as_ref().map(index_path);
    let saveref = args.saveref.as_ref().map(index_path);
    let read_inputs = [
        ("--in", args.r#in.as_deref().filter(|path| *path != "-")),
        ("--in2", args.in2.as_deref()),
    ];
    let read_outputs = [
        ("--outm", args.outm.as_deref()),
        ("--outu", args.outu.as_deref()),
        ("--outm2", args.outm2.as_deref()),
        ("--outu2", args.outu2.as_deref()),
    ];

    let mut protected = vec![("--ref", args.r#ref.as_deref())];
    let mut new_outputs = Vec::new();
    if args.seqidmap.is_some() {
        new_outputs.push(("--seqidmap", args.seqidmap.as_deref()));
        new_outputs.push(("--seqidmap names file", map_names.as_deref()));
    } else {
        let save_output = ("--saveref", saveref.as_deref());
        let subtract_input = ("--subtract", args.subtract.as_deref());
        if !bloom {
            // The primary --binref is intentionally allowed to be updated in place.
            reject_path_collision(save_output, ("--ref", args.r#ref.as_deref()))?;
            reject_path_collision(save_output, subtract_input)?;
            if args.sharedout.is_some() {
                reject_path_collision(save_output, ("--sharedwith", args.sharedwith.as_deref()))?;
            } else {
                for path in read_inputs.into_iter().chain(read_outputs) {
                    reject_path_collision(save_output, path)?;
                }
            }
        }
        protected.extend([
            ("--binref", args.binref.as_deref()),
            subtract_input,
            save_output,
        ]);
        if bloom {
            protected.push(("--binref index", binref.as_deref()));
        }
        if args.sharedout.is_some() {
            protected.push(("--sharedwith", args.sharedwith.as_deref()));
            new_outputs.push(("--sharedout", args.sharedout.as_deref()));
        } else {
            protected.extend(read_inputs);
            protected.extend(read_outputs);
            let second_index = ("--binref2", args.binref2.as_deref());
            for output in read_outputs.into_iter().chain([save_output]) {
                reject_path_collision(second_index, output)?;
            }
            new_outputs.push(("--profile", args.profile.as_deref()));
        }
    }

    for output in new_outputs {
        for other in &protected {
            reject_path_collision(output, *other)?;
        }
        protected.push(output);
    }
    Ok(())
}

fn reject_path_collision(
    (left_flag, left): (&str, Option<&str>),
    (right_flag, right): (&str, Option<&str>),
) -> io::Result<()> {
    let (Some(left), Some(right)) = (left, right) else {
        return Ok(());
    };
    let (left, right) = (Path::new(left), Path::new(right));
    if paths_alias(left, right) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Argument error: {left_flag} and {right_flag} refer to the same file"),
        ));
    }
    Ok(())
}

fn paths_alias(left: &Path, right: &Path) -> bool {
    let same_inode = match (fs::metadata(left), fs::metadata(right)) {
        (Ok(left), Ok(right)) => left.dev() == right.dev() && left.ino() == right.ino(),
        _ => false,
    };
    let same_destination = resolved_destination(left)
        .zip(resolved_destination(right))
        .is_some_and(|(left, right)| left == right);
    left == right || same_inode || same_destination
}

fn resolved_destination(path: &Path) -> Option<PathBuf> {
    let mut path = path.to_path_buf();
    // A writer can create the missing target of a dangling symlink.
    for _ in 0..40 {
        if let Ok(resolved) = fs::canonicalize(&path) {
            return Some(resolved);
        }
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        if let Ok(target) = fs::read_link(&path) {
            path = parent.join(target);
        } else {
            return Some(fs::canonicalize(parent).ok()?.join(path.file_name()?));
        }
    }
    None
}
