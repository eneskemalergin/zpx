//! Runs the pinned Sage FASTA parser and full- or semi-specific digest without a search index.

use sage_core::enzyme::{Enzyme, EnzymeParameters};
use sage_core::fasta::Fasta;
use std::io::{self, BufWriter, Write};

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() == 1 && args[0] == "--help" {
        println!("Usage: sage-digest INPUT PROFILE MISSED MIN MAX count|tsv [semi]");
        println!("Profiles: sage:trypsin, sage:trypsin_p, sage:lysc, sage:lysc_p");
        return Ok(());
    }
    if args.len() != 6 && args.len() != 7 {
        return Err("expected INPUT PROFILE MISSED MIN MAX count|tsv [semi] (see --help)".into());
    }
    let semi = match args.get(6).map(String::as_str) {
        None => false,
        Some("semi") => true,
        Some(_) => return Err("expected semi as the optional seventh argument".into()),
    };
    let (cleave, restrict) = match args[1].as_str() {
        "sage:trypsin" => ("KR", Some('P')),
        "sage:trypsin_p" => ("KR", None),
        "sage:lysc" => ("K", Some('P')),
        "sage:lysc_p" => ("K", None),
        _ => return Err("unknown Sage profile".into()),
    };
    let missed: u8 = args[2].parse()?;
    let min_len: usize = args[3].parse()?;
    let max_len: usize = args[4].parse()?;
    if missed == u8::MAX || min_len == 0 || min_len > max_len {
        return Err("require missed <= 254 and 1 <= min <= max".into());
    }
    if args[5] != "count" && args[5] != "tsv" {
        return Err("expected count or tsv".into());
    }
    // Keep input records whose identifiers contain the decoy tag.
    let db = Fasta::parse(std::fs::read_to_string(&args[0])?, "rev_", false);
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build_global()?;
    let peptides = db.digest(&EnzymeParameters {
        missed_cleavages: missed,
        min_len,
        max_len,
        enyzme: Enzyme::new(cleave, restrict, true, semi),
    });
    let mut out = BufWriter::new(io::stdout().lock());
    if args[5] == "count" {
        writeln!(
            out,
            "records={}\tresidues={}\tpeptides={}",
            db.targets.len(),
            db.targets.iter().map(|(_, seq)| seq.len()).sum::<usize>(),
            peptides.len()
        )?;
    } else {
        writeln!(out, "identifier\tmissed\tpeptide")?;
        for peptide in peptides {
            writeln!(
                out,
                "{}\t{}\t{}",
                peptide.protein, peptide.missed_cleavages, peptide.sequence
            )?;
        }
    }
    out.flush()?;
    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("error: {err}");
        std::process::exit(1);
    }
}
