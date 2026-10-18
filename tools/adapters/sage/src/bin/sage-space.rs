//! Builds Sage's peptide database without its fragment index: the work `zpx space` does.
//!
//! The input is the `database` object of a Sage configuration, `fasta` included. The build runs
//! on one thread, as `zpx` does. Sage reads the whole FASTA, digests every protein, places
//! static and variable modifications, keeps peptides in the mass window, makes reversed decoys,
//! drops decoys equal to a target, and deduplicates; the fragment index that a search adds is
//! not built.

use sage_core::database::Builder;
use sage_core::fasta::Fasta;
use std::io::{BufWriter, Write};

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() == 1 && args[0] == "--help" {
        println!("Usage: sage-space DATABASE.json count|tsv");
        println!("count writes peptides, targets, and decoys; tsv writes one row per peptide:");
        println!("label (1 target, -1 decoy), peptidoform, f32 mass, protein count, proteins.");
        return Ok(());
    }
    if args.len() != 2 || (args[1] != "count" && args[1] != "tsv") {
        return Err("expected DATABASE.json count|tsv (see --help)".into());
    }
    let builder: Builder = serde_json::from_str(&std::fs::read_to_string(&args[0])?)?;
    rayon::ThreadPoolBuilder::new().num_threads(1).build_global()?;
    let params = builder.make_parameters();
    // As sage-cli does: read the whole file, then parse.
    let contents = std::fs::read_to_string(&params.fasta)?;
    let fasta = Fasta::parse(contents, params.decoy_tag.as_str(), params.generate_decoys);
    let peptides = params.digest(&fasta);
    let mut out = BufWriter::new(std::io::stdout().lock());
    if args[1] == "count" {
        let targets = peptides.iter().filter(|p| !p.decoy).count();
        writeln!(out, "peptides={}\ttargets={}\tdecoys={}", peptides.len(), targets, peptides.len() - targets)?;
    } else {
        for p in &peptides {
            let names: Vec<&str> = p.proteins.iter().map(|n| n.as_str()).collect();
            writeln!(out, "{}\t{}\t{}\t{}\t{}", p.label(), p, p.monoisotopic, p.proteins.len(), names.join(";"))?;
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
