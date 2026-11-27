use std::{io, path::PathBuf};

use kira_mmcif::{AltlocSelect, ProteinIR, ReadOptions, read_structure_with_options};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "usage: protein_ir_json STRUCTURE",
            )
        })?;
    let options = ReadOptions::strict().altloc(AltlocSelect::FirstResidue);
    let structure = read_structure_with_options(path, &options)?.structure;
    let ir = ProteinIR::try_from(&structure)?;
    serde_json::to_writer(io::stdout().lock(), &ir.exchange()?)?;
    Ok(())
}
