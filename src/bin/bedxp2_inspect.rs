use std::env;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::mem::size_of;

use anyhow::{Result, bail};

#[repr(C)]
#[derive(Debug, Clone, Copy)]
struct FileHeader {
    magic: [u8; 8],
    version: u32,
    header_size: u32,
    bin_size: u32,
    reserved0: u32,
    n_chroms: u32,
    n_tracks: u32,
    universe_bins_total: u64,
    chrom_table_offset: u64,
    track_table_offset: u64,
    string_table_offset: u64,
    data_offset: u64,
    reserved1: u64,
    reserved2: u64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
struct ChromMeta {
    name_offset: u64,
    name_len: u32,
    chrom_id: u32,
    chrom_len: u64,
    n_bins_chr: u64,
    n_occupied_bins: u64,
    n_postings: u64,
    bin_keys_offset: u64,
    offsets_offset: u64,
    postings_offset: u64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
struct TrackMeta {
    name_offset: u64,
    name_len: u32,
    track_id: u32,
    n_bins_total: u64,
    n_intervals_input: u64,
    n_intervals_kept: u64,
    reserved0: u64,
    reserved1: u64,
}

fn read_struct<T: Copy>(file: &mut File) -> Result<T> {
    let mut buf = vec![0u8; size_of::<T>()];
    file.read_exact(&mut buf)?;
    let ptr = buf.as_ptr() as *const T;
    Ok(unsafe { *ptr })
}

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();

    if args.len() == 2 && matches!(args[1].as_str(), "-h" | "--help") {
        println!("Inspect a PeakSig BEDXP2 database");
        println!();
        println!("Usage:");
        println!("  bedxp2_inspect <database.bedxp2>");
        return Ok(());
    }
    if args.len() == 2 && matches!(args[1].as_str(), "-V" | "--version") {
        println!("bedxp2_inspect {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    if args.len() != 2 {
        println!("Usage:");
        println!("  bedxp2_inspect <database.bedxp2>");
        std::process::exit(1);
    }

    let path = &args[1];
    let mut file = File::open(path)?;

    let file_size = file.metadata()?.len();

    println!("FILE: {}", path);
    println!("SIZE: {} bytes", file_size);
    println!();

    let header: FileHeader = read_struct(&mut file)?;

    if &header.magic != b"BEDXP2B\0" {
        bail!("Not a BEDXP2 file");
    }

    println!("HEADER");
    println!("----------------------------------");
    println!("version              : {}", header.version);
    println!("bin_size             : {}", header.bin_size);
    println!("n_chroms             : {}", header.n_chroms);
    println!("n_tracks             : {}", header.n_tracks);
    println!("universe_bins_total  : {}", header.universe_bins_total);
    println!();

    println!("OFFSETS");
    println!("----------------------------------");
    println!("chrom_table_offset   : {}", header.chrom_table_offset);
    println!("track_table_offset   : {}", header.track_table_offset);
    println!("string_table_offset  : {}", header.string_table_offset);
    println!("data_offset          : {}", header.data_offset);
    println!();

    println!("CHROMOSOMES");
    println!("----------------------------------");

    file.seek(SeekFrom::Start(header.chrom_table_offset))?;

    for i in 0..header.n_chroms {
        let chrom: ChromMeta = read_struct(&mut file)?;

        println!("chr {}", i);
        println!("  chrom_len       : {}", chrom.chrom_len);
        println!("  n_bins_chr      : {}", chrom.n_bins_chr);
        println!("  occupied_bins   : {}", chrom.n_occupied_bins);
        println!("  postings        : {}", chrom.n_postings);
        println!("  bin_keys_offset : {}", chrom.bin_keys_offset);
        println!("  offsets_offset  : {}", chrom.offsets_offset);
        println!("  postings_offset : {}", chrom.postings_offset);
        println!();
    }

    println!("TRACKS");
    println!("----------------------------------");

    file.seek(SeekFrom::Start(header.track_table_offset))?;

    for _ in 0..header.n_tracks {
        let track: TrackMeta = read_struct(&mut file)?;

        println!(
            "track {:6}  bins {:8}  intervals {}",
            track.track_id, track.n_bins_total, track.n_intervals_kept
        );
    }

    println!();

    Ok(())
}
