use anyhow::{Context, Result, anyhow, bail};
use memmap2::Mmap;
use std::collections::HashMap;
use std::fs::File;
use std::mem::{align_of, size_of};
use std::path::Path;

pub const BEDXP2_MAGIC: &[u8; 8] = b"BEDXP2B\0";
pub const BEDXP2_VERSION: u32 = 1;

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct FileHeader {
    pub magic: [u8; 8],
    pub version: u32,
    pub header_size: u32,
    pub bin_size: u32,
    pub reserved0: u32,
    pub n_chroms: u32,
    pub n_tracks: u32,
    pub universe_bins_total: u64,
    pub chrom_table_offset: u64,
    pub track_table_offset: u64,
    pub string_table_offset: u64,
    pub data_offset: u64,
    pub reserved1: u64,
    pub reserved2: u64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct ChromMeta {
    pub name_offset: u64,
    pub name_len: u32,
    pub chrom_id: u32,
    pub chrom_len: u64,
    pub n_bins_chr: u64,
    pub n_occupied_bins: u64,
    pub n_postings: u64,
    pub bin_keys_offset: u64,
    pub offsets_offset: u64,
    pub postings_offset: u64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct TrackMeta {
    pub name_offset: u64,
    pub name_len: u32,
    pub track_id: u32,
    pub n_bins_total: u64,
    pub n_intervals_input: u64,
    pub n_intervals_kept: u64,
    pub reserved0: u64, // exact_offset
    pub reserved1: u64, // exact_length
}

#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct Interval {
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone)]
pub struct ChromInfo {
    pub meta: ChromMeta,
    pub name: String,
}

#[derive(Debug, Clone)]
pub struct TrackInfo {
    pub meta: TrackMeta,
    pub name: String,
}

#[derive(Debug, Clone, Copy)]
pub struct ChromBinIndex<'a> {
    pub bin_keys: &'a [u32],
    pub offsets: &'a [u64],
    pub postings: &'a [u32],
}

#[derive(Debug, Clone, Copy)]
pub struct ExactChromLoc {
    pub offset: usize,
    pub n_intervals: usize,
}

pub struct Bedxp2Reader {
    mmap: Mmap,
    pub header: FileHeader,
    pub chroms: Vec<ChromInfo>,
    pub tracks: Vec<TrackInfo>,
    chrom_name_to_id: HashMap<String, usize>,
    exact_index: Vec<Vec<Option<ExactChromLoc>>>, // [track][chrom]
}

impl Bedxp2Reader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(&path)
            .with_context(|| format!("Failed to open BEDXP2 file: {}", path.as_ref().display()))?;
        let mmap = unsafe { Mmap::map(&file) }
            .with_context(|| format!("Failed to mmap BEDXP2 file: {}", path.as_ref().display()))?;

        if mmap.len() < size_of::<FileHeader>() {
            bail!("File too small to contain BEDXP2 header");
        }

        let header: FileHeader = read_pod::<FileHeader>(&mmap, 0)?;

        if &header.magic != BEDXP2_MAGIC {
            bail!("Invalid BEDXP2 magic");
        }
        if header.version != BEDXP2_VERSION {
            bail!(
                "Unsupported BEDXP2 version: got {}, expected {}",
                header.version,
                BEDXP2_VERSION
            );
        }
        if header.header_size as usize != size_of::<FileHeader>() {
            bail!(
                "Header size mismatch: file says {}, Rust struct is {}",
                header.header_size,
                size_of::<FileHeader>()
            );
        }

        let chrom_meta = read_pod_slice::<ChromMeta>(
            &mmap,
            header.chrom_table_offset as usize,
            header.n_chroms as usize,
        )?;

        let track_meta = read_pod_slice::<TrackMeta>(
            &mmap,
            header.track_table_offset as usize,
            header.n_tracks as usize,
        )?;

        let mut chroms = Vec::with_capacity(chrom_meta.len());
        let mut chrom_name_to_id = HashMap::with_capacity(chrom_meta.len());

        for (i, meta) in chrom_meta.iter().enumerate() {
            if meta.chrom_id as usize != i {
                bail!(
                    "Chromosome table out of order: chrom_id={} at index={}",
                    meta.chrom_id,
                    i
                );
            }

            let name = read_string(
                &mmap,
                header.string_table_offset as usize,
                meta.name_offset as usize,
                meta.name_len as usize,
            )?;

            chrom_name_to_id.insert(name.clone(), i);
            chroms.push(ChromInfo { meta: *meta, name });
        }

        let mut tracks = Vec::with_capacity(track_meta.len());
        for (i, meta) in track_meta.iter().enumerate() {
            if meta.track_id as usize != i {
                bail!(
                    "Track table out of order: track_id={} at index={}",
                    meta.track_id,
                    i
                );
            }

            let name = read_string(
                &mmap,
                header.string_table_offset as usize,
                meta.name_offset as usize,
                meta.name_len as usize,
            )?;

            tracks.push(TrackInfo { meta: *meta, name });
        }

        let exact_index = build_exact_index(&mmap, &tracks, chroms.len())?;

        Ok(Self {
            mmap,
            header,
            chroms,
            tracks,
            chrom_name_to_id,
            exact_index,
        })
    }

    pub fn bin_size(&self) -> u32 {
        self.header.bin_size
    }

    pub fn n_tracks(&self) -> usize {
        self.header.n_tracks as usize
    }

    pub fn n_chroms(&self) -> usize {
        self.header.n_chroms as usize
    }

    pub fn universe_bins_total(&self) -> u64 {
        self.header.universe_bins_total
    }

    pub fn chrom_id(&self, chrom_name: &str) -> Option<usize> {
        self.chrom_name_to_id.get(chrom_name).copied()
    }

    pub fn chrom_name(&self, chrom_id: usize) -> Option<&str> {
        self.chroms.get(chrom_id).map(|c| c.name.as_str())
    }

    pub fn chrom_len(&self, chrom_id: usize) -> Option<u64> {
        self.chroms.get(chrom_id).map(|c| c.meta.chrom_len)
    }

    pub fn track_name(&self, track_id: usize) -> Option<&str> {
        self.tracks.get(track_id).map(|t| t.name.as_str())
    }

    pub fn track_bins_total(&self, track_id: usize) -> Option<u64> {
        self.tracks.get(track_id).map(|t| t.meta.n_bins_total)
    }

    pub fn track_exact_offset(&self, track_id: usize) -> Option<u64> {
        self.tracks.get(track_id).map(|t| t.meta.reserved0)
    }

    pub fn track_exact_length(&self, track_id: usize) -> Option<u64> {
        self.tracks.get(track_id).map(|t| t.meta.reserved1)
    }

    pub fn get_chrom_index(&self, chrom_id: usize) -> Result<ChromBinIndex<'_>> {
        let chrom = self
            .chroms
            .get(chrom_id)
            .ok_or_else(|| anyhow!("Invalid chromosome id: {}", chrom_id))?;

        let meta = chrom.meta;

        let bin_keys = read_pod_slice_ref::<u32>(
            &self.mmap,
            meta.bin_keys_offset as usize,
            meta.n_occupied_bins as usize,
        )?;

        let offsets = read_pod_slice_ref::<u64>(
            &self.mmap,
            meta.offsets_offset as usize,
            meta.n_occupied_bins as usize + 1,
        )?;

        let postings = read_pod_slice_ref::<u32>(
            &self.mmap,
            meta.postings_offset as usize,
            meta.n_postings as usize,
        )?;

        Ok(ChromBinIndex {
            bin_keys,
            offsets,
            postings,
        })
    }

    pub fn get_track_exact_intervals_for_chrom<'a>(
        &'a self,
        track_id: usize,
        chrom_id: usize,
    ) -> Result<&'a [Interval]> {
        let loc = self
            .exact_index
            .get(track_id)
            .and_then(|v| v.get(chrom_id))
            .and_then(|x| *x);

        let Some(loc) = loc else {
            return Ok(&[]);
        };

        let byte_len = loc
            .n_intervals
            .checked_mul(size_of::<Interval>())
            .ok_or_else(|| anyhow!("Interval slice size overflow"))?;

        let end = loc
            .offset
            .checked_add(byte_len)
            .ok_or_else(|| anyhow!("Interval slice offset overflow"))?;

        if end > self.mmap.len() {
            bail!("Exact interval slice out of bounds");
        }

        let ptr = unsafe { self.mmap.as_ptr().add(loc.offset) };

        if (ptr as usize) % align_of::<Interval>() != 0 {
            bail!("Unaligned Interval slice in mmap");
        }

        let slice = unsafe { std::slice::from_raw_parts(ptr as *const Interval, loc.n_intervals) };
        Ok(slice)
    }
}

fn build_exact_index(
    mmap: &Mmap,
    tracks: &[TrackInfo],
    n_chroms: usize,
) -> Result<Vec<Vec<Option<ExactChromLoc>>>> {
    let mut index = vec![vec![None; n_chroms]; tracks.len()];

    for (track_id, track) in tracks.iter().enumerate() {
        let exact_offset = track.meta.reserved0 as usize;
        let exact_length = track.meta.reserved1 as usize;

        if exact_length == 0 {
            continue;
        }

        let exact_end = exact_offset
            .checked_add(exact_length)
            .ok_or_else(|| anyhow!("Exact interval block overflow"))?;

        if exact_end > mmap.len() {
            bail!("Exact interval block out of bounds for track {}", track_id);
        }

        let mut pos = exact_offset;
        let n_chroms_present = read_u32(mmap, &mut pos)? as usize;

        for _ in 0..n_chroms_present {
            let chrom_id = read_u32(mmap, &mut pos)? as usize;
            let n_intervals = read_u32(mmap, &mut pos)? as usize;

            if chrom_id >= n_chroms {
                bail!(
                    "Invalid chrom_id {} in exact block for track {}",
                    chrom_id,
                    track_id
                );
            }

            let data_offset = pos;
            let bytes = n_intervals
                .checked_mul(size_of::<Interval>())
                .ok_or_else(|| anyhow!("Interval byte count overflow"))?;

            let data_end = data_offset
                .checked_add(bytes)
                .ok_or_else(|| anyhow!("Interval block overflow"))?;

            if data_end > exact_end {
                bail!("Truncated exact interval block for track {}", track_id);
            }

            index[track_id][chrom_id] = Some(ExactChromLoc {
                offset: data_offset,
                n_intervals,
            });

            pos = data_end;
        }
    }

    Ok(index)
}

fn read_string(
    mmap: &Mmap,
    string_table_offset: usize,
    rel_offset: usize,
    len: usize,
) -> Result<String> {
    let start = string_table_offset
        .checked_add(rel_offset)
        .ok_or_else(|| anyhow!("String offset overflow"))?;
    let end = start
        .checked_add(len)
        .ok_or_else(|| anyhow!("String length overflow"))?;

    if end > mmap.len() {
        bail!("String out of bounds");
    }

    let s = std::str::from_utf8(&mmap[start..end]).context("Invalid UTF-8 in string table")?;
    Ok(s.to_string())
}

fn read_u32(mmap: &Mmap, pos: &mut usize) -> Result<u32> {
    let end = pos
        .checked_add(4)
        .ok_or_else(|| anyhow!("u32 read overflow"))?;
    if end > mmap.len() {
        bail!("u32 read out of bounds");
    }

    let bytes = &mmap[*pos..end];
    *pos = end;

    Ok(u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]))
}

fn read_pod<T: Copy>(mmap: &Mmap, offset: usize) -> Result<T> {
    let size = size_of::<T>();
    let end = offset
        .checked_add(size)
        .ok_or_else(|| anyhow!("Offset overflow"))?;

    if end > mmap.len() {
        bail!("Out-of-bounds read");
    }

    let align = align_of::<T>();
    let ptr = unsafe { mmap.as_ptr().add(offset) };

    if (ptr as usize) % align == 0 {
        let value = unsafe { *(ptr as *const T) };
        Ok(value)
    } else {
        let value = unsafe { std::ptr::read_unaligned(ptr as *const T) };
        Ok(value)
    }
}

fn read_pod_slice<T: Copy>(mmap: &Mmap, offset: usize, n: usize) -> Result<Vec<T>> {
    let elem_size = size_of::<T>();
    let bytes = n
        .checked_mul(elem_size)
        .ok_or_else(|| anyhow!("Slice byte size overflow"))?;
    let end = offset
        .checked_add(bytes)
        .ok_or_else(|| anyhow!("Slice offset overflow"))?;

    if end > mmap.len() {
        bail!("Out-of-bounds slice read");
    }

    let align = align_of::<T>();
    let ptr = unsafe { mmap.as_ptr().add(offset) };

    let mut out = Vec::with_capacity(n);

    if (ptr as usize) % align == 0 {
        let slice = unsafe { std::slice::from_raw_parts(ptr as *const T, n) };
        out.extend_from_slice(slice);
    } else {
        for i in 0..n {
            let item_ptr = unsafe { ptr.add(i * elem_size) as *const T };
            let item = unsafe { std::ptr::read_unaligned(item_ptr) };
            out.push(item);
        }
    }

    Ok(out)
}

fn read_pod_slice_ref<'a, T>(mmap: &'a Mmap, offset: usize, n: usize) -> Result<&'a [T]> {
    let elem_size = size_of::<T>();
    let bytes = n
        .checked_mul(elem_size)
        .ok_or_else(|| anyhow!("Slice byte size overflow"))?;
    let end = offset
        .checked_add(bytes)
        .ok_or_else(|| anyhow!("Slice offset overflow"))?;

    if end > mmap.len() {
        bail!("Out-of-bounds slice ref");
    }

    let align = align_of::<T>();
    let ptr = unsafe { mmap.as_ptr().add(offset) };

    if (ptr as usize) % align != 0 {
        bail!("Unaligned slice in BEDXP2 mmap; builder should write aligned blocks");
    }

    let slice = unsafe { std::slice::from_raw_parts(ptr as *const T, n) };
    Ok(slice)
}
