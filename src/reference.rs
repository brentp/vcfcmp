//! Indexed reference FASTA access. Each contig is loaded into memory once (uppercased) and then
//! sliced directly, instead of issuing many small `faidx` fetches per variant.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result, bail};
use rust_htslib::faidx;

pub struct Reference {
    reader: faidx::Reader,
    /// Contig name -> length, from the `.fai` index.
    lengths: HashMap<String, u64>,
}

impl Reference {
    pub fn open(path: &Path) -> Result<Self> {
        if !path.exists() {
            bail!("Reference FASTA file does not exist: {:?}", path);
        }
        let reader = faidx::Reader::from_path(path)
            .with_context(|| format!("Failed to open indexed FASTA {:?}", path))?;
        let mut lengths = HashMap::new();
        for i in 0..reader.n_seqs() {
            if let Ok(name) = reader.seq_name(i as i32) {
                let len = reader.fetch_seq_len(&name);
                lengths.insert(name, len);
            }
        }
        Ok(Self { reader, lengths })
    }

    pub fn contig_len(&self, chrom: &str) -> Option<u64> {
        self.lengths.get(chrom).copied()
    }

    /// Load the full uppercased sequence of `chrom`, or `None` if it is not in the FASTA.
    pub fn load(&self, chrom: &str) -> Result<Option<Vec<u8>>> {
        // Checking the name first matters: rust-htslib's `fetch_seq` does not handle the NULL
        // pointer htslib returns for an unknown contig.
        let Some(len) = self.contig_len(chrom) else {
            return Ok(None);
        };
        if len == 0 {
            return Ok(Some(Vec::new()));
        }
        // rust-htslib faidx::Reader::fetch_seq uses 0-based inclusive start..=end.
        let mut seq = self
            .reader
            .fetch_seq(chrom, 0, (len - 1) as usize)
            .with_context(|| format!("Failed to fetch contig '{chrom}' from reference FASTA"))?;
        if seq.len() as u64 != len {
            bail!(
                "Reference FASTA returned {} bases for contig '{chrom}' (expected {len})",
                seq.len()
            );
        }
        seq.make_ascii_uppercase();
        Ok(Some(seq))
    }
}
