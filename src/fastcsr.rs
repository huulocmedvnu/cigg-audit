//! Parallel CSR reader for h5ad. Chunk locations are collected in one H5Dchunk_iter pass (HDF5 >= 1.14);
//! chunks are read with pread and inflated in parallel (libdeflater). Layouts other than deflate/shuffle
//! chunked storage are read through HDF5.
use anyhow::{anyhow, bail, Result};
use rayon::prelude::*;
use std::os::unix::fs::FileExt;

pub type Chunk = (usize, Vec<usize>, Vec<u32>, Vec<f32>);

#[derive(Clone, Copy)]
enum Elem {
    F32,
    F64,
    I32,
    I64,
    U32,
    U64,
}
struct Table {
    elem: Elem,
    esize: usize,
    celems: usize,
    len: usize,
    pipeline: Vec<bool>,       // write order: true shuffle, false deflate
    loc: Vec<(u64, u64, u32)>, // per chunk: address, stored size, filter mask
}

#[cfg(feature = "h5_114")]
unsafe extern "C" fn cb(
    off: *const hdf5_sys::h5::hsize_t,
    mask: std::os::raw::c_uint,
    addr: hdf5_sys::h5::haddr_t,
    size: hdf5_sys::h5::hsize_t,
    data: *mut std::os::raw::c_void,
) -> std::os::raw::c_int {
    let v = &mut *(data as *mut Vec<(u64, u64, u64, u32)>);
    // HDF5 integer typedefs differ between platforms; the casts are no-ops only on some targets
    #[allow(clippy::unnecessary_cast)]
    v.push((*off as u64, addr as u64, size as u64, mask as u32));
    0
}

impl Table {
    fn open(ds: &hdf5::Dataset) -> Result<Table> {
        use hdf5::filters::Filter;
        use hdf5::types::{FloatSize, IntSize, TypeDescriptor};
        let elem = match ds.dtype()?.to_descriptor()? {
            TypeDescriptor::Float(FloatSize::U4) => Elem::F32,
            TypeDescriptor::Float(FloatSize::U8) => Elem::F64,
            TypeDescriptor::Integer(IntSize::U4) => Elem::I32,
            TypeDescriptor::Integer(IntSize::U8) => Elem::I64,
            TypeDescriptor::Unsigned(IntSize::U4) => Elem::U32,
            TypeDescriptor::Unsigned(IntSize::U8) => Elem::U64,
            t => bail!("unsupported dtype {t:?}"),
        };
        let esize = ds.dtype()?.size();
        let celems = *ds
            .chunk()
            .ok_or_else(|| anyhow!("not chunked"))?
            .first()
            .unwrap();
        let mut pipeline = Vec::new();
        for f in ds.filters() {
            match f {
                Filter::Shuffle => pipeline.push(true),
                Filter::Deflate(_) => pipeline.push(false),
                f => bail!("unsupported filter {f:?}"),
            }
        }
        let len = ds.size();
        let nch = len.div_ceil(celems);
        let loc = Self::locate_all(ds, nch, celems)?;
        Ok(Table {
            elem,
            esize,
            celems,
            len,
            pipeline,
            loc,
        })
    }
    #[cfg(feature = "h5_114")]
    fn locate_all(ds: &hdf5::Dataset, nch: usize, celems: usize) -> Result<Vec<(u64, u64, u32)>> {
        let mut v: Vec<(u64, u64, u64, u32)> = Vec::with_capacity(nch);
        let r = hdf5::sync::sync(|| unsafe {
            hdf5_sys::h5d::H5Dchunk_iter(
                ds.id(),
                hdf5_sys::h5p::H5P_DEFAULT,
                Some(cb),
                &mut v as *mut _ as *mut _,
            )
        });
        if r < 0 {
            bail!("H5Dchunk_iter failed");
        }
        let mut loc = vec![(u64::MAX, 0, 0); nch];
        for (off, addr, size, mask) in v {
            let k = off as usize / celems;
            if k < nch {
                loc[k] = (addr, size, mask);
            }
        }
        if loc.iter().any(|x| x.0 == u64::MAX) {
            bail!("missing chunks");
        }
        Ok(loc)
    }
    #[cfg(not(feature = "h5_114"))]
    fn locate_all(_: &hdf5::Dataset, _: usize, _: usize) -> Result<Vec<(u64, u64, u32)>> {
        bail!("built without HDF5 1.14")
    }
    fn chunk(&self, f: &std::fs::File, k: usize) -> Result<Vec<u8>> {
        let (addr, size, mask) = self.loc[k];
        let mut buf = vec![0u8; size as usize];
        f.read_exact_at(&mut buf, addr)?;
        let full = self.celems * self.esize;
        for (pos, &sh) in self.pipeline.iter().enumerate().rev() {
            if mask & (1 << pos) != 0 {
                continue;
            }
            buf = if sh {
                let n = buf.len() / self.esize;
                let mut o = vec![0u8; buf.len()];
                for b in 0..self.esize {
                    for i in 0..n {
                        o[i * self.esize + b] = buf[b * n + i];
                    }
                }
                o
            } else {
                let mut o = vec![0u8; full];
                let got = libdeflater::Decompressor::new()
                    .zlib_decompress(&buf, &mut o)
                    .map_err(|e| anyhow!("deflate: {e:?}"))?;
                o.truncate(got);
                o
            };
        }
        Ok(buf)
    }
    fn read<T: Send>(
        &self,
        f: &std::fs::File,
        lo: usize,
        hi: usize,
        conv: impl Fn(&[u8], Elem) -> T + Sync,
    ) -> Result<Vec<T>> {
        let hi = hi.min(self.len);
        if lo >= hi {
            return Ok(Vec::new());
        }
        let (k0, k1) = (lo / self.celems, (hi - 1) / self.celems);
        let parts: Vec<Result<Vec<T>>> = (k0..=k1)
            .into_par_iter()
            .map(|k| {
                let b = self.chunk(f, k)?;
                let base = k * self.celems;
                let (a, z) = (lo.max(base) - base, hi.min(base + self.celems) - base);
                Ok((a..z)
                    .map(|i| conv(&b[i * self.esize..(i + 1) * self.esize], self.elem))
                    .collect())
            })
            .collect();
        let mut out = Vec::with_capacity(hi - lo);
        for p in parts {
            out.extend(p?);
        }
        Ok(out)
    }
}
fn to_f32(b: &[u8], e: Elem) -> f32 {
    match e {
        Elem::F32 => f32::from_le_bytes(b.try_into().unwrap()),
        Elem::F64 => f64::from_le_bytes(b.try_into().unwrap()) as f32,
        Elem::I32 => i32::from_le_bytes(b.try_into().unwrap()) as f32,
        Elem::I64 => i64::from_le_bytes(b.try_into().unwrap()) as f32,
        Elem::U32 => u32::from_le_bytes(b.try_into().unwrap()) as f32,
        Elem::U64 => u64::from_le_bytes(b.try_into().unwrap()) as f32,
    }
}
fn to_u32(b: &[u8], e: Elem) -> u32 {
    match e {
        Elem::I32 => i32::from_le_bytes(b.try_into().unwrap()) as u32,
        Elem::I64 => i64::from_le_bytes(b.try_into().unwrap()) as u32,
        Elem::U32 => u32::from_le_bytes(b.try_into().unwrap()),
        Elem::U64 => u64::from_le_bytes(b.try_into().unwrap()) as u32,
        Elem::F32 => f32::from_le_bytes(b.try_into().unwrap()) as u32,
        Elem::F64 => f64::from_le_bytes(b.try_into().unwrap()) as u32,
    }
}

/// Streams CSR row blocks (row0, local indptr, indices, values), one block in flight.
pub fn prefetch_csr(
    path: &str,
    mpath: &str,
    indptr: std::sync::Arc<Vec<i64>>,
    ranges: Vec<(usize, usize)>,
) -> std::sync::mpsc::Receiver<Result<Chunk>> {
    let fast = (|| -> Result<(Table, Table)> {
        if std::env::var("LOY_SERIAL_READ")
            .map(|v| !v.is_empty())
            .unwrap_or(false)
        {
            bail!("serial requested");
        }
        let f = hdf5::File::open(path)?;
        let m = f.group(mpath)?;
        let (d, i) = (m.dataset("data")?, m.dataset("indices")?);
        let (td, ti) = (Table::open(&d)?, Table::open(&i)?);
        let raw = std::fs::File::open(path)?;
        let n = td.len.min(200_000);
        let sv: Vec<f32> = d.read_slice_1d::<f32, _>(0..n)?.to_vec();
        let si: Vec<u32> = i
            .read_slice_1d::<i64, _>(0..n)?
            .iter()
            .map(|&x| x as u32)
            .collect();
        if td.read(&raw, 0, n, to_f32)? != sv || ti.read(&raw, 0, n, to_u32)? != si {
            bail!("chunk table does not match HDF5 reads");
        }
        Ok((td, ti))
    })();
    let fast = match fast {
        Ok(x) => Some(x),
        Err(e) => {
            eprintln!("reading through HDF5 ({e})");
            None
        }
    };
    let (tx, rx) = std::sync::mpsc::sync_channel(2);
    let (path, mpath) = (path.to_string(), mpath.to_string());
    std::thread::spawn(move || {
        let run = || -> Result<()> {
            let raw = std::fs::File::open(&path)?;
            let h5 = hdf5::File::open(&path)?;
            let m = h5.group(&mpath)?;
            let (d, ix) = (m.dataset("data")?, m.dataset("indices")?);
            for (r0, r1) in ranges {
                let (lo, hi) = (indptr[r0] as usize, indptr[r1] as usize);
                let (i, v) = match &fast {
                    Some((td, ti)) => (
                        ti.read(&raw, lo, hi, to_u32)?,
                        td.read(&raw, lo, hi, to_f32)?,
                    ),
                    None => (
                        ix.read_slice_1d::<i64, _>(lo..hi)?
                            .iter()
                            .map(|&x| x as u32)
                            .collect(),
                        d.read_slice_1d::<f32, _>(lo..hi)?.to_vec(),
                    ),
                };
                let p: Vec<usize> = (r0..=r1).map(|r| indptr[r] as usize - lo).collect();
                if tx.send(Ok((r0, p, i, v))).is_err() {
                    break;
                }
            }
            Ok(())
        };
        if let Err(e) = run() {
            let _ = tx.send(Err(e));
        }
    });
    rx
}

/// row blocks of `chunk` rows; `every` > 1 keeps every k-th block only
pub fn row_ranges(nc: usize, chunk: usize, every: usize) -> Vec<(usize, usize)> {
    (0..nc)
        .step_by(chunk)
        .enumerate()
        .filter(|(i, _)| i % every.max(1) == 0)
        .map(|(_, r0)| (r0, (r0 + chunk).min(nc)))
        .collect()
}
