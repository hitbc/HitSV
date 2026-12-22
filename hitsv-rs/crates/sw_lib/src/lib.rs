//! Safe adapter to the bundled sw_lib ABI. Each worker owns its workspace.
use std::{ffi::c_void, ptr::NonNull};
unsafe extern "C" {
    fn sw_new() -> *mut c_void;
    fn sw_free(w: *mut c_void);
    fn sw_detect() -> bool;
    fn sw_valid(p: &[i32; 6]) -> bool;
    fn sw_gap(p: &[i32; 6], n: usize) -> i32;
    fn sw_run(
        w: *mut c_void,
        q: *const u8,
        n: usize,
        t: *const u8,
        m: usize,
        p: &[i32; 6],
        rad: usize,
        z: u32,
        mode: u8,
        limit: usize,
        meta: &mut [i64; 5],
        out: *mut u32,
        cap: usize,
        status: &mut [u8; 512],
    ) -> bool;
}
#[derive(Debug)]
pub struct Error(String);
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Error {}
pub const NT4: [u8; 256] = {
    let mut codes = [4; 256];
    let mut b = 0;
    while b < 256 {
        codes[b] = match b as u8 {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        };
        b += 1;
    }
    codes
};
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Scoring([i32; 6]);
impl Scoring {
    pub fn try_new(a: i32, b: i32, c: i32, d: i32, e: i32, f: i32) -> Result<Self, Error> {
        let p = [a, b, c, d, e, f];
        if unsafe { sw_valid(&p) } {
            Ok(Self(p))
        } else {
            Err(Error("Invalid scoring parameters".into()))
        }
    }
    pub fn parameters(self) -> [i32; 6] {
        self.0
    }
    pub fn gap(self, n: usize) -> i32 {
        unsafe { sw_gap(&self.0, n) }
    }
}
pub enum Profile {
    Asm5,
    Asm10,
    Asm20,
}
impl From<Profile> for Scoring {
    fn from(profile: Profile) -> Self {
        Self(match profile {
            Profile::Asm5 => [1, 19, 39, 3, 81, 1],
            Profile::Asm10 => [1, 9, 16, 2, 41, 1],
            Profile::Asm20 => [1, 4, 6, 2, 26, 1],
        })
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopReason {
    Completed,
    ZDrop,
    BandExhausted,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Output {
    ScoreOnly = 0,
    Cigar = 1,
    Eqx = 2,
}
#[derive(Clone, Copy)]
pub struct ScoredOptions {
    pub scoring: Scoring,
    pub radius: Option<usize>,
    pub zdrop: Option<u16>,
    pub output: Output,
}
pub struct ResourceLimits(usize);
impl ResourceLimits {
    pub fn new(bytes: usize) -> Self {
        Self(bytes)
    }
}
#[derive(Debug)]
pub struct Hit {
    pub score: i32,
    pub query_end: usize,
    pub target_end: usize,
    pub cigar: Option<Vec<u32>>,
}
#[derive(Debug, Clone, Copy)]
pub struct Point {
    pub score: i32,
}
#[derive(Debug, Clone, Copy)]
pub struct Stats {
    pub mqe: Option<Point>,
}
#[derive(Debug)]
pub struct ScoredResult {
    pub hit: Hit,
    pub stats: Option<Stats>,
    pub stop_reason: StopReason,
}
#[derive(Clone, Copy)]
pub struct Backend(());
impl Backend {
    pub fn detect() -> Result<Self, Error> {
        if unsafe { sw_detect() } {
            Ok(Self(()))
        } else {
            Err(Error("Unsupported CPU for sw_lib".into()))
        }
    }
}
pub struct Workspace(NonNull<c_void>);
// The handle owns only its buffers. Access requires exclusive &mut self.
unsafe impl Send for Workspace {}
impl Default for Workspace {
    fn default() -> Self {
        Self(NonNull::new(unsafe { sw_new() }).expect("sw_lib allocation"))
    }
}
impl Drop for Workspace {
    fn drop(&mut self) {
        unsafe { sw_free(self.0.as_ptr()) }
    }
}
impl Workspace {
    pub fn run_with_limits(
        &mut self,
        q: &[u8],
        t: &[u8],
        _: Backend,
        o: ScoredOptions,
        limit: ResourceLimits,
    ) -> Result<ScoredResult, Error> {
        let trace = o.output != Output::ScoreOnly;
        let mut cigar = Vec::<u32>::new();
        if trace {
            cigar
                .try_reserve_exact(q.len().saturating_add(t.len()))
                .map_err(|e| Error(e.to_string()))?;
        }
        let mut meta = [0; 5];
        let mut status = [0; 512];
        // Inputs live through the call. The library checks capacity before copying
        // CIGAR words and retains no references to the caller's buffers.
        let ok = unsafe {
            sw_run(
                self.0.as_ptr(),
                q.as_ptr(),
                q.len(),
                t.as_ptr(),
                t.len(),
                &o.scoring.0,
                o.radius.unwrap_or(usize::MAX),
                o.zdrop.map_or(u32::MAX, u32::from),
                o.output as u8,
                limit.0,
                &mut meta,
                cigar.as_mut_ptr(),
                cigar.capacity(),
                &mut status,
            )
        };
        if !ok {
            let end = status.iter().position(|&b| b == 0).unwrap_or(status.len());
            return Err(Error(if end == 0 {
                "sw_lib output buffer too small".into()
            } else {
                String::from_utf8_lossy(&status[..end]).into_owned()
            }));
        }
        // On success the first eight status bytes hold the initialized word count.
        let len = u64::from_le_bytes(status[..8].try_into().unwrap()) as usize;
        if len > cigar.capacity() {
            return Err(Error("Invalid CIGAR length".into()));
        }
        unsafe { cigar.set_len(len) }
        let [score, qend, tend, mqe, stop] = meta;
        Ok(ScoredResult {
            hit: Hit {
                score: score as i32,
                query_end: qend as usize,
                target_end: tend as usize,
                cigar: trace.then_some(cigar),
            },
            stats: Some(Stats {
                mqe: (mqe != i64::MIN).then_some(Point { score: mqe as i32 }),
            }),
            stop_reason: match stop {
                0 => StopReason::Completed,
                1 => StopReason::ZDrop,
                _ => StopReason::BandExhausted,
            },
        })
    }
}
pub mod cigar {
    pub fn text(words: &[u32]) -> String {
        words
            .iter()
            .map(|&w| format!("{}{}", w >> 4, b"MIDNSHP=XB"[(w & 15) as usize] as char))
            .collect()
    }
}
