//! Viewport queries run outside the egui thread. Only the newest generation may publish.
//!
//! Includes a bounded O(1) `Arc`-backed LRU cache for reference slices and per-track
//! windows plus a low-priority background prefetcher so switching back and forth across
//! multiple BLAT hit loci (even across chromosomes) is instantaneous and flicker-free.
use crate::core::{genome::ReferenceGenome, locus::GenomicLocus};
use crate::formats::{
    Track, TrackCache, TrackKind, TrackSource,
    alignment::{ReadFilter, ReadWindow},
};
use crossbeam_channel::{Receiver, Sender, bounded};
use std::{
    collections::{HashMap, VecDeque},
    hash::Hash,
    sync::{
        Arc, Mutex, OnceLock,
        atomic::{AtomicBool, Ordering},
    },
};

const REF_CACHE_CAP: usize = 32;
const TRACK_CACHE_CAP: usize = 160;

/// Small bounded O(1)-lookup LRU cache keyed by hashable keys.
struct LruCache<K, V> {
    cap: usize,
    tick: u64,
    map: HashMap<K, (u64, V)>,
}

impl<K: Eq + Hash, V> LruCache<K, V> {
    fn new(cap: usize) -> Self {
        Self {
            cap: cap.max(1),
            tick: 0,
            map: HashMap::with_capacity(cap),
        }
    }

    fn get(&mut self, key: &K) -> Option<&V> {
        self.tick += 1;
        let t = self.tick;
        let entry = self.map.get_mut(key)?;
        entry.0 = t;
        Some(&entry.1)
    }

    fn contains(&self, key: &K) -> bool {
        self.map.contains_key(key)
    }

    fn insert(&mut self, key: K, value: V) {
        self.tick += 1;
        let t = self.tick;
        if !self.map.contains_key(&key) && self.map.len() >= self.cap {
            let min_stamp = self
                .map
                .values()
                .map(|(stamp, _)| *stamp)
                .min()
                .unwrap_or(0);
            let mut removed = false;
            self.map.retain(|_, (stamp, _)| {
                if !removed && *stamp == min_stamp {
                    removed = true;
                    false
                } else {
                    true
                }
            });
        }
        self.map.insert(key, (t, value));
    }

    fn clear(&mut self) {
        self.map.clear();
    }
}

#[derive(Clone, PartialEq, Eq, Hash)]
struct RefCacheKey {
    genome_ptr: usize,
    locus: GenomicLocus,
}

#[derive(Clone, PartialEq, Eq, Hash)]
struct TrackCacheKey {
    genome_ptr: usize,
    track_id: u64,
    source_ptr: usize,
    locus: GenomicLocus,
    filter: ReadFilter,
    /// Only signal tracks depend on pixel bin count; other tracks normalize to 0.
    pixels: usize,
}

fn make_track_key(
    genome: &Arc<ReferenceGenome>,
    t: &Track,
    locus: &GenomicLocus,
    pixels: usize,
) -> TrackCacheKey {
    TrackCacheKey {
        genome_ptr: Arc::as_ptr(genome) as usize,
        track_id: t.id,
        source_ptr: Arc::as_ptr(&t.source) as usize,
        locus: locus.clone(),
        filter: t.alignment_opts.filter(),
        pixels: if t.kind == TrackKind::Signal { pixels } else { 0 },
    }
}

struct View {
    genome: Arc<ReferenceGenome>,
    locus: GenomicLocus,
    sequence: OnceLock<Result<Arc<Vec<u8>>, String>>,
    cancelled: AtomicBool,
    pixels: usize,
    is_prefetch: bool,
}

impl View {
    fn sequence(&self) -> &Result<Arc<Vec<u8>>, String> {
        self.sequence.get_or_init(|| {
            let loc = &self.locus;
            if loc.chrom.is_empty() || loc.len() > 150_000 || !self.genome.has_sequence() {
                return Ok(Arc::new(Vec::new()));
            }
            self.genome
                .fetch_sequence(&loc.chrom, loc.start, loc.end)
                .map(Arc::new)
                .map_err(|e| format!("{e:#}"))
        })
    }
}

struct Query {
    id: u64,
    source: Arc<TrackSource>,
    filter: ReadFilter,
    window: Option<Arc<Mutex<ReadWindow>>>,
    cache_key: TrackCacheKey,
}

struct Job {
    view: Arc<View>,
    track: Option<Query>,
}

enum Data {
    Reference(Result<Arc<Vec<u8>>, String>),
    Track(u64, TrackCacheKey, TrackCache),
}

impl Job {
    fn run(&self) -> Data {
        let v = &self.view;
        let Some(q) = &self.track else {
            return Data::Reference(v.sequence().clone());
        };
        let reference = if matches!(q.source.as_ref(), TrackSource::Alignment(_)) {
            match v.sequence() {
                Ok(seq) => seq.as_slice(),
                Err(e) => {
                    return Data::Track(
                        q.id,
                        q.cache_key.clone(),
                        TrackCache::Error(format!("Reference: {e}")),
                    );
                }
            }
        } else {
            &[]
        };
        let result = q
            .source
            .load_window(
                &v.locus,
                reference,
                q.filter,
                q.window.as_deref(),
                v.pixels,
                &v.cancelled,
            )
            .unwrap_or_else(|e| TrackCache::Error(format!("{e:#}")));
        Data::Track(q.id, q.cache_key.clone(), result)
    }
}

pub(super) struct Loader {
    view: Option<Arc<View>>,
    pending: VecDeque<Job>,
    prefetch_views: Vec<Arc<View>>,
    prefetch_pending: VecDeque<Job>,
    jobs: Sender<Job>,
    results: Receiver<(Arc<View>, Option<Data>)>,
    running: usize,
    workers: usize,
    ref_cache: LruCache<RefCacheKey, Arc<Vec<u8>>>,
    track_cache: LruCache<TrackCacheKey, TrackCache>,
    pub reference_error: Option<String>,
}

impl Loader {
    pub fn new(ctx: &egui::Context) -> Self {
        let workers = std::thread::available_parallelism()
            .map_or(2, usize::from)
            .clamp(2, 4);
        let (jobs, rx) = bounded::<Job>(workers);
        let (tx, results) = bounded(workers);
        for _ in 0..workers {
            let (rx, tx, ctx) = (rx.clone(), tx.clone(), ctx.clone());
            std::thread::spawn(move || {
                while let Ok(job) = rx.recv() {
                    let data = if job.view.cancelled.load(Ordering::Acquire) {
                        None
                    } else {
                        Some(
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| job.run()))
                                .unwrap_or_else(|_| match &job.track {
                                    Some(q) => Data::Track(
                                        q.id,
                                        q.cache_key.clone(),
                                        TrackCache::Error("Track reader failed".into()),
                                    ),
                                    None => Data::Reference(Err("Reference reader failed".into())),
                                }),
                        )
                    };
                    if tx.send((job.view, data)).is_err() {
                        break;
                    }
                    ctx.request_repaint();
                }
            });
        }
        Self {
            view: None,
            pending: VecDeque::new(),
            prefetch_views: Vec::new(),
            prefetch_pending: VecDeque::new(),
            jobs,
            results,
            running: 0,
            workers,
            ref_cache: LruCache::new(REF_CACHE_CAP),
            track_cache: LruCache::new(TRACK_CACHE_CAP),
            reference_error: None,
        }
    }

    pub fn clear_caches(&mut self) {
        self.ref_cache.clear();
        self.track_cache.clear();
        self.cancel_prefetch();
    }

    fn cancel_prefetch(&mut self) {
        for v in self.prefetch_views.drain(..) {
            v.cancelled.store(true, Ordering::Release);
        }
        self.prefetch_pending.clear();
    }

    /// True if the reference slice and all visible tracks for `locus` are already hot in LRU cache.
    pub fn is_locus_cached(
        &self,
        genome: &Arc<ReferenceGenome>,
        locus: &GenomicLocus,
        tracks: &[Track],
        pixels: usize,
    ) -> bool {
        if locus.chrom.is_empty() {
            return false;
        }
        let rkey = RefCacheKey {
            genome_ptr: Arc::as_ptr(genome) as usize,
            locus: locus.clone(),
        };
        if !self.ref_cache.contains(&rkey) {
            return false;
        }
        tracks
            .iter()
            .filter(|t| t.visible)
            .all(|t| self.track_cache.contains(&make_track_key(genome, t, locus, pixels)))
    }

    /// Request data for the active viewport. Any reference slice or track already present in
    /// the LRU cache is applied synchronously (0 ms, zero flicker); only misses hit worker threads.
    pub fn request(
        &mut self,
        genome: Arc<ReferenceGenome>,
        locus: &GenomicLocus,
        tracks: &mut [Track],
        pixels: usize,
        reference: &mut Vec<u8>,
    ) {
        let overlap = self.view.as_ref().is_some_and(|old| {
            Arc::ptr_eq(&genome, &old.genome)
                && old.locus.chrom == locus.chrom
                && old.locus.start <= locus.end
                && old.locus.end >= locus.start
        });
        if let Some(view) = self.view.take() {
            view.cancelled.store(true, Ordering::Release);
        }
        self.pending.clear();
        self.reference_error = None;

        let genome_ptr = Arc::as_ptr(&genome) as usize;
        let ref_key = RefCacheKey {
            genome_ptr,
            locus: locus.clone(),
        };
        let cached_ref = self.ref_cache.get(&ref_key).cloned();

        let sequence_cell = OnceLock::new();
        if let Some(ref seq) = cached_ref {
            *reference = seq.as_ref().clone();
            let _ = sequence_cell.set(Ok(seq.clone()));
        } else {
            reference.clear();
        }

        let view = Arc::new(View {
            genome: genome.clone(),
            locus: locus.clone(),
            sequence: sequence_cell,
            cancelled: AtomicBool::new(false),
            pixels,
            is_prefetch: false,
        });

        if cached_ref.is_none() {
            self.pending.push_back(Job {
                view: view.clone(),
                track: None,
            });
        }

        for t in tracks {
            let should_load = t.visible && !locus.chrom.is_empty();
            if !should_load {
                t.loading = false;
                t.cache = TrackCache::Empty;
                t.loaded_locus = None;
                continue;
            }

            let cache_key = make_track_key(&genome, t, locus, pixels);
            if let Some(cached) = self.track_cache.get(&cache_key).cloned() {
                t.cache = cached;
                t.revision += 1;
                t.loading = false;
                t.loaded_locus = Some(locus.clone());
                continue;
            }

            t.loading = true;
            // Never reproject another chromosome, dataset, or obsolete preview.
            if !overlap
                || t.revision == 0
                || !t.loaded_locus.as_ref().is_some_and(|l| {
                    l.chrom == locus.chrom && l.start <= locus.end && l.end >= locus.start
                })
            {
                t.cache = TrackCache::Empty;
                t.loaded_locus = None;
            }
            self.pending.push_back(Job {
                view: view.clone(),
                track: Some(Query {
                    id: t.id,
                    source: t.source.clone(),
                    filter: t.alignment_opts.filter(),
                    window: Some(t.window.clone()),
                    cache_key,
                }),
            });
        }
        self.view = Some(view);
        self.dispatch();
    }

    /// Queue low-priority speculative prefetch jobs for nearby/upcoming loci (e.g. adjacent BLAT hits).
    /// Prefetch jobs NEVER starve foreground viewport loads and never mutate the active tracks directly.
    pub fn prefetch_loci(
        &mut self,
        genome: Arc<ReferenceGenome>,
        loci: &[GenomicLocus],
        tracks: &[Track],
        pixels: usize,
    ) {
        self.cancel_prefetch();
        if loci.is_empty() || !genome.has_sequence() {
            return;
        }
        let genome_ptr = Arc::as_ptr(&genome) as usize;
        for locus in loci.iter().take(4) {
            if locus.chrom.is_empty() {
                continue;
            }
            let rkey = RefCacheKey {
                genome_ptr,
                locus: locus.clone(),
            };
            let ref_cached = self.ref_cache.contains(&rkey);
            let missing_tracks: Vec<TrackCacheKey> = tracks
                .iter()
                .filter(|t| t.visible)
                .map(|t| make_track_key(&genome, t, locus, pixels))
                .filter(|k| !self.track_cache.contains(k))
                .collect();

            if ref_cached && missing_tracks.is_empty() {
                continue;
            }

            let sequence_cell = OnceLock::new();
            if let Some(seq) = self.ref_cache.get(&rkey).cloned() {
                let _ = sequence_cell.set(Ok(seq));
            }
            let view = Arc::new(View {
                genome: genome.clone(),
                locus: locus.clone(),
                sequence: sequence_cell,
                cancelled: AtomicBool::new(false),
                pixels,
                is_prefetch: true,
            });
            self.prefetch_views.push(view.clone());

            if !ref_cached {
                self.prefetch_pending.push_back(Job {
                    view: view.clone(),
                    track: None,
                });
            }
            for t in tracks.iter().filter(|t| t.visible) {
                let key = make_track_key(&genome, t, locus, pixels);
                if !self.track_cache.contains(&key) {
                    self.prefetch_pending.push_back(Job {
                        view: view.clone(),
                        track: Some(Query {
                            id: t.id,
                            source: t.source.clone(),
                            filter: t.alignment_opts.filter(),
                            // Do NOT touch active ReadWindow during speculative prefetch so we
                            // never evict the current viewport's pan window!
                            window: None,
                            cache_key: key,
                        }),
                    });
                }
            }
        }
        self.dispatch();
    }

    fn dispatch(&mut self) {
        // 1. Always prioritize foreground active viewport jobs.
        while self.running < self.workers {
            let Some(job) = self.pending.pop_front() else {
                break;
            };
            if self.jobs.send(job).is_err() {
                break;
            }
            self.running += 1;
        }
        // 2. When foreground queue is empty, use spare worker capacity for background prefetch
        //    (keeping 1 worker free when workers >= 2 for instant foreground reactivity).
        let prefetch_cap = self.workers.saturating_sub(1).max(1);
        while self.pending.is_empty() && self.running < prefetch_cap {
            let Some(job) = self.prefetch_pending.pop_front() else {
                break;
            };
            if job.view.cancelled.load(Ordering::Acquire) {
                continue;
            }
            if self.jobs.send(job).is_err() {
                break;
            }
            self.running += 1;
        }
    }

    // Snapshot commands use the same queue, with a barrier before serialization.
    pub fn poll(&mut self, tracks: &mut [Track], reference: &mut Vec<u8>, wait: bool) {
        while self.running > 0 {
            // When `wait` is true (snapshot export), wait only while foreground jobs are still in flight
            // or pending; don't block forever on background prefetch jobs if none are foreground.
            let fg_active = self.view.as_ref().is_some_and(|v| {
                !v.cancelled.load(Ordering::Acquire)
                    && (tracks.iter().any(|t| t.loading) || !self.pending.is_empty())
            });
            let blocking = wait && (fg_active || self.prefetch_views.is_empty());
            let item = if blocking {
                self.results.recv().ok()
            } else {
                self.results.try_recv().ok()
            };
            let Some((view, data)) = item else {
                break;
            };
            self.running -= 1;
            self.dispatch();

            let cancelled = view.cancelled.load(Ordering::Acquire);
            if view.is_prefetch {
                if !cancelled {
                    match data {
                        Some(Data::Reference(Ok(seq))) => {
                            let rkey = RefCacheKey {
                                genome_ptr: Arc::as_ptr(&view.genome) as usize,
                                locus: view.locus.clone(),
                            };
                            self.ref_cache.insert(rkey, seq);
                        }
                        Some(Data::Track(_, key, cache))
                            if !matches!(cache, TrackCache::Error(_)) =>
                        {
                            self.track_cache.insert(key, cache);
                        }
                        _ => {}
                    }
                }
                continue;
            }

            if cancelled {
                continue;
            }
            match data {
                Some(Data::Reference(Ok(seq))) => {
                    let rkey = RefCacheKey {
                        genome_ptr: Arc::as_ptr(&view.genome) as usize,
                        locus: view.locus.clone(),
                    };
                    self.ref_cache.insert(rkey, seq.clone());
                    *reference = seq.as_ref().clone();
                }
                Some(Data::Reference(Err(e))) => self.reference_error = Some(e),
                Some(Data::Track(id, key, cache)) => {
                    if !matches!(cache, TrackCache::Error(_)) {
                        self.track_cache.insert(key, cache.clone());
                    }
                    if let Some(t) = tracks.iter_mut().find(|t| t.id == id) {
                        t.cache = cache;
                        t.revision += 1;
                        t.loading = false;
                        t.loaded_locus = Some(view.locus.clone());
                    }
                }
                None => {}
            }
        }
    }
}

use crate::core::cytoband::CytoBandSet;
use crate::session::IgvSession;
use std::path::PathBuf;

pub(super) enum Open {
    Reference(PathBuf),
    Track(PathBuf),
    Bands(PathBuf),
    Session(PathBuf),
}
pub(super) enum Opened {
    Reference(ReferenceGenome, CytoBandSet),
    Track(Box<Track>),
    Bands(CytoBandSet),
    Session(IgvSession, ReferenceGenome, CytoBandSet, Vec<Track>),
}

fn reference(path: &std::path::Path) -> anyhow::Result<(ReferenceGenome, CytoBandSet)> {
    let genome = ReferenceGenome::open(path)?;
    let bands = CytoBandSet::find_near_fasta(path)
        .and_then(|p| CytoBandSet::open(&p).ok())
        .unwrap_or_default();
    Ok((genome, bands))
}

impl Open {
    fn load(self, id: u64, fasta: Option<PathBuf>) -> anyhow::Result<Opened> {
        use anyhow::Context;
        Ok(match self {
            Self::Reference(path) => {
                let (g, cb) = reference(&path)?;
                Opened::Reference(g, cb)
            }
            Self::Bands(path) => Opened::Bands(CytoBandSet::open(&path)?),
            Self::Track(path) => Opened::Track(Box::new(Track::open_file(id, &path, fasta)?)),
            Self::Session(path) => {
                let mut session = IgvSession::load_from_file(&path)?;
                let (g, cb) = match session.genome_path.as_deref() {
                    Some(path) => reference(path)?,
                    None => (
                        ReferenceGenome::from_in_memory("No FASTA", Vec::new()),
                        CytoBandSet::empty(),
                    ),
                };
                let mut tracks = Vec::new();
                for entry in session.tracks.drain(..) {
                    let mut t =
                        Track::open_file(id + tracks.len() as u64, &entry.path, g.path.clone())
                            .with_context(|| format!("Cannot restore {}", entry.path.display()))?;
                    t.name = entry.name;
                    t.visible = entry.visible;
                    t.height = entry.height;
                    t.custom_color = entry.custom_color;
                    t.collapsed = entry.collapsed;
                    t.alignment_opts = entry.alignment_opts;
                    t.signal_opts = entry.signal_opts;
                    tracks.push(t);
                }
                Opened::Session(session, g, cb, tracks)
            }
        })
    }
}

// Serialize imports so a CRAM following a FASTA sees the correct reference.
// Dropping the receiver discards an obsolete import without waiting on disk I/O.
#[derive(Default)]
pub(super) struct Imports {
    pending: VecDeque<Open>,
    current: Option<Receiver<anyhow::Result<Opened>>>,
}
impl Imports {
    pub fn push(&mut self, request: Open) {
        self.pending.push_back(request);
    }
    pub fn busy(&self) -> bool {
        self.current.is_some() || !self.pending.is_empty()
    }
    pub fn start(&mut self, ctx: &egui::Context, id: u64, fasta: Option<PathBuf>) {
        if self.current.is_some() {
            return;
        }
        let Some(open) = self.pending.pop_front() else {
            return;
        };
        let (tx, rx) = bounded(1);
        self.current = Some(rx);
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let result =
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| open.load(id, fasta)))
                    .unwrap_or_else(|_| Err(anyhow::anyhow!("File reader failed")));
            let _ = tx.send(result);
            ctx.request_repaint();
        });
    }
    pub fn poll(&mut self) -> Option<anyhow::Result<Opened>> {
        let result = self.current.as_ref()?.try_recv().ok()?;
        self.current = None;
        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_latest_view_is_published() {
        let mut loader = Loader::new(&egui::Context::default());
        let mut demo = crate::core::demo::build_demo_dataset(&mut 1);
        let genome = Arc::new(demo.genome);
        let mut reference = Vec::new();
        for pos in 1..=50 {
            loader.request(
                genome.clone(),
                &GenomicLocus::new("chr17", pos, pos + 300),
                &mut demo.tracks,
                1000,
                &mut reference,
            );
        }
        let last = GenomicLocus::new("chr7", 100, 200);
        loader.request(
            genome.clone(),
            &last,
            &mut demo.tracks,
            1000,
            &mut reference,
        );
        loader.poll(&mut demo.tracks, &mut reference, true);
        assert_eq!(reference, genome.fetch_sequence("chr7", 100, 200).unwrap());
        for t in &demo.tracks {
            assert_eq!(t.loaded_locus.as_ref(), Some(&last));
            assert_eq!(t.revision, 1);
            assert!(!t.loading);
        }
    }

    #[test]
    fn adjacent_view_reuses_raw_reads_and_recalculates_depth() -> anyhow::Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("x.sam");
        std::fs::write(
            &path,
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\na\t0\tchr1\t100\t10\t5M\t*\t0\t0\tAAAAA\tIIIII\nb\t0\tchr1\t230\t60\t5M\t*\t0\t0\tCCCCC\tIIIII\n",
        )?;
        let mut tracks = vec![Track::open_file(1, &path, None)?];
        let genome = Arc::new(ReferenceGenome::from_in_memory(
            "x",
            vec![("chr1".into(), vec![b'A'; 1000])],
        ));
        let mut loader = Loader::new(&egui::Context::default());
        let mut reference = Vec::new();
        loader.request(
            genome.clone(),
            &GenomicLocus::new("chr1", 100, 199),
            &mut tracks,
            1000,
            &mut reference,
        );
        loader.poll(&mut tracks, &mut reference, true);
        assert!(matches!(&tracks[0].cache, TrackCache::Alignment(r) if r.coverage[0].total == 1));
        std::fs::rename(&path, dir.path().join("away.sam"))?;
        tracks[0].alignment_opts.min_mapq = 30;
        loader.request(
            genome,
            &GenomicLocus::new("chr1", 100, 250),
            &mut tracks,
            1000,
            &mut reference,
        );
        loader.poll(&mut tracks, &mut reference, true);
        let TrackCache::Alignment(r) = &tracks[0].cache else {
            panic!("expected cache hit")
        };
        assert_eq!(
            (
                r.coverage[0].total,
                r.coverage[130].total,
                r.coverage[130].c
            ),
            (0, 1, 1)
        );
        assert_eq!(r.reads[0].qname, "b");
        Ok(())
    }

    #[test]
    fn prefetch_and_lru_cache_make_locus_switching_synchronous() {
        let mut loader = Loader::new(&egui::Context::default());
        let mut demo = crate::core::demo::build_demo_dataset(&mut 1);
        let genome = Arc::new(demo.genome);
        let mut reference = Vec::new();

        let loc_a = GenomicLocus::new("chr17", 4300, 4450);
        let loc_b = GenomicLocus::new("chr7", 500, 700);
        let loc_c = GenomicLocus::new("chr1", 1000, 1200);

        // Load loc_a normally
        loader.request(genome.clone(), &loc_a, &mut demo.tracks, 1000, &mut reference);
        loader.poll(&mut demo.tracks, &mut reference, true);

        // Speculatively prefetch loc_b and loc_c in the background
        loader.prefetch_loci(genome.clone(), &[loc_b.clone(), loc_c.clone()], &demo.tracks, 1000);
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
        while !loader.is_locus_cached(&genome, &loc_b, &demo.tracks, 1000)
            || !loader.is_locus_cached(&genome, &loc_c, &demo.tracks, 1000)
        {
            assert!(std::time::Instant::now() < deadline, "prefetch timed out");
            loader.poll(&mut demo.tracks, &mut reference, false);
            std::thread::sleep(std::time::Duration::from_millis(2));
        }

        // Switching to loc_b, loc_c, and back to loc_a should be 100% synchronous (zero loading!)
        for target in [&loc_b, &loc_c, &loc_a] {
            loader.request(genome.clone(), target, &mut demo.tracks, 1000, &mut reference);
            assert!(
                demo.tracks.iter().all(|t| !t.loading && t.loaded_locus.as_ref() == Some(target)),
                "expected synchronous LRU hit for {target}"
            );
            assert_eq!(
                reference,
                genome
                    .fetch_sequence(&target.chrom, target.start, target.end)
                    .unwrap()
            );
        }
    }
}
