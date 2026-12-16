//! Viewport queries run outside the egui thread. Only the newest generation may publish.
use crate::core::{genome::ReferenceGenome, locus::GenomicLocus};
use crate::formats::{
    Track, TrackCache, TrackSource,
    alignment::{ReadFilter, ReadWindow},
};
use crossbeam_channel::{Receiver, Sender, bounded};
use std::{
    collections::VecDeque,
    sync::{
        Arc, Mutex, OnceLock,
        atomic::{AtomicBool, Ordering},
    },
};

struct View {
    genome: Arc<ReferenceGenome>,
    locus: GenomicLocus,
    sequence: OnceLock<Result<Vec<u8>, String>>,
    cancelled: AtomicBool,
    pixels: usize,
}
impl View {
    fn sequence(&self) -> &Result<Vec<u8>, String> {
        self.sequence.get_or_init(|| {
            let loc = &self.locus;
            if loc.chrom.is_empty() || loc.len() > 150_000 || !self.genome.has_sequence() {
                return Ok(Vec::new());
            }
            self.genome
                .fetch_sequence(&loc.chrom, loc.start, loc.end)
                .map_err(|e| format!("{e:#}"))
        })
    }
}

struct Query {
    id: u64,
    source: Arc<TrackSource>,
    filter: ReadFilter,
    window: Arc<Mutex<ReadWindow>>,
}
struct Job {
    view: Arc<View>,
    track: Option<Query>,
}
enum Data {
    Reference(Result<Vec<u8>, String>),
    Track(u64, TrackCache),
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
                Err(e) => return Data::Track(q.id, TrackCache::Error(format!("Reference: {e}"))),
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
                Some(&q.window),
                v.pixels,
                &v.cancelled,
            )
            .unwrap_or_else(|e| TrackCache::Error(format!("{e:#}")));
        Data::Track(q.id, result)
    }
}

pub(super) struct Loader {
    view: Option<Arc<View>>,
    pending: VecDeque<Job>,
    jobs: Sender<Job>,
    results: Receiver<(Arc<View>, Option<Data>)>,
    running: usize,
    workers: usize,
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
            jobs,
            results,
            running: 0,
            workers,
            reference_error: None,
        }
    }

    pub fn request(
        &mut self,
        genome: Arc<ReferenceGenome>,
        locus: &GenomicLocus,
        tracks: &mut [Track],
        pixels: usize,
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
        let view = Arc::new(View {
            genome,
            locus: locus.clone(),
            sequence: OnceLock::new(),
            cancelled: AtomicBool::new(false),
            pixels,
        });
        self.pending.push_back(Job {
            view: view.clone(),
            track: None,
        });
        for t in tracks {
            t.loading = t.visible && !locus.chrom.is_empty();
            // Never reproject another chromosome, dataset, or obsolete preview.
            if !overlap
                || !t.loading
                || t.revision == 0
                || !t.loaded_locus.as_ref().is_some_and(|l| {
                    l.chrom == locus.chrom && l.start <= locus.end && l.end >= locus.start
                })
            {
                t.cache = TrackCache::Empty;
                t.loaded_locus = None;
            }
            if t.loading {
                self.pending.push_back(Job {
                    view: view.clone(),
                    track: Some(Query {
                        id: t.id,
                        source: t.source.clone(),
                        filter: t.alignment_opts.filter(),
                        window: t.window.clone(),
                    }),
                });
            }
        }
        self.view = Some(view);
        self.dispatch();
    }

    fn dispatch(&mut self) {
        while self.running < self.workers {
            let Some(job) = self.pending.pop_front() else {
                break;
            };
            if self.jobs.send(job).is_err() {
                break;
            }
            self.running += 1;
        }
    }

    // Snapshot commands use the same queue, with a barrier before serialization.
    pub fn poll(&mut self, tracks: &mut [Track], reference: &mut Vec<u8>, wait: bool) {
        while self.running > 0 {
            let item = if wait {
                self.results.recv().ok()
            } else {
                self.results.try_recv().ok()
            };
            let Some((view, data)) = item else {
                break;
            };
            self.running -= 1;
            self.dispatch();
            if view.cancelled.load(Ordering::Acquire) {
                continue;
            }
            match data {
                Some(Data::Reference(Ok(seq))) => *reference = seq,
                Some(Data::Reference(Err(e))) => self.reference_error = Some(e),
                Some(Data::Track(id, cache)) => {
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
            );
        }
        let last = GenomicLocus::new("chr7", 100, 200);
        loader.request(genome.clone(), &last, &mut demo.tracks, 1000);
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
        );
        loader.poll(&mut tracks, &mut reference, true);
        assert!(matches!(&tracks[0].cache,TrackCache::Alignment(r) if r.coverage[0].total==1));
        std::fs::rename(&path, dir.path().join("away.sam"))?;
        tracks[0].alignment_opts.min_mapq = 30;
        loader.request(
            genome,
            &GenomicLocus::new("chr1", 100, 250),
            &mut tracks,
            1000,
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
}
