use crossbeam_channel::{Receiver, Sender, unbounded};
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::PathBuf;
use std::thread;

use crate::formats::alignment::{DisplayMode, ReadSortBy};

/// Commands accepted over the IGV-compatible local TCP socket (default port 60151)
/// or via batch scripts (`--batch script.txt`).
#[derive(Debug, Clone)]
pub enum RemoteCommand {
    NewSession,
    LoadGenome(PathBuf),
    LoadTrack(PathBuf),
    Goto(String),
    SnapshotDirectory(PathBuf),
    Snapshot(Option<String>),
    SetDisplayMode(DisplayMode),
    Sort(ReadSortBy),
    AddRegion { chrom: String, start: u64, end: u64 },
    Exit,
}

pub struct RemoteControlHandle {
    pub rx: Receiver<RemoteCommand>,
    pub bound_port: Option<u16>,
    pub status: String,
}

/// Start an IGV-compatible localhost TCP command server (`127.0.0.1:<port>`).
/// Clients can send standard IGV commands via `nc localhost 60151` or scripts:
/// `goto chr17:4200-4600`, `load /path/to/file.bam`, `snapshot out.png`, `sort base`, etc.
pub fn start_remote_server(port: u16) -> RemoteControlHandle {
    start_with_repaint(port, None)
}

pub(crate) fn start_with_repaint(port: u16, ctx: Option<egui::Context>) -> RemoteControlHandle {
    let (tx, rx) = unbounded::<RemoteCommand>();
    match TcpListener::bind(("127.0.0.1", port)) {
        Ok(listener) => {
            let actual_port = listener.local_addr().map(|a| a.port()).unwrap_or(port);
            thread::spawn(move || {
                for stream in listener.incoming().flatten() {
                    let tx_clone = tx.clone();
                    let ctx = ctx.clone();
                    thread::spawn(move || handle_client(stream, tx_clone, ctx));
                }
            });
            RemoteControlHandle {
                rx,
                bound_port: Some(actual_port),
                status: format!("Listening on 127.0.0.1:{}", actual_port),
            }
        }
        Err(e) => RemoteControlHandle {
            rx,
            bound_port: None,
            status: format!("Socket disabled ({})", e),
        },
    }
}

fn handle_client(
    mut stream: std::net::TcpStream,
    tx: Sender<RemoteCommand>,
    ctx: Option<egui::Context>,
) {
    let Ok(reader_stream) = stream.try_clone() else {
        return;
    };
    let reader = BufReader::new(reader_stream);
    for line_res in reader.lines() {
        let Ok(line) = line_res else {
            break;
        };
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        if let Some(cmd) = parse_igv_command(trimmed) {
            if tx.send(cmd).is_err() {
                break;
            }
            if let Some(ctx) = &ctx {
                ctx.request_repaint();
            }
            let _ = writeln!(stream, "OK");
        } else {
            let _ = writeln!(stream, "ERROR: Unknown command '{}'", trimmed);
        }
    }
}

/// Parse one line of IGV batch/socket command syntax.
pub fn parse_igv_command(line: &str) -> Option<RemoteCommand> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('#') {
        return None;
    }
    let mut parts = trimmed.splitn(2, char::is_whitespace);
    let verb = parts.next()?.to_ascii_lowercase();
    let arg = parts.next().map(|s| s.trim()).unwrap_or("");
    let unquoted_arg = arg.trim_matches('"').trim_matches('\'');

    match verb.as_str() {
        "new" => Some(RemoteCommand::NewSession),
        "genome" if !unquoted_arg.is_empty() => {
            Some(RemoteCommand::LoadGenome(PathBuf::from(unquoted_arg)))
        }
        "load" if !unquoted_arg.is_empty() => {
            Some(RemoteCommand::LoadTrack(PathBuf::from(unquoted_arg)))
        }
        "goto" if !unquoted_arg.is_empty() => Some(RemoteCommand::Goto(unquoted_arg.to_string())),
        "snapshotdirectory" if !unquoted_arg.is_empty() => Some(RemoteCommand::SnapshotDirectory(
            PathBuf::from(unquoted_arg),
        )),
        "snapshot" => Some(RemoteCommand::Snapshot(if unquoted_arg.is_empty() {
            None
        } else {
            Some(unquoted_arg.to_string())
        })),
        "collapse" => Some(RemoteCommand::SetDisplayMode(DisplayMode::Collapsed)),
        "squish" => Some(RemoteCommand::SetDisplayMode(DisplayMode::Squished)),
        "expand" => Some(RemoteCommand::SetDisplayMode(DisplayMode::Expanded)),
        "sort" => {
            let mode = match unquoted_arg.to_ascii_lowercase().as_str() {
                "base" => ReadSortBy::BaseAtCenter,
                "strand" => ReadSortBy::Strand,
                "quality" | "mapq" => ReadSortBy::MapQ,
                "insertsize" | "insert" => ReadSortBy::InsertSize,
                "readgroup" | "rg" | "sample" => ReadSortBy::ReadGroup,
                _ => ReadSortBy::Start,
            };
            Some(RemoteCommand::Sort(mode))
        }
        "region" => {
            let toks: Vec<&str> = unquoted_arg.split_whitespace().collect();
            if toks.len() >= 3 {
                let start = toks[1].parse::<u64>().ok()?;
                let end = toks[2].parse::<u64>().ok()?;
                Some(RemoteCommand::AddRegion {
                    chrom: toks[0].to_string(),
                    start,
                    end,
                })
            } else {
                None
            }
        }
        "exit" => Some(RemoteCommand::Exit),
        _ => None,
    }
}

/// Parse an IGV batch script file into a sequence of `RemoteCommand`s.
pub fn parse_batch_file(path: &std::path::Path) -> anyhow::Result<Vec<RemoteCommand>> {
    let text = std::fs::read_to_string(path)?;
    let cmds = text.lines().filter_map(parse_igv_command).collect();
    Ok(cmds)
}
