// ©2026 Washington University
//
// This file is part of Pioneer.jl and is licensed under the
// Washington University non-commercial research license.
// See the LICENSE file in the project root for full terms.

//! Real filesystem answers for the questions the form asks.
//!
//! The design prototype faked all of this — it checked "does the string contain
//! a slash" and compared against a hard-coded list of three directories. These
//! are the real checks.

use std::path::{Path, PathBuf};

/// What the frontend needs to know about a path the user typed or picked.
#[derive(Debug, Default, Clone, serde::Serialize)]
pub struct PathInfo {
    pub exists: bool,
    pub is_dir: bool,
    pub is_file: bool,
    /// Lowercased extension without the dot ("raw", "mzml", "arrow", "pion").
    pub extension: String,
    /// Entries directly inside, when this is a directory.
    pub entry_count: usize,
    /// MS data files (.raw/.mzML/.arrow) directly inside, when a directory;
    /// 1 when the path is itself such a file.
    pub ms_file_count: usize,
    /// Counts per MS extension, so the UI can say "18 .raw files".
    pub raw_count: usize,
    pub mzml_count: usize,
    pub arrow_count: usize,
    /// Bruker timsTOF data, which is directories rather than files: `.tdfs`
    /// runs (converted, searchable; also counted in `ms_file_count`) and raw
    /// `.d` bundles (need converting first; not counted).
    pub tdfs_count: usize,
    pub d_count: usize,
    /// SCIEX data: converted `.scxs` runs (directories; searchable, also
    /// counted in `ms_file_count`) and raw `.wiff` files (need converting
    /// first; not counted).
    pub scxs_count: usize,
    pub wiff_count: usize,
    /// True when this directory holds a config.json we could load.
    pub has_config_json: bool,
    /// True when this directory looks like an unpacked `.pion` spectral
    /// library. A `.pion` is a directory, not a file — the extension alone is
    /// not enough to tell a real library from an empty folder someone named
    /// `lib.pion`.
    pub is_pion_library: bool,
    /// Set when the path could not be read (permissions, broken symlink).
    pub error: Option<String>,
}

const MS_EXTENSIONS: [&str; 3] = ["raw", "mzml", "arrow"];

/// Files every `.pion` library contains. Checked by stem so the `.jld2`/`.jls`
/// serialization difference between library versions does not matter.
const PION_MARKERS: [&str; 2] = ["precursors_table", "detailed_fragments"];

/// Which MS data format a file name names, or "" for anything else.
///
/// Deliberately NOT `extension_of`: that looks through a trailing `.gz`, which
/// is right for FASTA (Pioneer reads a gzipped one) and wrong for every MS
/// format here. None of the three converters or readers decompresses --
/// `convertMzML` matches `endswith(lowercase(path), ".mzml")` and nothing else
/// -- so counting `run.mzML.gz` as an mzML would promise a conversion that
/// silently finds no files to do.
fn ms_extension_of(name: &str) -> &'static str {
    let lower = name.to_ascii_lowercase();
    for ext in MS_EXTENSIONS {
        if lower.ends_with(&format!(".{ext}")) {
            return ext;
        }
    }
    ""
}

/// Lowercased extension, looking through a trailing `.gz`.
///
/// Pioneer reads gzipped FASTA directly, so `proteins.fasta.gz` must report
/// "fasta" rather than "gz". `Path::extension` returns only the final component,
/// which made the validator reject every compressed FASTA even though the file
/// picker offered them and the search would have accepted them.
fn extension_of(p: &Path) -> String {
    let ext = |q: &Path| {
        q.extension()
            .and_then(|e| e.to_str())
            .map(|e| e.to_ascii_lowercase())
            .unwrap_or_default()
    };
    let last = ext(p);
    if last == "gz" {
        // `file_stem` of "proteins.fasta.gz" is "proteins.fasta"; take its
        // extension. Falls back to "gz" for a bare "archive.gz".
        let inner = p.file_stem().map(Path::new).map(ext).unwrap_or_default();
        if !inner.is_empty() {
            return inner;
        }
    }
    last
}

pub fn inspect(path: &str) -> PathInfo {
    let mut info = PathInfo::default();
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return info;
    }
    let p = PathBuf::from(trimmed);

    let meta = match std::fs::metadata(&p) {
        Ok(m) => m,
        Err(e) => {
            // NotFound is the normal "still typing" case, not an error worth showing.
            if e.kind() != std::io::ErrorKind::NotFound {
                info.error = Some(e.to_string());
            }
            info.extension = extension_of(&p);
            return info;
        }
    };

    info.exists = true;
    info.is_dir = meta.is_dir();
    info.is_file = meta.is_file();
    info.extension = extension_of(&p);

    // A `.tdfs` / `.scxs` run or `.d` bundle is itself one MS data item, even
    // though it is a directory; its contents are not MS files of their own.
    if info.is_dir {
        match run_dir_kind(&p) {
            "tdfs" => {
                info.tdfs_count = 1;
                info.ms_file_count = 1;
                return info;
            }
            "scxs" => {
                info.scxs_count = 1;
                info.ms_file_count = 1;
                return info;
            }
            "d" => {
                info.d_count = 1;
                return info;
            }
            _ => {}
        }
    }

    if info.is_file {
        let ms = ms_extension_of(&p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
        if MS_EXTENSIONS.contains(&ms) {
            info.ms_file_count = 1;
            match ms {
                "raw" => info.raw_count = 1,
                "mzml" => info.mzml_count = 1,
                "arrow" => info.arrow_count = 1,
                _ => {}
            }
        } else if is_wiff_name(&p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()) {
            info.wiff_count = 1;
        }
        return info;
    }

    if info.is_dir {
        let mut markers_seen = 0usize;
        match std::fs::read_dir(&p) {
            Ok(entries) => {
                for entry in entries.flatten() {
                    info.entry_count += 1;
                    let name = entry.file_name();
                    let name = name.to_string_lossy();
                    if name.eq_ignore_ascii_case("config.json") {
                        info.has_config_json = true;
                    }
                    let stem = Path::new(name.as_ref())
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .unwrap_or_default();
                    if PION_MARKERS.contains(&stem) {
                        markers_seen += 1;
                    }
                    match ms_extension_of(name.as_ref()) {
                        "raw" => {
                            info.raw_count += 1;
                            info.ms_file_count += 1;
                        }
                        "mzml" => {
                            info.mzml_count += 1;
                            info.ms_file_count += 1;
                        }
                        "arrow" => {
                            info.arrow_count += 1;
                            info.ms_file_count += 1;
                        }
                        _ => match run_dir_kind(&entry.path()) {
                            "tdfs" => {
                                info.tdfs_count += 1;
                                info.ms_file_count += 1;
                            }
                            "scxs" => {
                                info.scxs_count += 1;
                                info.ms_file_count += 1;
                            }
                            "d" => info.d_count += 1,
                            _ if is_wiff_name(name.as_ref()) && entry.path().is_file() => info.wiff_count += 1,
                            _ => {}
                        },
                    }
                }
            }
            Err(e) => info.error = Some(e.to_string()),
        }
        info.is_pion_library = markers_seen == PION_MARKERS.len();
    }

    info
}

/// True for a SCIEX `.wiff` file name (not `.wiff2`, which is encrypted and
/// unsupported, and not `.wiff.scan`, which is the `.wiff`'s data file).
fn is_wiff_name(name: &str) -> bool {
    name.to_ascii_lowercase().ends_with(".wiff")
}

/// "tdfs" for a timsTOF `.tdfs` run directory, "scxs" for a SCIEX `.scxs` run
/// directory, "d" for a Bruker `.d` bundle, "" for anything else. All are
/// directories, so a name alone is not enough.
fn run_dir_kind(p: &Path) -> &'static str {
    if !p.is_dir() {
        return "";
    }
    let lower = p
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    if lower.ends_with(".tdfs") {
        "tdfs"
    } else if lower.ends_with(".scxs") {
        "scxs"
    } else if lower.ends_with(".d") {
        "d"
    } else {
        ""
    }
}

/// The `.arrow` files and `.tdfs` / `.scxs` run directories directly inside a
/// folder, as full paths in name order.
///
/// What a per-file search of a folder fans out over: SearchDIA reads exactly
/// the `.arrow` files and `.tdfs` / `.scxs` directories at the top level of its ms_data
/// directory, so this is the same set a folder-mode run would search as one
/// experiment.
pub fn list_arrow_files(dir: &str) -> Result<Vec<String>, String> {
    let p = PathBuf::from(dir.trim());
    if !p.is_dir() {
        return Err(format!("{} is not a folder", p.display()));
    }
    let mut files: Vec<String> = std::fs::read_dir(&p)
        .map_err(|e| format!("Could not read {}: {e}", p.display()))?
        .flatten()
        .filter(|entry| {
            let path = entry.path();
            (path.is_file() && ms_extension_of(&entry.file_name().to_string_lossy()) == "arrow")
                || matches!(run_dir_kind(&path), "tdfs" | "scxs")
        })
        .map(|entry| entry.path().to_string_lossy().into_owned())
        .collect();
    files.sort();
    Ok(files)
}

/// Read a config.json, accepting either the file itself or a results folder
/// containing one — which is what the "Load previous run" dialog offers.
pub fn read_config(path: &str) -> Result<String, String> {
    let p = PathBuf::from(path.trim());
    let target = if p.is_dir() {
        let candidate = p.join("config.json");
        if !candidate.is_file() {
            return Err(format!("No config.json in {}", p.display()));
        }
        candidate
    } else {
        p
    };
    std::fs::read_to_string(&target).map_err(|e| format!("Could not read {}: {e}", target.display()))
}

/// Stage a chosen set of files as a directory containing only those files.
///
/// Every Pioneer program the console drives takes a *directory* (or a single
/// file) and works on everything in it. None of them takes a list. But choosing
/// a handful out of a folder of forty is what both "search these files
/// separately" and "convert this list" mean, so each such run gets a directory
/// built for it, holding links to exactly the files chosen.
///
/// SearchDIA stages one file per run — that is what makes them separate runs.
/// ConvertRAW stages a whole format's worth into one, because the converters
/// batch internally and there is no reason to make them start N times.
///
/// Links, not copies: these files are gigabytes. On Unix that is a symlink. On
/// Windows a hard link is tried first — it needs no special privilege, where a
/// symlink needs Developer Mode or an elevated process — and a symlink is the
/// fallback for the one case a hard link cannot serve, a source on another
/// volume.
///
/// Lives beside the params file for the same job, under the same temp root, and
/// is left behind for the same reason: it is part of the record of what ran.
///
/// Two files with the same name from different folders cannot both be staged —
/// one directory, one name each — so that is refused here rather than silently
/// converting one file twice under the other's name.
pub fn stage_files(job_id: &str, subdir: &str, files: &[String]) -> Result<String, String> {
    if files.is_empty() {
        return Err("nothing to stage".to_string());
    }
    let dir = std::env::temp_dir().join("pioneer-console").join(job_id).join(subdir);
    std::fs::create_dir_all(&dir).map_err(|e| format!("could not create {}: {e}", dir.display()))?;

    let mut seen: Vec<String> = Vec::with_capacity(files.len());
    for file in files {
        let src = PathBuf::from(file);
        // A `.tdfs` / `.scxs` run is a directory; SearchDIA reads it through a link.
        let run_dir = matches!(run_dir_kind(&src), "tdfs" | "scxs");
        if !src.is_file() && !run_dir {
            return Err(format!("{file} is not a file"));
        }
        let name = src
            .file_name()
            .ok_or_else(|| format!("{file} has no file name"))?
            .to_string_lossy()
            .into_owned();
        if seen.contains(&name) {
            return Err(format!(
                "two of the chosen files are both named {name}. They would have to \
                 share one name in the folder handed to the converter; rename one, \
                 or convert them separately."
            ));
        }
        let dst = dir.join(&name);
        // A resumed or re-run job can find its own link already there. Remove
        // rather than fail: the link is derived state, and the source it points
        // at is the thing that matters.
        if dst.symlink_metadata().is_ok() {
            let _ = std::fs::remove_file(&dst);
        }
        if run_dir {
            symlink_dir(&src, &dst)?;
            seen.push(name);
            continue;
        }
        // A SCIEX .wiff holds only the run's metadata; its spectra are in the .wiff.scan beside it, which
        // convertSciex opens by name. Stage both, or the run cannot be read.
        if is_wiff_name(&name) {
            let scan_name = format!("{name}.scan");
            let scan_src = src.with_file_name(&scan_name);
            if !scan_src.is_file() {
                return Err(format!(
                    "{file} has no {scan_name} beside it. A SCIEX .wiff run needs its .wiff.scan in the same folder."
                ));
            }
            let scan_dst = dir.join(&scan_name);
            if scan_dst.symlink_metadata().is_ok() {
                let _ = std::fs::remove_file(&scan_dst);
            }
            link_file(&scan_src, &scan_dst)?;
        }
        link_file(&src, &dst)?;
        seen.push(name);
    }
    Ok(dir.display().to_string())
}

/// Link `src` into place at `dst`.
///
/// A hard link first, on every platform: it needs no special privilege on
/// Windows and is indistinguishable from the original to anything that opens
/// it. The symlink fallback covers the one case a hard link cannot express, a
/// source on another volume.
fn link_file(src: &Path, dst: &Path) -> Result<(), String> {
    if std::fs::hard_link(src, dst).is_ok() {
        return Ok(());
    }
    symlink_file(src, dst)
}

#[cfg(unix)]
fn symlink_file(src: &Path, dst: &Path) -> Result<(), String> {
    std::os::unix::fs::symlink(src, dst)
        .map_err(|e| format!("could not link {} into place: {e}", src.display()))
}

#[cfg(windows)]
fn symlink_file(src: &Path, dst: &Path) -> Result<(), String> {
    std::os::windows::fs::symlink_file(src, dst).map_err(|e| {
        format!(
            "could not link {} into place: {e}. A hard link failed too, which \
             usually means the file is on another drive.",
            src.display()
        )
    })
}

/// Link a directory into place. There is no hard link for a directory, so this
/// is always a symlink.
#[cfg(unix)]
fn symlink_dir(src: &Path, dst: &Path) -> Result<(), String> {
    std::os::unix::fs::symlink(src, dst)
        .map_err(|e| format!("could not link {} into place: {e}", src.display()))
}

#[cfg(windows)]
fn symlink_dir(src: &Path, dst: &Path) -> Result<(), String> {
    std::os::windows::fs::symlink_dir(src, dst).map_err(|e| {
        format!(
            "could not link {} into place: {e}. Linking a folder on Windows needs \
             Developer Mode; otherwise search the folder that holds it in Folder mode.",
            src.display()
        )
    })
}

#[cfg(test)]
mod bruker_tests {
    use super::{inspect, list_arrow_files, stage_files};

    fn scratch(tag: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("pioneer-bruker-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// A folder of converted timsTOF runs: `.tdfs` directories are MS data even
    /// though they are not files; `.d` bundles are counted but not searchable.
    fn bruker_folder(tag: &str) -> std::path::PathBuf {
        let d = scratch(tag);
        for run in ["a.tdfs", "b.tdfs"] {
            std::fs::create_dir_all(d.join(run)).unwrap();
            std::fs::write(d.join(run).join("slices.arrow"), b"x").unwrap();
        }
        std::fs::create_dir_all(d.join("raw.d")).unwrap();
        std::fs::write(d.join("c.arrow"), b"c").unwrap();
        std::fs::write(d.join("not_a_run.tdfs"), b"a file, not a run").unwrap();
        d
    }

    #[test]
    fn inspect_counts_tdfs_and_d_directories() {
        let d = bruker_folder("inspect");
        let info = inspect(d.to_str().unwrap());
        assert_eq!(info.tdfs_count, 2, "only directories named .tdfs are runs");
        assert_eq!(info.d_count, 1);
        assert_eq!(info.arrow_count, 1);
        assert_eq!(info.ms_file_count, 3, ".tdfs runs and .arrow files are searchable, .d is not");
        // A run picked on its own reports itself, not the files inside it.
        let run = inspect(d.join("a.tdfs").to_str().unwrap());
        assert!(run.is_dir);
        assert_eq!((run.tdfs_count, run.ms_file_count, run.arrow_count), (1, 1, 0));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn listing_a_folder_includes_tdfs_runs() {
        let d = bruker_folder("list");
        let names: Vec<String> = list_arrow_files(d.to_str().unwrap())
            .unwrap()
            .iter()
            .map(|p| std::path::Path::new(p).file_name().unwrap().to_string_lossy().into_owned())
            .collect();
        assert_eq!(names, vec!["a.tdfs", "b.tdfs", "c.arrow"]);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_tdfs_run_is_staged_as_a_link_to_the_directory() {
        let d = bruker_folder("stage");
        let src = d.join("a.tdfs").to_string_lossy().into_owned();
        let id = format!("test-tdfs-{}", std::process::id());
        let dir = stage_files(&id, "ms_data", &[src]).unwrap();
        let staged = std::path::Path::new(&dir).join("a.tdfs");
        assert!(staged.is_dir(), "the staged run must read as a directory");
        assert_eq!(std::fs::read(staged.join("slices.arrow")).unwrap(), b"x");
        // A plain directory that is not a run is still refused.
        let other = d.join("raw.d").to_string_lossy().into_owned();
        assert!(stage_files(&format!("{id}-d"), "ms_data", &[other]).is_err());
        let _ = std::fs::remove_dir_all(&dir);
        let _ = std::fs::remove_dir_all(&d);
    }
}

#[cfg(test)]
mod sciex_tests {
    use super::{inspect, list_arrow_files, stage_files};

    fn scratch(tag: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("pioneer-sciex-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// Converted SCIEX runs are `.scxs` directories (searchable); raw `.wiff`
    /// files are counted but need converting, and their `.wiff.scan` / `.wiff2`
    /// companions are not runs of their own.
    fn sciex_folder(tag: &str) -> std::path::PathBuf {
        let d = scratch(tag);
        for run in ["a.scxs", "b.scxs"] {
            std::fs::create_dir_all(d.join(run)).unwrap();
            std::fs::write(d.join(run).join("scans.arrow"), b"x").unwrap();
        }
        std::fs::write(d.join("raw.wiff"), b"w").unwrap();
        std::fs::write(d.join("raw.wiff.scan"), b"s").unwrap();
        std::fs::write(d.join("raw.wiff2"), b"e").unwrap();
        std::fs::write(d.join("c.arrow"), b"c").unwrap();
        std::fs::write(d.join("not_a_run.scxs"), b"a file, not a run").unwrap();
        d
    }

    #[test]
    fn inspect_counts_scxs_runs_and_wiff_files() {
        let d = sciex_folder("inspect");
        let info = inspect(d.to_str().unwrap());
        assert_eq!(info.scxs_count, 2, "only directories named .scxs are runs");
        assert_eq!(info.wiff_count, 1, ".wiff.scan and .wiff2 are not .wiff runs");
        assert_eq!(info.ms_file_count, 3, ".scxs runs and .arrow files are searchable, .wiff is not");
        let run = inspect(d.join("a.scxs").to_str().unwrap());
        assert_eq!((run.scxs_count, run.ms_file_count, run.arrow_count), (1, 1, 0));
        let wiff = inspect(d.join("raw.wiff").to_str().unwrap());
        assert_eq!((wiff.wiff_count, wiff.ms_file_count), (1, 0));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn listing_and_staging_include_scxs_runs() {
        let d = sciex_folder("list");
        let names: Vec<String> = list_arrow_files(d.to_str().unwrap())
            .unwrap()
            .iter()
            .map(|p| std::path::Path::new(p).file_name().unwrap().to_string_lossy().into_owned())
            .collect();
        assert_eq!(names, vec!["a.scxs", "b.scxs", "c.arrow"]);
        let id = format!("test-scxs-{}", std::process::id());
        let dir = stage_files(&id, "ms_data", &[d.join("a.scxs").to_string_lossy().into_owned()]).unwrap();
        let staged = std::path::Path::new(&dir).join("a.scxs");
        assert!(staged.is_dir(), "the staged run must read as a directory");
        assert_eq!(std::fs::read(staged.join("scans.arrow")).unwrap(), b"x");
        let _ = std::fs::remove_dir_all(&dir);
        let _ = std::fs::remove_dir_all(&d);
    }
}

#[cfg(test)]
mod staging_tests {
    use super::stage_files;

    /// A unique job id per test, so the tests do not collide in the shared temp
    /// root and so a rerun does not see the previous run's links.
    fn job_id(tag: &str) -> String {
        format!("test-{tag}-{}", std::process::id())
    }

    fn path_of(dir: &std::path::Path, name: &str) -> String {
        dir.join(name).to_string_lossy().into_owned()
    }

    fn scratch(tag: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("pioneer-stage-src-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn stages_one_file_into_a_directory_of_its_own() {
        let src = scratch("one");
        // Two files side by side is the situation the whole feature exists for:
        // the staged directory must contain the chosen one and *only* it, or
        // SearchDIA would search both.
        std::fs::write(src.join("a.arrow"), b"a").unwrap();
        std::fs::write(src.join("b.arrow"), b"b").unwrap();

        let id = job_id("one");
        let dir = stage_files(&id, "ms_data", &[path_of(&src, "a.arrow")]).unwrap();
        let staged: Vec<String> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        assert_eq!(staged, vec!["a.arrow"], "only the chosen file may be staged");
        // Reachable through the link, which is what the search will do.
        assert_eq!(std::fs::read(std::path::Path::new(&dir).join("a.arrow")).unwrap(), b"a");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn staging_the_same_file_twice_is_not_an_error() {
        // A re-run of the same job finds its own link already in place.
        let src = scratch("twice");
        std::fs::write(src.join("a.arrow"), b"a").unwrap();
        let id = job_id("twice");
        let path = path_of(&src, "a.arrow");
        let first = stage_files(&id, "ms_data", &[path.clone()]).unwrap();
        let second = stage_files(&id, "ms_data", &[path.clone()]).unwrap();
        assert_eq!(first, second);
        assert_eq!(std::fs::read_dir(&first).unwrap().count(), 1);
        let _ = std::fs::remove_dir_all(&first);
    }

    #[test]
    fn stages_a_whole_group_into_one_directory() {
        // The ConvertRAW list case: several files, one run, one input folder.
        let a = scratch("group-a");
        let b = scratch("group-b");
        std::fs::write(a.join("one.raw"), b"1").unwrap();
        std::fs::write(a.join("two.raw"), b"2").unwrap();
        // Deliberately from a different folder: a list is often assembled from
        // more than one place, and all of it has to land in the same directory.
        std::fs::write(b.join("three.raw"), b"3").unwrap();

        let dir = stage_files(
            &job_id("group"),
            "raw_in",
            &[path_of(&a, "one.raw"), path_of(&a, "two.raw"), path_of(&b, "three.raw")],
        )
        .unwrap();
        let mut staged: Vec<String> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        staged.sort();
        assert_eq!(staged, vec!["one.raw", "three.raw", "two.raw"]);
        assert_eq!(std::fs::read(std::path::Path::new(&dir).join("three.raw")).unwrap(), b"3");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn refuses_two_chosen_files_with_the_same_name() {
        // One directory cannot hold both, so converting the list would silently
        // do one file twice. Refused with the name, rather than guessed at.
        let a = scratch("dup-a");
        let b = scratch("dup-b");
        std::fs::write(a.join("QC_01.raw"), b"1").unwrap();
        std::fs::write(b.join("QC_01.raw"), b"2").unwrap();
        let err = stage_files(
            &job_id("dup"),
            "raw_in",
            &[path_of(&a, "QC_01.raw"), path_of(&b, "QC_01.raw")],
        )
        .unwrap_err();
        assert!(err.contains("QC_01.raw"), "the message must name the file: {err}");
    }

    #[test]
    fn a_gzipped_mzml_is_not_counted_as_ms_data() {
        // extension_of looks through .gz because Pioneer reads a gzipped FASTA.
        // No MS converter does, so the counts must not promise otherwise: the
        // form would say "1 .mzML file to convert" and convertMzML would find
        // none, having matched only on a literal .mzml suffix.
        let d = scratch("gz");
        std::fs::write(d.join("run.mzML.gz"), b"x").unwrap();
        std::fs::write(d.join("real.mzML"), b"x").unwrap();
        let info = super::inspect(d.to_str().unwrap());
        assert_eq!(info.mzml_count, 1, "only the uncompressed file converts");
        assert_eq!(info.ms_file_count, 1);

        let one = super::inspect(d.join("run.mzML.gz").to_str().unwrap());
        assert_eq!(one.mzml_count, 0, "a lone .gz is not MS data either");
        // The FASTA-facing field keeps looking through the .gz, unchanged.
        assert_eq!(one.extension, "mzml");
    }

    #[test]
    fn refuses_a_directory_or_a_missing_path() {
        let src = scratch("bad");
        let id = job_id("bad");
        assert!(stage_files(&id, "ms_data", &[src.to_string_lossy().into_owned()]).is_err());
        assert!(stage_files(&id, "ms_data", &[path_of(&src, "nope.arrow")]).is_err());
        assert!(stage_files(&id, "ms_data", &[]).is_err());
    }
}


#[cfg(test)]
mod extension_tests {
    use super::extension_of;
    use std::path::Path;

    #[test]
    fn looks_through_a_trailing_gz() {
        // The case Dennis hit: the picker offered it, the validator rejected it.
        assert_eq!(extension_of(Path::new("proteins.fasta.gz")), "fasta");
        assert_eq!(extension_of(Path::new("/a/b/UP000005640.fa.gz")), "fa");
        assert_eq!(extension_of(Path::new("x.FAA.GZ")), "faa");
    }

    #[test]
    fn leaves_uncompressed_paths_alone() {
        assert_eq!(extension_of(Path::new("proteins.fasta")), "fasta");
        assert_eq!(extension_of(Path::new("run.raw")), "raw");
        assert_eq!(extension_of(Path::new("lib.poin")), "poin");
        assert_eq!(extension_of(Path::new("noext")), "");
    }

    #[test]
    fn a_bare_gz_is_still_gz() {
        // Nothing to look through, so the trailing component stands.
        assert_eq!(extension_of(Path::new("archive.gz")), "gz");
    }

    #[test]
    fn a_dotfile_named_gz_has_no_extension() {
        // Rust treats a leading-dot name as a hidden file rather than an
        // extension, so ".gz" reports "" and never reaches the look-through.
        assert_eq!(extension_of(Path::new("/tmp/.gz")), "");
        assert_eq!(extension_of(Path::new(".fasta")), "");
    }
}

#[cfg(test)]
mod missing_path_tests {
    use super::inspect;

    /// A history entry can name a folder that has since been deleted, moved, or
    /// that lives on an unmounted volume. `inspect` must report that plainly
    /// rather than erroring: NotFound is the normal case here, not a fault.
    #[test]
    fn a_deleted_directory_reports_absent_without_an_error() {
        let dir = std::env::temp_dir().join("pioneer_gui_missing_test_lib.poin");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let before = inspect(dir.to_str().unwrap());
        assert!(before.exists, "fixture should exist before removal");
        assert!(before.is_dir);

        std::fs::remove_dir_all(&dir).unwrap();

        let after = inspect(dir.to_str().unwrap());
        assert!(!after.exists, "a removed directory must report exists = false");
        assert!(!after.is_dir);
        assert!(
            after.error.is_none(),
            "NotFound is expected, not an error to surface: {:?}",
            after.error
        );
        // The extension still parses, so the UI can keep describing what it was.
        assert_eq!(after.extension, "poin");
    }

    #[test]
    fn a_library_folder_stops_looking_like_one_when_emptied() {
        let dir = std::env::temp_dir().join("pioneer_gui_emptied_lib.poin");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("precursors_table.arrow"), b"x").unwrap();
        std::fs::write(dir.join("detailed_fragments.jls"), b"x").unwrap();
        assert!(inspect(dir.to_str().unwrap()).is_pion_library);

        // A folder that still exists but has lost its contents is the nastier
        // case: the path resolves, so only the marker check catches it.
        std::fs::remove_file(dir.join("precursors_table.arrow")).unwrap();
        let after = inspect(dir.to_str().unwrap());
        assert!(after.exists);
        assert!(!after.is_pion_library, "an emptied folder must not pass as a library");

        std::fs::remove_dir_all(&dir).unwrap();
    }
}

/// What a `.poin` library says about itself.
///
/// Read from the library's own `config.json` — the BuildSpecLib config that
/// produced it — rather than parsed out of its filename. A name breaks the
/// moment a library is renamed or built elsewhere, and cannot report anything
/// the name does not already say.
///
/// Every field is optional in practice: libraries built before a key existed
/// simply lack it, so each is reported as empty rather than guessed at. The one
/// safe exception is digestion specificity: older libraries were necessarily
/// fully specific. The oldest libraries have no `prediction_model` at all.
#[derive(Debug, Default, Clone, serde::Serialize)]
pub struct LibraryInfo {
    /// False when the path is not a library, or has no readable config.
    pub is_library: bool,
    pub prediction_model: String,
    /// "7–30" — empty when the digest parameters are absent.
    pub length_range: String,
    pub charge_range: String,
    pub missed_cleavages: String,
    pub specificity: String,
    pub max_var_mods: String,
    /// "Unimod:35 on M" per entry.
    pub fixed_mods: Vec<String>,
    pub variable_mods: Vec<String>,
    pub fastas: Vec<String>,
    pub include_contaminants: bool,
    pub has_decoys: bool,
    pub nce: String,
    /// Set when the library exists but its config could not be read.
    pub error: Option<String>,
}

/// Format one `{pattern, mass, name}` block into "name on pattern" strings.
///
/// The three arrays are parallel; a short or missing one is tolerated rather
/// than panicking, since this is describing someone else's file.
fn mod_list(v: Option<&serde_json::Value>) -> Vec<String> {
    let Some(obj) = v else { return Vec::new() };
    let names = obj.get("name").and_then(|x| x.as_array());
    let patterns = obj.get("pattern").and_then(|x| x.as_array());
    let Some(names) = names else { return Vec::new() };
    names
        .iter()
        .enumerate()
        .map(|(i, n)| {
            let name = n.as_str().unwrap_or("?");
            match patterns.and_then(|p| p.get(i)).and_then(|p| p.as_str()) {
                Some(pat) => format!("{name} on {pat}"),
                None => name.to_string(),
            }
        })
        .collect()
}

fn num(v: Option<&serde_json::Value>) -> String {
    match v {
        Some(x) if x.is_number() => x.to_string(),
        _ => String::new(),
    }
}

pub fn library_info(path: &str) -> LibraryInfo {
    let mut out = LibraryInfo::default();
    let p = PathBuf::from(path.trim());
    if !inspect(path).is_pion_library {
        return out;
    }
    out.is_library = true;

    let text = match std::fs::read_to_string(p.join("config.json")) {
        Ok(t) => t,
        Err(e) => {
            out.error = Some(format!("No readable config.json: {e}"));
            return out;
        }
    };
    let cfg: serde_json::Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(e) => {
            out.error = Some(format!("config.json is not valid JSON: {e}"));
            return out;
        }
    };

    if let Some(m) = cfg
        .get("library_params")
        .and_then(|l| l.get("prediction_model"))
        .and_then(|m| m.as_str())
    {
        out.prediction_model = m.to_string();
    }

    if let Some(d) = cfg.get("fasta_digest_params") {
        let (lo, hi) = (num(d.get("min_length")), num(d.get("max_length")));
        if !lo.is_empty() && !hi.is_empty() {
            out.length_range = format!("{lo}\u{2013}{hi}");
        }
        let (clo, chi) = (num(d.get("min_charge")), num(d.get("max_charge")));
        if !clo.is_empty() && !chi.is_empty() {
            out.charge_range = format!("{clo}\u{2013}{chi}");
        }
        out.missed_cleavages = num(d.get("missed_cleavages"));
        out.specificity = d
            .get("specificity")
            .and_then(|x| x.as_str())
            // Libraries built before this key existed were fully specific.
            .unwrap_or("full")
            .to_string();
        out.max_var_mods = num(d.get("max_var_mods"));
        out.has_decoys = d.get("add_decoys").and_then(|x| x.as_bool()).unwrap_or(false);
    }

    out.nce = num(cfg.get("nce_params").and_then(|n| n.get("nce")));
    out.fixed_mods = mod_list(cfg.get("fixed_mods"));
    out.variable_mods = mod_list(cfg.get("variable_mods"));
    out.include_contaminants = cfg
        .get("include_contaminants")
        .and_then(|x| x.as_bool())
        .unwrap_or(false);
    if let Some(names) = cfg.get("fasta_names").and_then(|x| x.as_array()) {
        out.fastas = names
            .iter()
            .filter_map(|n| n.as_str().map(str::to_string))
            .collect();
    }
    out
}

#[cfg(test)]
mod library_info_tests {
    use super::library_info;

    #[test]
    fn a_non_library_reports_nothing() {
        let d = std::env::temp_dir().join("pioneer_libinfo_not_a_lib");
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let info = library_info(d.to_str().unwrap());
        assert!(!info.is_library);
        assert!(info.error.is_none(), "not-a-library is not an error");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_library_without_a_config_says_so() {
        // The markers make it a library; the missing config is the fault.
        let d = std::env::temp_dir().join("pioneer_libinfo_no_config.poin");
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("precursors_table.arrow"), b"x").unwrap();
        std::fs::write(d.join("detailed_fragments.jls"), b"x").unwrap();
        let info = library_info(d.to_str().unwrap());
        assert!(info.is_library);
        assert!(info.error.is_some(), "a library with no config should report why");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn reads_what_the_config_records_and_leaves_the_rest_empty() {
        let d = std::env::temp_dir().join("pioneer_libinfo_real.poin");
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("precursors_table.arrow"), b"x").unwrap();
        std::fs::write(d.join("detailed_fragments.jls"), b"x").unwrap();
        // No prediction_model: the shape older libraries actually have.
        std::fs::write(
            d.join("config.json"),
            br#"{
              "library_params": {"frag_mz_min": 150.0},
              "fasta_digest_params": {"min_length": 7, "max_length": 30,
                                      "min_charge": 2, "max_charge": 4,
                                      "missed_cleavages": 1, "max_var_mods": 1,
                                      "specificity": "semi",
                                      "add_decoys": true},
              "nce_params": {"nce": 26.0},
              "variable_mods": {"pattern": ["M"], "name": ["Unimod:35"], "mass": [15.99491]},
              "fixed_mods": {"pattern": ["C"], "name": ["Unimod:4"], "mass": [57.021464]},
              "fasta_names": ["ECOLI", "CONTAM"],
              "include_contaminants": true
            }"#,
        )
        .unwrap();

        let i = library_info(d.to_str().unwrap());
        assert!(i.is_library);
        assert!(i.error.is_none());
        assert_eq!(i.length_range, "7\u{2013}30");
        assert_eq!(i.charge_range, "2\u{2013}4");
        assert_eq!(i.missed_cleavages, "1");
        assert_eq!(i.specificity, "semi");
        assert_eq!(i.variable_mods, vec!["Unimod:35 on M"]);
        assert_eq!(i.fixed_mods, vec!["Unimod:4 on C"]);
        assert_eq!(i.fastas, vec!["ECOLI", "CONTAM"]);
        assert!(i.include_contaminants);
        assert!(i.has_decoys);
        assert_eq!(i.nce, "26.0");
        // Absent rather than guessed: the oldest libraries do not record it.
        assert_eq!(i.prediction_model, "");

        let _ = std::fs::remove_dir_all(&d);
    }
}

#[cfg(test)]
mod real_library_tests {
    use super::library_info;

    /// Reads the actual libraries on this machine when they are present, so the
    /// parser is checked against real files rather than only a fixture.
    #[test]
    fn reads_the_libraries_on_disk() {
        let home = std::env::var("HOME").unwrap_or_default();
        for (path, expect_model) in [
            (format!("{home}/Desktop/PioneerTest/ecoli.poin"), ""),
            (
                format!("{home}/Projects/Pioneer.jl/data/precompile/ecoli_small_prosit.poin"),
                "prosit_2020_hcd",
            ),
        ] {
            if !std::path::Path::new(&path).is_dir() {
                continue;
            }
            let i = library_info(&path);
            assert!(i.is_library, "{path} should read as a library");
            assert!(i.error.is_none(), "{path}: {:?}", i.error);
            assert_eq!(i.prediction_model, expect_model, "model for {path}");
            assert!(!i.length_range.is_empty(), "{path} should record a length range");
            assert!(!i.fixed_mods.is_empty(), "{path} should record fixed mods");
            println!(
                "  {path}\n    model={:?} digest={} charge={} mods={:?} fasta={:?}",
                i.prediction_model, i.length_range, i.charge_range, i.variable_mods, i.fastas
            );
        }
    }

    /// A staged SCIEX .wiff brings its .wiff.scan along; one without it is refused.
    #[test]
    fn stage_wiff_brings_its_scan() {
        use super::stage_files;
        use std::path::PathBuf;
        let d = std::env::temp_dir().join(format!("pio-stage-wiff-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("run.wiff"), b"w").unwrap();
        std::fs::write(d.join("run.wiff.scan"), b"s").unwrap();
        std::fs::write(d.join("lone.wiff"), b"w").unwrap();
        let id = format!("wiff-{}", std::process::id());
        let staged = stage_files(&id, "sciex_in", &[d.join("run.wiff").to_string_lossy().into_owned()]).unwrap();
        let staged = PathBuf::from(staged);
        assert!(staged.join("run.wiff").is_file() && staged.join("run.wiff.scan").is_file());
        let err = stage_files(&format!("{id}-b"), "sciex_in", &[d.join("lone.wiff").to_string_lossy().into_owned()]);
        assert!(err.unwrap_err().contains("lone.wiff.scan"));
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// Inputs that hold SCIEX data from mzML, by full path: `.mzML` files whose header names a SCIEX source (as
/// msConvert writes it: the ABI WIFF format / WIFF nativeID terms, the `pwiz_Reader_ABI` software or a `.wiff` /
/// `.wiff2` / `.wiff.scan` source file; the same test as Pioneer's `sciex_mzml_source`), and `.arrow` files that
/// convertMzML labelled `source_vendor = sciex`. A folder is looked into one level deep. So the app can warn before
/// converting or searching them; Pioneer's log says the same.
pub fn sciex_mzml_inputs(paths: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for p in paths {
        let p = PathBuf::from(p.trim());
        let files: Vec<PathBuf> = if p.is_dir() {
            let mut v: Vec<PathBuf> = std::fs::read_dir(&p)
                .map(|it| it.flatten().map(|e| e.path()).filter(|q| q.is_file()).collect())
                .unwrap_or_default();
            v.sort();
            v
        } else {
            vec![p]
        };
        for f in files {
            let lower = f.to_string_lossy().to_ascii_lowercase();
            let hit = if lower.ends_with(".mzml") {
                mzml_header_is_sciex(&f)
            } else if lower.ends_with(".arrow") {
                arrow_is_sciex_mzml(&f)
            } else {
                false
            };
            if hit {
                out.push(f.to_string_lossy().into_owned());
            }
        }
    }
    out
}

fn mzml_header_is_sciex(f: &Path) -> bool {
    use std::io::{BufRead, BufReader};
    let Ok(file) = std::fs::File::open(f) else { return false };
    for line in BufReader::new(file).lines().take(2000) {
        let Ok(l) = line else { return false };
        if l.contains("<run ") {
            break;
        }
        let low = l.to_ascii_lowercase();
        if l.contains("MS:1000562") || l.contains("MS:1000770") || l.contains("pwiz_Reader_ABI")
            || low.contains(".wiff\"") || low.contains(".wiff2\"") || low.contains(".wiff.scan\"")
        {
            return true;
        }
    }
    false
}

/// The label sits in the Arrow schema's custom metadata, written in the file's first message: read 64 KB.
fn arrow_is_sciex_mzml(f: &Path) -> bool {
    use std::io::Read;
    let Ok(mut file) = std::fs::File::open(f) else { return false };
    let mut buf = vec![0u8; 65536];
    let n = file.read(&mut buf).unwrap_or(0);
    let head = &buf[..n];
    let has = |needle: &[u8]| head.windows(needle.len()).any(|w| w == needle);
    has(b"source_vendor") && has(b"sciex") && has(b"source_format")
}

#[cfg(test)]
mod sciex_mzml_tests {
    use super::sciex_mzml_inputs;

    #[test]
    fn finds_sciex_mzml_and_labelled_arrow() {
        let d = std::env::temp_dir().join(format!("pio-sciex-mzml-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("sx.mzML"), "<mzML>\n<sourceFile id=\"WIFF\" name=\"a.wiff\">\n<run id=\"r\">\n").unwrap();
        std::fs::write(d.join("th.mzML"), "<mzML>\n<sourceFile id=\"RAW1\" name=\"a.raw\">\n<run id=\"r\">\n").unwrap();
        std::fs::write(d.join("sx.arrow"), b"ARROW1..source_format..mzML..source_vendor..sciex..").unwrap();
        std::fs::write(d.join("th.arrow"), b"ARROW1....").unwrap();
        let got: Vec<String> = sciex_mzml_inputs(&[d.to_string_lossy().into_owned()])
            .iter()
            .map(|p| std::path::Path::new(p).file_name().unwrap().to_string_lossy().into_owned())
            .collect();
        assert_eq!(got, vec!["sx.arrow".to_string(), "sx.mzML".to_string()]);
        let one = sciex_mzml_inputs(&[d.join("th.mzML").to_string_lossy().into_owned()]);
        assert!(one.is_empty());
        let _ = std::fs::remove_dir_all(&d);
    }
}
