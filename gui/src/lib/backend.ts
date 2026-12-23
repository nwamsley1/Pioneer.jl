// ©2026 Washington University
//
// This file is part of Pioneer.jl and is licensed under the
// Washington University non-commercial research license.
// See the LICENSE file in the project root for full terms.

/** Thin typed wrappers over the Rust commands and events. */
import { invoke } from '@tauri-apps/api/core'
import { listen, type UnlistenFn } from '@tauri-apps/api/event'
import { open, save } from '@tauri-apps/plugin-dialog'
import { homeDir } from '@tauri-apps/api/path'

import {
  EMPTY_PATH_INFO,
  type BackendCommand,
  type Invocation,
  type PathInfo,
  type PioneerInfo,
} from './types'

export interface LineEvent {
  job_id: string
  line: string
  stream: 'stdout' | 'stderr'
  /** The line ended in a carriage return: the writer means to overwrite it
   *  (a progress bar redrawing), so replace the previous line rather than
   *  appending. */
  transient: boolean
  /** Committed lines this one replaces, from an `ESC[<n>A` cursor-up. */
  overwrite: number
}

export interface ExitEvent {
  job_id: string
  code: number | null
  success: boolean
  cancelled: boolean
  message: string
}

/** One step of a multi-step job failed; the job continues with the rest. */
export interface StepFailedEvent {
  job_id: string
  step: number
  total: number
  code: number | null
  message: string
}

export const pioneerInfo = (): Promise<PioneerInfo> => invoke('pioneer_info')

export const appVersion = (): Promise<string> => invoke('app_version')

export interface UninstallInfo {
  available: boolean
  version: string
  install_root: string
  app_path: string
}

export const uninstallInfo = (): Promise<UninstallInfo> => invoke('uninstall_info')

export const uninstallThisVersion = (): Promise<void> => invoke('uninstall_this_version')

export const cpuCount = (): Promise<number> => invoke('cpu_count')

export async function inspectPath(path: string): Promise<PathInfo> {
  if (!path.trim()) return EMPTY_PATH_INFO
  try {
    return await invoke<PathInfo>('inspect_path', { path })
  } catch {
    return EMPTY_PATH_INFO
  }
}

export const readConfig = (path: string): Promise<string> => invoke('read_config', { path })

/** Build the input directory for one run over a chosen set of files, and return
 *  its path.
 *
 *  No Pioneer program takes a list — each takes one directory and works on
 *  everything in it — so a chosen set is handed over as a directory of links.
 *  SearchDIA stages one file per run, which is what makes them separate runs;
 *  ConvertRAW stages a whole format's worth into one. See `paths::stage_files`. */
export const stageFiles = (jobId: string, subdir: string, files: string[]): Promise<string> =>
  invoke('stage_files', { jobId, subdir, files })

/** The `.arrow` files directly inside a folder, full paths in name order: what
 *  a folder searched file-by-file fans out over. */
export const listArrowFiles = (dir: string): Promise<string[]> =>
  invoke('list_arrow_files', { dir })

/** The downloadable-library catalog, as the JSON that DownloadSpecLib prints.
 *  Captured rather than streamed: it is data, not run output. */
export const listSpecLibs = (repo?: string): Promise<string> =>
  invoke('list_spec_libs', { repo: repo ?? null })

export interface Started {
  params_path: string
  /** The environment the backend actually set, for the log header. */
  env_summary: string
}

export const startJob = (
  jobId: string,
  command: BackendCommand,
  invocation: Invocation,
  threads: number,
): Promise<Started> => invoke('start_job', { jobId, command, invocation, threads })

export const cancelJob = (jobId: string): Promise<void> => invoke('cancel_job', { jobId })

/** The kind of drive a path is on: 'ssd', 'hdd', 'optical', 'network' or 'unknown'. */
export interface StorageInfo {
  path: string
  kind: 'ssd' | 'hdd' | 'optical' | 'network' | 'unknown'
}

/** What kind of drive each path is on. Resolves to [] if the check itself fails, so a
 *  failed check never blocks a run. */
export const storageKinds = (paths: string[]): Promise<StorageInfo[]> =>
  invoke<StorageInfo[]>('storage_kinds', { paths }).catch(() => [])

/** The inputs (files, or files directly inside folders) that are SCIEX data from mzML: SCIEX `.mzML`, or `.arrow`
 *  that convertMzML labelled so. Empty on any failure: the check only decides whether to warn. */
export const sciexMzmlInputs = (paths: string[]): Promise<string[]> =>
  invoke<string[]>('sciex_mzml_inputs', { paths }).catch(() => [])

/** One finished run as the store holds it. `snapshot` is the form state as
 *  JSON — opaque to the Rust side, which should not need to know the shape of
 *  three different parameter sets. */
export interface StoredRun {
  id: string
  run_no: number
  cmd: string
  title: string
  target: string
  threads: number
  status: string
  snapshot: string
  finished_at: number
}

export const historyLoad = (): Promise<StoredRun[]> => invoke('history_load')
export const historySave = (run: StoredRun): Promise<void> => invoke('history_save', { run })
export const historyDelete = (id: string): Promise<void> => invoke('history_delete', { id })
export const historyNextRunNo = (): Promise<number> => invoke('history_next_run_no')
export const historyNeedsImport = (): Promise<boolean> => invoke('history_needs_import')
export const historyImport = (runs: StoredRun[], counter: number): Promise<void> =>
  invoke('history_import', { runs, counter })

/** What a .poin library records about itself, read from its own config. */
export interface LibraryInfo {
  is_library: boolean
  prediction_model: string
  length_range: string
  charge_range: string
  missed_cleavages: string
  specificity: string
  max_var_mods: string
  fixed_mods: string[]
  variable_mods: string[]
  fastas: string[]
  include_contaminants: boolean
  has_decoys: boolean
  nce: string
  error: string | null
}

export const libraryInfo = (path: string): Promise<LibraryInfo> =>
  invoke('library_info', { path })

/** Reveal a finished run's output folder. Rejects if it is no longer there. */
export const openFolder = (path: string): Promise<void> => invoke('open_folder', { path })

export const onJobLine = (cb: (e: LineEvent) => void): Promise<UnlistenFn> =>
  listen<LineEvent>('job-line', (e) => cb(e.payload))

export const onJobExit = (cb: (e: ExitEvent) => void): Promise<UnlistenFn> =>
  listen<ExitEvent>('job-exit', (e) => cb(e.payload))

export const onJobStepFailed = (cb: (e: StepFailedEvent) => void): Promise<UnlistenFn> =>
  listen<StepFailedEvent>('job-step-failed', (e) => cb(e.payload))

/** Where pickers open.
 *
 *  Without a `defaultPath` the native dialog opens wherever the OS decides,
 *  which in a packaged build is the install directory — never a useful place
 *  to start.
 *
 *  Resolution order:
 *    1. where the last picker landed *this session*
 *    2. the configured default directory, if one has been set
 *    3. the home directory
 *
 *  The session part is deliberately not persisted: each launch should start
 *  from the default rather than wherever you happened to finish last time.
 *  Within a session it still tracks you, because MS data, library and results
 *  for one experiment normally live near each other.
 */
const DEFAULT_DIR_KEY = 'pioneerConsole.defaultDir'

/** Session-scoped, so it resets on launch. */
let sessionDir: string | undefined

let homeDirCache: string | undefined

/** Resolve and cache the home directory. Called once at startup. */
export async function initHomeDir(): Promise<void> {
  try {
    homeDirCache = await homeDir()
  } catch {
    /* leave undefined; the dialog falls back to the OS default */
  }
}

/** The configured default browse directory, or '' when unset. */
export function defaultDir(): string {
  try {
    return localStorage.getItem(DEFAULT_DIR_KEY) || ''
  } catch {
    return ''
  }
}

export function setDefaultDir(dir: string): void {
  try {
    if (dir) localStorage.setItem(DEFAULT_DIR_KEY, dir)
    else localStorage.removeItem(DEFAULT_DIR_KEY)
  } catch {
    /* private mode — the setting just will not stick */
  }
}

function lastDir(): string | undefined {
  return sessionDir || defaultDir() || homeDirCache
}

/** Let the user choose the directory every picker starts from. */
export async function pickDefaultDir(): Promise<string | null> {
  const picked = await open({
    directory: true,
    multiple: false,
    title: 'Choose the folder Pioneer starts browsing from',
    defaultPath: defaultDir() || homeDirCache,
  })
  if (typeof picked !== 'string') return null
  setDefaultDir(picked)
  return picked
}

/** Remember where a pick landed. Files remember their parent folder. */
function rememberDir(picked: string, isDirectory: boolean): void {
  const sep = picked.includes('\\') && !picked.includes('/') ? '\\' : '/'
  const dir = isDirectory ? picked : picked.slice(0, picked.lastIndexOf(sep))
  if (dir) sessionDir = dir
}

/** The spectral library picked last, remembered across sessions.
 *
 *  Unlike the general browse location this one is persisted and field-specific.
 *  A library is reused across many searches while data and results folders
 *  change every time, so it is the one path worth defaulting to by name rather
 *  than by neighbourhood.
 */
const LAST_LIBRARY_KEY = 'pioneerConsole.lastLibrary'

export function lastLibrary(): string {
  try {
    return localStorage.getItem(LAST_LIBRARY_KEY) || ''
  } catch {
    return ''
  }
}

/** Library picker. Starts at the library used last if it is still there, and
 *  falls back to the ordinary browse location if it has been moved or deleted. */
export async function pickLibrary(title: string): Promise<string | null> {
  const previous = lastLibrary()
  const start = previous && (await inspectPath(previous)).exists ? previous : lastDir()
  const picked = await open({ directory: true, multiple: false, title, defaultPath: start })
  if (typeof picked !== 'string') return null
  rememberDir(picked, true)
  try {
    localStorage.setItem(LAST_LIBRARY_KEY, picked)
  } catch {
    /* private mode — it just will not be remembered */
  }
  return picked
}

/** Native folder picker. Returns null when the user cancels. */
export async function pickFolder(title: string): Promise<string | null> {
  const picked = await open({ directory: true, multiple: false, title, defaultPath: lastDir() })
  if (typeof picked !== 'string') return null
  rememberDir(picked, true)
  return picked
}

/** Native folder picker allowing several folders. Returns [] when cancelled. */
export async function pickFolders(title: string): Promise<string[]> {
  const picked = await open({ directory: true, multiple: true, title, defaultPath: lastDir() })
  if (!Array.isArray(picked) || picked.length === 0) return []
  rememberDir(picked[0], true)
  return picked
}

/** The run a picked file stands for. A timsTOF `.tdfs` or SCIEX `.scxs` run is a folder, which a file dialog cannot
 *  select, so choosing any file inside one (its `slices.arrow` / `scans.arrow`, say) means the run itself. Anything
 *  else is returned as is. */
export function asRunPath(file: string): string {
  const parent = file.trim().replace(/[\\/][^\\/]*$/, '')
  return /\.(tdfs|scxs)$/i.test(parent) ? parent : file
}

/** Where to write a new library.
 *
 *  A save dialog, not a folder picker. `pickFolder` can only return a
 *  directory that already exists, so naming a new library in the place you
 *  want it was impossible -- you had to pick the parent and then edit the path
 *  by hand.
 *
 *  Returns the path with `.poin` appended when the user did not type it. The
 *  extension is not left to the dialog's filter: on macOS the filter is a
 *  suggestion the user can override, and Pioneer expects the suffix.
 */
export async function pickLibraryTarget(title: string): Promise<string | null> {
  const picked = await save({
    title,
    defaultPath: lastDir(),
    filters: [{ name: 'Pioneer library', extensions: ['poin'] }],
  })
  if (typeof picked !== 'string' || !picked) return null
  rememberDir(picked, false)
  return picked.toLowerCase().endsWith('.poin') ? picked : `${picked}.poin`
}

/** FASTA picker. Returns [] when cancelled. */
export async function pickFastaFiles(multiple = true): Promise<string[]> {
  const picked = await open({
    directory: false,
    multiple,
    title: multiple ? 'Choose FASTA files' : 'Choose a FASTA file',
    filters: [{ name: 'FASTA', extensions: ['fasta', 'fa', 'faa', 'fna', 'fas', 'gz'] }],
    defaultPath: lastDir(),
  })
  if (!picked) return []
  const paths = Array.isArray(picked) ? picked : [picked]
  if (paths.length) rememberDir(paths[0], false)
  return paths
}

/** Native file picker restricted to `extensions`. */
/** Like pickFile, but returns every file chosen. Used by the SearchDIA file
 *  list, where picking a batch one file at a time would be the whole cost of
 *  the feature. */
export async function pickFiles(
  title: string,
  name: string,
  extensions: string[],
): Promise<string[]> {
  const picked = await open({
    directory: false,
    multiple: true,
    title,
    filters: [{ name, extensions }],
    defaultPath: lastDir(),
  })
  if (!Array.isArray(picked) || picked.length === 0) return []
  rememberDir(picked[0], false)
  return picked
}

export async function pickFile(
  title: string,
  name: string,
  extensions: string[],
): Promise<string | null> {
  const picked = await open({
    directory: false,
    multiple: false,
    title,
    filters: [{ name, extensions }],
    defaultPath: lastDir(),
  })
  if (typeof picked !== 'string') return null
  rememberDir(picked, false)
  return picked
}
