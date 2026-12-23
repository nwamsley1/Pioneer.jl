// ©2026 Washington University
//
// This file is part of Pioneer.jl and is licensed under the
// Washington University non-commercial research license.
// See the LICENSE file in the project root for full terms.

/** The ConvertRAW page.
 *
 *  Adapted rather than ported: the design shows a file / file-list / folder
 *  toggle and a JSON config, but neither converter takes a params file -- both
 *  take ONE positional path plus flags. So the file-list mode is dropped (the
 *  binaries cannot express it) and the panel shows the real command line
 *  instead of an invented JSON document.
 *
 *  The page drives several programs: Thermo `.raw` goes through `convertRaw`,
 *  `.mzML` through `convertMzML`, Bruker `.d` through `convertBruker` and
 *  SCIEX `.wiff` through `convertSciex`. They are one page because they are one
 *  task -- get instrument data into the files SearchDIA reads -- but their
 *  tuning knobs are disjoint, so the advanced section swaps rather than greying
 *  fields out.
 */
import { InfoDot } from './InfoDot'
import { NumField } from './NumField'
import { Toggle } from './Toggle'
import { BROWSE, BROWSE_BLOCK, LABEL, SEG_TRACK, seg } from '../lib/styles'
import { convertGroups, defaultConvertOutput, formatOfFile, type ConvertGroup } from '../lib/config'
import type { ConvertFormat, ConvertParams } from '../lib/types'
import { ltrPath, type Note } from '../lib/validate'

const CARD: React.CSSProperties = {
  background: '#fff',
  border: '1px solid #E7EAEE',
  borderRadius: 13,
  padding: '18px 20px',
}

const H2: React.CSSProperties = {
  margin: 0,
  fontSize: 14,
  fontWeight: 650,
  color: '#1B2A4A',
}

const noteStyle = (note: Note): React.CSSProperties => ({
  marginTop: 9,
  fontSize: 12,
  lineHeight: 1.4,
  color: note.level === 'error' ? '#C0392B' : note.level === 'warn' ? '#B45309' : '#98A2B3',
})

interface Props {
  params: ConvertParams
  /** Logical cores, for the oversubscription warning. */
  inputNote: Note
  outputNote: Note
  advancedOpen: boolean
  onParam: (key: string, value: string) => void
  onToggle: (key: string) => void
  onBrowseInput: () => void
  /** Add files to the list, via the multi-select picker. */
  onAddFiles: () => void
  /** Drop one file from the list, by index. */
  onRemoveFile: (index: number) => void
  onClearFiles: () => void
  onBrowseOutput: () => void
  onToggleAdvanced: () => void
}

/** A pill naming which converter a file goes to. */
function FormatTag({ format }: { format: ConvertFormat | null }) {
  const [text, fg, bg] =
    format === 'raw'
      ? ['RAW', '#1B4B7A', '#E6F0F9']
      : format === 'mzml'
        ? ['mzML', '#3B5A1B', '#EDF5E3']
        : format === 'sciex'
          ? ['SCIEX', '#5B2C83', '#F1E9F8']
          : ['?', '#8A2B22', '#FBE9E7']
  return (
    <span
      style={{
        flex: 'none',
        padding: '2px 7px',
        borderRadius: 5,
        font: "600 10.5px 'IBM Plex Sans'",
        letterSpacing: '0.03em',
        color: fg,
        background: bg,
      }}
    >
      {text}
    </span>
  )
}

/** The chosen-files list.
 *
 *  Each row carries the format it was matched as, because that is what decides
 *  which converter it goes to and it is read off the name alone -- a file that
 *  neither converter can read is a `?` in the list rather than a surprise at
 *  run time.
 */
function ConvertFileList({
  files,
  groups,
  unreadable,
  onAdd,
  onRemove,
  onClear,
}: {
  files: string[]
  groups: ConvertGroup[]
  unreadable: string[]
  onAdd: () => void
  onRemove: (index: number) => void
  onClear: () => void
}) {
  const summary = groups
    .map((g) => `${g.files.length} ${g.format === 'raw' ? '.raw' : g.format === 'sciex' ? '.wiff' : '.mzML'}`)
    .join(' and ')
  return (
    <div data-key="convertInput">
      {files.length > 0 && (
        <div
          style={{
            border: '1px solid #E3E8EC',
            borderRadius: 9,
            overflow: 'hidden',
            marginBottom: 9,
          }}
        >
          {files.map((f, i) => (
            <div
              key={`${f}:${i}`}
              style={{
                display: 'flex',
                alignItems: 'center',
                gap: 9,
                padding: '7px 10px',
                borderTop: i ? '1px solid #EEF1F4' : undefined,
              }}
            >
              <FormatTag format={formatOfFile(f)} />
              <div
                title={f}
                style={{
                  flex: 1,
                  minWidth: 0,
                  font: "12.5px 'IBM Plex Mono'",
                  color: '#1A2230',
                  whiteSpace: 'nowrap',
                  overflow: 'hidden',
                  textOverflow: 'ellipsis',
                  direction: 'rtl',
                  textAlign: 'left',
                }}
              >
                {ltrPath(f)}
              </div>
              <button
                type="button"
                onClick={() => onRemove(i)}
                title="Remove from the list"
                style={{
                  flex: 'none',
                  border: 'none',
                  background: 'none',
                  cursor: 'pointer',
                  padding: 4,
                  lineHeight: 0,
                  color: '#98A2B3',
                }}
              >
                <svg width="14" height="14" viewBox="0 0 24 24" fill="none">
                  <path
                    d="M6 6l12 12M18 6L6 18"
                    stroke="currentColor"
                    strokeWidth="2"
                    strokeLinecap="round"
                  />
                </svg>
              </button>
            </div>
          ))}
        </div>
      )}
      <div style={{ display: 'flex', alignItems: 'center', gap: 10 }}>
        <button
          type="button"
          className="pio-browse"
          onClick={onAdd}
          style={BROWSE_BLOCK}
        >
          <svg width="13" height="13" viewBox="0 0 24 24" fill="none">
            <path
              d="M12 5v14M5 12h14"
              stroke="currentColor"
              strokeWidth="2.2"
              strokeLinecap="round"
            />
          </svg>
          {files.length ? 'Add more files' : 'Choose files'}
        </button>
        {files.length > 1 && (
          <button
            type="button"
            className="pio-browse"
            onClick={onClear}
            title="Remove every file from the list"
            style={BROWSE_BLOCK}
          >
            Clear all
          </button>
        )}
        <span style={{ fontSize: 11.5, color: '#98A2B3' }}>
          {unreadable.length
            ? `${unreadable.length} file${unreadable.length > 1 ? 's' : ''} no converter reads.`
            : files.length
              ? `${summary}: ${groups.length} run${groups.length > 1 ? 's' : ''}.`
              : 'Pick .raw, .mzML or SCIEX .wiff files. Mixing them is fine.'}
        </span>
      </div>
    </div>
  )
}

export function ConvertRawForm({
  params,
  inputNote,
  outputNote,
  advancedOpen,
  onParam,
  onToggle,
  onBrowseInput,
  onAddFiles,
  onRemoveFile,
  onClearFiles,
  onBrowseOutput,
  onToggleAdvanced,
}: Props) {
  const byFiles = params.inputMode === 'files'
  // In list mode each file names its own converter, so the format toggle has
  // nothing to decide and is hidden. `format` still drives the folder-mode copy.
  const isMzml = !byFiles && params.format === 'mzml'
  const isBruker = !byFiles && params.format === 'bruker'
  const isSciex = !byFiles && params.format === 'sciex'
  // Bruker runs are .d folders, which a file list cannot hold, so Bruker is folder-only. A SCIEX .wiff can be in
  // the list: its .wiff.scan is staged with it.
  const folderOnly = isBruker
  const groups = convertGroups(params.inputFiles)
  const listHasWiff = byFiles && groups.some((g) => g.format === 'sciex')
  const sciexOptions = isSciex || listHasWiff
  const unreadable = params.inputFiles.filter((f) => formatOfFile(f) === null)

  // In list mode the converters are handed a staging folder under the system
  // temp directory, so their own <input_dir>/arrow_out default would write
  // there. validateConvertRun requires the field instead of quietly defaulting
  // somewhere nobody would look.
  const defaultOut = byFiles
    ? 'required for a list of files'
    : params.input.trim()
      ? defaultConvertOutput(params)
      : isBruker
        ? '<input folder>/tdfs_out'
        : isSciex
          ? '<input folder>/scxs_out'
          : '<input folder>/arrow_out'

  return (
    <div style={{ display: 'flex', flexDirection: 'column', gap: 14 }}>
      <section style={CARD}>
        {(byFiles || isBruker || isSciex || isMzml) && (
        <p style={{ margin: '0 0 14px', fontSize: 12.5, color: '#667085', lineHeight: 1.5 }}>
          {byFiles ? (
            <>
              Convert <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.raw</code>,{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.mzML</code> and SCIEX{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff</code> files for
              Pioneer. The list can mix them. Each format goes to its own converter, as its own run;
              a <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff</code> needs its{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff.scan</code> beside it.
            </>
          ) : isBruker ? (
            <>
              Convert Bruker timsTOF diaPASEF{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.d</code> folders to{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.tdfs</code> runs, which
              is what Pioneer searches for timsTOF data. Search them with a library built with the
              timsTOF option on.
            </>
          ) : isSciex ? (
            <>
              Convert SCIEX SWATH / ZT Scan DIA{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff</code> runs (each
              with its{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff.scan</code> beside it)
              to{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.scxs</code> runs, which
              Pioneer searches directly. ZT Scan DIA runs are recognised automatically and
              de-summed. Runs that have only a{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff2</code> are not
              supported; convert those to mzML with msConvert.
            </>
          ) : isMzml ? (
            <>
              Convert <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.mzML</code>{' '}
              files to Arrow, which is what Pioneer searches. Runs Pioneer&rsquo;s own converter, so
              it works on any platform. The data must be centroided. Profile-mode spectra are
              skipped. SCIEX data from mzML gives fewer identifications than the same runs from the
              vendor files: if you have the original{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff</code> +{' '}
              <code style={{ fontFamily: "'IBM Plex Mono'", fontSize: 12 }}>.wiff.scan</code>, convert
              those with the SCIEX option instead. ZT Scan DIA runs are affected most, since only the
              vendor files can be de-summed.
            </>
          ) : null}
        </p>
        )}

        {!byFiles && <label style={LABEL}>Format</label>}
        <div style={{ ...SEG_TRACK, marginBottom: 14, display: byFiles ? 'none' : undefined }}>
          <button
            type="button"
            onClick={() => onParam('format', 'raw')}
            style={seg(!isMzml && !isBruker && !isSciex)}
          >
            Thermo .raw
          </button>
          <button
            type="button"
            onClick={() => onParam('format', 'mzml')}
            style={seg(isMzml)}
          >
            .mzML
          </button>
          <button
            type="button"
            onClick={() => onParam('format', 'bruker')}
            style={seg(isBruker)}
          >
            Bruker .d
          </button>
          <button
            type="button"
            onClick={() => onParam('format', 'sciex')}
            style={seg(isSciex)}
          >
            SCIEX .wiff
          </button>
        </div>

        <label style={LABEL}>Input</label>
        {/* A .d bundle is a folder, which the file list cannot hold, so Bruker is
            folder-only: the folder can be one .d or a folder of them. */}
        <div style={{ ...SEG_TRACK, marginBottom: 12, display: folderOnly ? 'none' : undefined }}>
          <button
            type="button"
            onClick={() => onParam('inputMode', 'files')}
            style={seg(byFiles)}
          >
            Files
          </button>
          <button
            type="button"
            onClick={() => onParam('inputMode', 'folder')}
            style={seg(!byFiles)}
          >
            Folder
          </button>
        </div>

        <div data-drop="convertInput">
          {byFiles ? (
            <ConvertFileList
              files={params.inputFiles}
              groups={groups}
              unreadable={unreadable}
              onAdd={onAddFiles}
              onRemove={onRemoveFile}
              onClear={onClearFiles}
            />
          ) : (
            <div style={{ display: 'flex', gap: 8 }}>
              <input
                className="pio-input"
                data-key="convertInput"
                value={params.input}
                onChange={(e) => onParam('input', e.target.value)}
                placeholder={
                  isMzml
                    ? '/path/to/mzml/folder'
                    : isBruker
                      ? '/path/to/run.d or folder'
                      : isSciex
                        ? '/path/to/run.wiff or folder'
                        : '/path/to/raw/folder'
                }
                style={{
                  flex: 1,
                  padding: '9px 12px',
                  borderRadius: 9,
                  font: "13px 'IBM Plex Mono'",
                  outline: 'none',
                  minWidth: 0,
                  border: `1px solid ${inputNote.level === 'error' ? '#E5484D' : '#D7DBE0'}`,
                }}
              />
              <button type="button" className="pio-browse" onClick={onBrowseInput} style={BROWSE}>
                Browse
              </button>
            </div>
          )}
        </div>
        {inputNote.msg && (
          <div style={noteStyle(inputNote)}>
            {inputNote.level ? '\u26a0  ' : ''}
            {inputNote.msg}
          </div>
        )}
      </section>

      <section style={CARD}>
        <div style={{ display: 'flex', alignItems: 'baseline', gap: 12, marginBottom: 14 }}>
          <h2 style={H2}>Output</h2>
        </div>
        <label style={LABEL}>
          Output folder{byFiles ? ' (required)' : ''}
        </label>
        <div data-drop="convertOutput" style={{ display: 'flex', gap: 8 }}>
          <input
            className="pio-input"
            data-key="convertOutput"
            value={params.outputDir}
            onChange={(e) => onParam('outputDir', e.target.value)}
            placeholder={defaultOut}
            style={{
              flex: 1,
              padding: '9px 12px',
              borderRadius: 9,
              font: "13px 'IBM Plex Mono'",
              outline: 'none',
              minWidth: 0,
              border: `1px solid ${outputNote.level === 'error' ? '#E5484D' : '#D7DBE0'}`,
            }}
          />
          <button type="button" className="pio-browse" onClick={onBrowseOutput} style={BROWSE}>
            Browse
          </button>
        </div>
        {outputNote.msg && <div style={noteStyle(outputNote)}>⚠&nbsp; {outputNote.msg}</div>}

        <div
          style={{
            display: folderOnly ? 'none' : 'flex',
            alignItems: 'center',
            justifyContent: 'space-between',
            gap: 14,
            marginTop: 16,
          }}
        >
          <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
            <div style={{ fontSize: 13, fontWeight: 600, color: '#344054' }}>Skip existing</div>
            <InfoDot text="Don't convert a file again if its output is already in the output folder and looks complete." />
          </div>
          <Toggle
            on={params.skipExisting}
            fieldKey="skipExisting"
            onClick={() => onToggle('skipExisting')}
          />
        </div>
      </section>

      <section
        style={{
          background: '#fff',
          border: '1px solid #E7EAEE',
          borderRadius: 13,
          overflow: 'hidden',
        }}
      >
        <button
          type="button"
          className="pio-adv"
          onClick={onToggleAdvanced}
          style={{
            width: '100%',
            display: 'flex',
            alignItems: 'center',
            justifyContent: 'space-between',
            padding: '15px 20px',
            background: 'none',
            border: 'none',
            cursor: 'pointer',
            font: 'inherit',
            textAlign: 'left',
          }}
        >
          <div>
            <div
              style={{
                fontSize: 14,
                fontWeight: 650,
                color: '#1B2A4A',
              }}
            >
              Advanced parameters
            </div>
          </div>
          <span
            style={{
              display: 'flex',
              transition: 'transform .18s',
              transform: advancedOpen ? 'rotate(180deg)' : undefined,
            }}
          >
            <svg width="18" height="18" viewBox="0 0 24 24" fill="none">
              <path
                d="m6 9 6 6 6-6"
                stroke="#667085"
                strokeWidth="2"
                strokeLinecap="round"
                strokeLinejoin="round"
              />
            </svg>
          </span>
        </button>
        {advancedOpen && (
          <div style={{ padding: '4px 20px 20px', borderTop: '1px solid #EEF1F4' }}>
            {/* Disjoint sets, not a shared set with some fields disabled: no
                converter's knobs have a counterpart in another's, so showing
                them greyed out would only suggest otherwise. */}
            {isBruker ? (
              <div style={{ marginTop: 16, fontSize: 11.5, color: '#98A2B3', lineHeight: 1.5 }}>
                None. Slicing uses the settings Pioneer&rsquo;s timsTOF search was validated with.
              </div>
            ) : sciexOptions && !listHasWiff ? (
              <div data-key="convertZtScan" style={{ marginTop: 16 }}>
                {/* ZT Scan DIA is detected per run from the data; this only overrides it. */}
                <label style={LABEL}>ZT Scan DIA</label>
                <div style={SEG_TRACK}>
                  <button type="button" onClick={() => onParam('ztScan', '')} style={seg(params.ztScan === '')}>
                    Detect automatically
                  </button>
                  <button type="button" onClick={() => onParam('ztScan', 'yes')} style={seg(params.ztScan === 'yes')}>
                    Force ZT
                  </button>
                  <button type="button" onClick={() => onParam('ztScan', 'no')} style={seg(params.ztScan === 'no')}>
                    Force not ZT
                  </button>
                </div>
                <div style={{ marginTop: 8, fontSize: 11.5, color: '#98A2B3', lineHeight: 1.5 }}>
                  {params.ztScan === ''
                    ? 'Each run is checked: ZT Scan DIA runs are de-summed and written as <name>.ztd.scxs, others as <name>.scxs.'
                    : 'Override for every run; the log warns where the data disagree. Rarely needed.'}
                </div>
              </div>
            ) : isMzml ? (
              <>
                <div
                  style={{
                    display: 'grid',
                    gridTemplateColumns: '1fr 1fr',
                    gap: 14,
                    alignItems: 'start',
                    marginTop: 16,
                  }}
                >
                  <NumField
                    fieldKey="concurrentFiles"
                    value={params.concurrentFiles}
                    onChange={onParam}
                  />
                </div>
                <div
                  style={{
                    display: 'flex',
                    alignItems: 'center',
                    justifyContent: 'space-between',
                    gap: 14,
                    marginTop: 18,
                  }}
                >
                  <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
                    <div style={{ fontSize: 13, fontWeight: 600, color: '#344054' }}>
                      Include scan headers
                    </div>
                    <InfoDot text="Carry each scan's header into the Arrow file. Searches do not read them and they roughly double the output. Leave off unless something else needs them." />
                  </div>
                  <Toggle
                    on={params.includeScanHeader}
                    fieldKey="includeScanHeader"
                    onClick={() => onToggle('includeScanHeader')}
                  />
                </div>
              </>
            ) : (
              <div
                style={{
                  display: 'grid',
                  gridTemplateColumns: '1fr 1fr',
                  gap: 14,
                  alignItems: 'start',
                  marginTop: 16,
                }}
              >
                <NumField
                  fieldKey="threadsPerFile"
                  value={params.threadsPerFile}
                  onChange={onParam}
                />
              </div>
            )}
            {listHasWiff && (
              <div data-key="convertZtScan" style={{ marginTop: 18 }}>
                <label style={LABEL}>ZT Scan DIA (.wiff files)</label>
                <div style={SEG_TRACK}>
                  <button type="button" onClick={() => onParam('ztScan', '')} style={seg(params.ztScan === '')}>
                    Detect automatically
                  </button>
                  <button type="button" onClick={() => onParam('ztScan', 'yes')} style={seg(params.ztScan === 'yes')}>
                    Force ZT
                  </button>
                  <button type="button" onClick={() => onParam('ztScan', 'no')} style={seg(params.ztScan === 'no')}>
                    Force not ZT
                  </button>
                </div>
                <div style={{ marginTop: 8, fontSize: 11.5, color: '#98A2B3', lineHeight: 1.5 }}>
                  {params.ztScan === ''
                    ? 'Each run is checked: ZT Scan DIA runs are de-summed and written as <name>.ztd.scxs, others as <name>.scxs.'
                    : 'Override for every run; the log warns where the data disagree. Rarely needed.'}
                </div>
              </div>
            )}
          </div>
        )}
      </section>
    </div>
  )
}
