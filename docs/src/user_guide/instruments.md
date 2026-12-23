# Tested Instruments

Instruments whose raw files have been converted and searched with Pioneer, using public data sets and in-house runs. Other instruments or acquisition methods from these vendors may work but have not been tested.

## Thermo Fisher

`.raw` files, converted with **Convert** (`pioneer convert-raw`).

| Instrument | Mass analyzer (MS2) | Acquisition tested |
|---|---|---|
| Q Exactive | Orbitrap | DIA, including gas-phase fractionation |
| Q Exactive HF | Orbitrap | DIA, DDA |
| Q Exactive HF-X | Orbitrap | DIA, DDA |
| Orbitrap Exploris 480 | Orbitrap | DIA |
| Orbitrap Eclipse | Orbitrap | DIA |
| Orbitrap Astral | Astral | DIA and DDA, including 250 pg single-cell inputs |

## Bruker

`.d` folders, converted with **Convert** (`pioneer convert-bruker`).

| Instrument | Mass analyzer (MS2) | Acquisition tested |
|---|---|---|
| timsTOF Pro | TIMS-QTOF | diaPASEF |
| timsTOF Pro 2 | TIMS-QTOF | diaPASEF |
| timsTOF SCP | TIMS-QTOF | diaPASEF |
| timsTOF HT | TIMS-QTOF | diaPASEF, Thin-diaPASEF |
| timsTOF Ultra | TIMS-QTOF | diaPASEF, ddaPASEF (250 pg) |
| timsTOF Ultra 2 | TIMS-QTOF | diaPASEF, including single-cell inputs |
| timsTOF Ultra AIP | TIMS-QTOF | diaPASEF |

Bruker data must be searched with a library built with the **Bruker timsTOF library** option, which adds ion mobility.

## SCIEX

`.wiff` files with their `.wiff.scan` files, converted with **Convert** (`pioneer convert-sciex`).

| Instrument | Mass analyzer (MS2) | Acquisition tested |
|---|---|---|
| ZenoTOF 7600 | QTOF | SWATH |
| ZenoTOF 8600 | QTOF | ZT Scan DIA |
| TripleTOF 6600 | QTOF | SWATH |
| TripleTOF 5600+ | QTOF | SWATH |
| TripleTOF 5600 | QTOF | SWATH |

`.wiff2` files are not supported; convert them to mzML with msConvert and use **Convert** with the mzML format.

ZT Scan DIA runs are recognised automatically, run by run, and de-summed during conversion (written as `<name>.ztd.scxs`); no setting is needed. Convert SCIEX data from the `.wiff` + `.wiff.scan` whenever you have them, not from mzML: SCIEX runs searched from mzML give fewer identifications than the same runs converted from the vendor files. mzML files from SCIEX are still converted and searched, with a warning. ZT Scan DIA runs are affected most: msConvert output cannot be de-summed, so both results and search times are sub-optimal.

## Other Instruments

Centroided `.mzML` files from other instruments can be converted with **Convert** (`pioneer convert-mzml`).
