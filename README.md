# OptoCardioInscopixCellFinder: Inscopix batch processing (Python)

Processes raw Inscopix `.isxd` movies with the steps of Inscopix Data Processing (IDPS)
1.9.x, for any number of files:

preprocess → spatial filter → motion correction (mean-image reference) → crop
to the valid area → DF/F → PCA-ICA or CNMFe → event detection → auto
accept/reject → export.

The exports are named so that [OptoCardioInscopixAnalysisExtractCellsAndHeartRate](https://github.com/BurdakovNeuroBiolLab/OptoCardioInscopixAnalysisExtractCellsAndHeartRate)
(`A_Parent_Align_Heka_Pupil_Inscopix` / `plot_cellmap_and_traces`) finds them:
copy them into the recording folder next to the HEKA and pupil files.

## Files

All files are in this folder and must stay together.

| File | Contents |
|---|---|
| `isx_batch_gui.py` | GUI: select `.isxd` files, set parameters, batch process |
| `isx_batch_process.py` | Batch pipeline (command line), IDPS 1.9.x steps |
| `isxd_numpy.py` | Reads/writes `.isxd` and re-implements the IDPS steps in NumPy/SciPy |
| `isx_viewer.py` | Viewer for processed results: cell map, traces, cell images |
| `cell_quality.py` | Cell likelihood score and duplicate-ROI rejection (viewer and pipeline) |

## Outputs

| Output | Contents |
|---|---|
| `<name>_celltrace.csv` | Cell traces (IDPS format: names row, status row, time + one column per cell) |
| `<name>_celltrace-props.csv` | Cell props (Name, Status, ColorR/G/B, CentroidX/Y, NumComponents, Size) |
| `<name>_cellmap.tif` | Cell map with the ROI outlines in white |
| `<name>_cellimage_C00.tif` … | One image per cell |
| `<name>_events.csv` | Detected events |

`<name>` is the movie's file name (independent mode) or the series name.

Defaults are the IDPS defaults, except spatial downsampling (2).

**GUI**

```
python isx_batch_gui.py
```

In Spyder, open `isx_batch_gui.py` (or `isx_viewer.py`) and press Run (F5):
started from Spyder's console or Jupyter, the window opens as its own process,
so no "Execute in an external system terminal" setting is needed and the
console stays free. If the window cannot start, the error is printed in the
console.

Add files or folders, choose an output folder, set any parameter (every IDPS
1.9.x parameter has a field with an explanation) and press Run. Settings can be
saved/loaded as JSON; each run also saves its parameters as
`params_<date-time>.json` in the output folder. Cancel stops at once; the
interrupted step is redone on the next run.

**Rerunning with changed settings** only redoes what changed. Each output
folder keeps `<name>_steps.json`, recording which settings and earlier results
produced each step's output. A step runs again when its own settings changed,
an earlier step was redone, or its output is missing; otherwise the existing
output is reused. For example, a new number of ICs or cell diameter reruns
cell identification, event detection, accept/reject and export only; a new
spatial downsampling reruns everything. Unticked steps reuse their existing
output (the log warns if it was made with other settings). "Overwrite" redoes
every ticked step.

**Viewing results**

"View results…" in the GUI (or `python isx_viewer.py <folder>`) opens every
`*_celltrace.csv` found in the folder and its subfolders, with its props and
cell map; IDPS exports work too. The "Result" menu lists them newest first and
opens the most recently processed one; results made with the NumPy backend's
old PCA-ICA (before traces were the IC time courses) are flagged in red.

- Left: the cell map with all ROI outlines in yellow. Click anywhere inside an
  ROI to select or deselect it; mouse wheel zooms around the cursor, dragging pans, and
  +/−/Fit above the map do the same. "Show unselected ROIs" off leaves only
  the selected outlines.
- Right, bottom: the traces, most likely cell first, 10 at a time (scroll for
  more), each with two check boxes. The left box selects the cell: its trace and outline get their
  own colour (several cells at once). The right box shows that cell's image
  above (one at a time), or "Cell Images Not Found" if no per-cell TIFFs were
  saved.
- "Hide rejected cells" hides rejected traces and outlines, except cells you
  selected. "Reject duplicates" (on by default) rejects duplicate ROIs, marked
  "dup" (see below).
- "Save traces…" writes the trace matrix of all cells with the selection:
  CSV (header rows: cell names, software status, software rejected 1/0,
  rejection reason, likelihood rank, user selected 1/0, selection colour; then
  time + one column per cell) or, with
  SciPy installed, a MATLAB `.mat` file (`t`, `traces`, `cellNames`,
  `softwareStatus`, `softwareRejected`, `rejectReason`, `likelihoodRank`,
  `likelihoodScore`, `userSelected`, `selectionColour`, `centroidX`, `centroidY`). The default name,
  `<name>_celltrace-selection.csv`, does not clash with the `*celltrace.csv`
  the MATLAB scripts look for.

**Matching IDPS 1.9** (NumPy backend). The default parameters (`Params` in
`isx_batch_process.py`, also used by the GUI and CLI) reproduce the lab's IDPS
processing: on m945, m949 and m954, 19-33 components per recording match an
IDPS cell (trace r > 0.5, centroid within 10 px), and almost none lie on the
lens border. Defaults that differ from the IDPS GUI defaults are marked there.

- "Fix defective pixels" is a 3×3 median filter over every pixel, as in IDPS
  (the PP movie equals IDPS's exactly).
- "Subtract global minimum" adds one constant (the input movie's mean
  intensity) to the band-passed movie instead of shifting its minimum to 0.
  IDPS output also keeps a large baseline (about 1155 on nVista data); with a
  baseline near 0, dF/F divides by a small, uneven F0 and PCA-ICA finds dim
  lens-edge pixels instead of cells.
- Spatial-filter cutoffs are entered as in IDPS (for the full-resolution
  movie). Internally they are multiplied by 2 × the spatial downsample factor,
  which reproduces IDPS's filtered movie (r ≈ 0.96 on nVista data). Before this,
  0.005 at downsampling 2 left the vignetting in and the lens border dominated.
  Motion-correction band-pass cutoffs are used as given.

**DF/F baseline floor**: F0 is kept at or above 20% of its median
(`DFF_F0_FLOOR_FRAC` in `isxd_numpy.py`) so pixels with a baseline near 0 do
not dominate; the log reports how many pixels this affects.

**Cell likelihood and duplicate ROIs** (`cell_quality.py`)

Each ROI gets a score: log(1 + SNR) of its trace (slow drift removed; SNR =
99.9th percentile minus median, over the frame-to-frame noise), minus 0.5 per
extra component, minus 0.5 × |log(Size / median Size)|, plus 1 if accepted or
minus 3 if rejected. Two ROIs whose centroids are closer than 0.25 × the
average cell diameter (mean props Size) are the same cell unless their traces
correlate less than 0.5 (substantially different firing): the higher-scoring
one is kept, the other rejected as "duplicate of Cxx". The pipeline applies
this to the exported `*_celltrace-props.csv` (Status, new RejectReason column)
and the status row of `*_celltrace.csv`, so the MATLAB scripts see it; the
distance fraction and correlation are in the GUI's Accept/reject section.

**Command line**

```
python isx_batch_process.py data/*.isxd -o processed
python isx_batch_process.py seg1.isxd seg2.isxd -o out --mode series
python isx_batch_process.py data/ -o out --config params.json
python isx_batch_process.py --help
```

**Several files**

- `independent` (default): each file is its own session, in its own output folder.
- `series`: the files are segments of one recording (same field of view); they
  share the motion-correction reference, F0, the cell set and accept/reject
  decisions, and export to one CSV with real time gaps.

**Backends**

- `isx`: the Python API shipped with IDPS 1.9.x. Results identical to IDPS.
  Run the GUI from that environment, or set its "Python" field to that
  environment's interpreter.
- `numpy`: no Inscopix software needed (`pip install numpy scipy tifffile`).
  Reads the binary `.isxd` format directly and re-implements the steps, so
  results are close to, but not identical with, IDPS. No CNMFe; event sets
  are written in this code's own format (use the CSV export).
- `auto` (default): `isx` if installed, otherwise `numpy`.

Load an `.isxd` file in Python:

```python
import isxd_numpy as ix
mov = ix.IsxdMovie("rec.isxd")       # mov.shape, mov.period
frames = mov.get_frames(0, 100)      # float32 (frames, height, width)
```
