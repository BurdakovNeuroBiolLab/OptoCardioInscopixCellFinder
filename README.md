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
| `isx_cnmfe_dff.py` | CNMFe only, on existing DF/F `.isxd` movies, with the same exports |
| `isxd_numpy.py` | Reads/writes `.isxd` and re-implements the IDPS steps in NumPy/SciPy |
| `isx_viewer.py` | Viewer for processed results: cell map, traces, cell images |
| `cell_quality.py` | Cell likelihood score and duplicate-ROI rejection (viewer and pipeline) |

## Outputs

| Output | Contents |
|---|---|
| `<name>_celltrace.csv` | Cell traces (IDPS format: names row, status row, time + one column per cell) |
| `<name>_celltrace-props.csv` | Cell props (Name, Status, ColorR/G/B, CentroidX/Y, NumComponents, Size) |
| `<name>_cellmap.tif` | Cell map with the ROI outlines in white |
| `<name>_cellmap-fov.tif` | The same outlines on the standard-deviation projection of the movie (whole field of view) |
| `<name>_cellimage_C00.tif` … | One image per cell |
| `<name>_events.csv` | Detected events |

`<name>` is the movie's file name (independent mode) or the series name.

Defaults are the IDPS defaults, except spatial downsampling (2) and the
CNMFe seed settings: cell diameter 11 and minimum peak-to-noise ratio 5
(IDPS: 7 and 10). These were tuned on nVista3 test recordings at spatial
downsampling 2, where the IDPS defaults found no cells; use 6 for a stricter
cell set, and scale the diameter with the downsampling factor (about 22 at 1).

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

**CNMFe on existing DF/F movies** (`isx_cnmfe_dff.py`)

For movies already processed up to DF/F (e.g. `<rec>_video-PP-BP-MC-DFF.isxd`
from IDPS), this runs only cell finding: 2×2 spatial binning, CNMFe, event
detection, auto accept/reject, and the same exports as the pipeline, with
`cnmfe` in every name (`<name>_cnmfe_celltrace.csv`,
`<name>_cnmfe_celltrace-props.csv`, `<name>_cnmfe_cellmap.tif`, plus the cell
set `<name>-CNMFE.isxd` and events `<name>-CNMFE-ED.isxd`; duplicate ROIs
rejected), written next to each movie unless `-o` is given. The MATLAB scripts
still find them, since they match on the endings.
`<name>` is the movie's file name. A folder argument takes the `*.isxd` files
with `DFF` in the name from the folder itself and from every mouse subfolder
(name `m` + digits, e.g. `m945`) at any depth, so a whole experiment can be
run at once:

```
experiment/
    day 1/  m943/ <rec>-DFF.isxd   -> exports in experiment/day 1/m943/
            m945/ <rec>-DFF.isxd
    day 2/  m945/ <rec>-DFF.isxd
```

Mouse folders without a DFF movie are reported; other subfolders are ignored
(`--recursive` searches all of them, `--mouse-pattern` changes the folder-name
rule). `--dry-run` lists the movies and output folders without running. With
`-o`, the day/mouse subfolders are recreated under that folder. Movies that
already have exports are skipped unless `--overwrite`, so an interrupted run
can be restarted; a movie that fails is reported in the summary at the end and
the others still run. The CNMFe settings are the `Params` defaults (cell diameter 11,
min corr 0.8, min PNR 5 at binning 2); `--min-pnr 6` gives a stricter cell set.
The settings used are saved as `<name>_cnmfe-params.json`. Needs the IDPS
1.9.x `isx` API; if it is not installed in the environment, the script loads
it from the default IDPS install folder. A 28-minute nVista3 recording took
about 30 minutes on the lab PC (32 cores).

Settings at the top of the script (edit and save before running):

- `AUTO_ACCEPT_REJECT`, `NUM_COMPONENTS` (1), `MIN_CELL_SIZE` (0), `MIN_SNR` (3):
  a cell is accepted only if its ROI is one piece, it is larger than the
  minimum size and its SNR is above `MIN_SNR`. Otherwise its status is
  `rejected`; it stays in the exports, and `plot_cellmap_and_traces.m` draws it
  grey with no trace. SNR comes from the detected events, so a cell with no
  events has SNR 0 and fails any SNR test, even `MIN_SNR = 0`; set a test to
  `None` to drop it, or `AUTO_ACCEPT_REJECT = False` to skip the step.
- `CELLMAP_BACKGROUND` (`"standard_deviation"`): two cell maps are saved,
  `<name>_cnmfe_cellmap.tif` (the cells only, black elsewhere) and
  `<name>_cnmfe_cellmap-fov.tif` (the same outlines on this projection of the
  movie, so the whole field of view shows); `"max"` or `"mean"` give other
  projections, `None` saves only the cells-only map.

`isx_batch_process.py` likewise saves `<name>_cellmap.tif` and
`<name>_cellmap-fov.tif` (standard-deviation projection of the movie it found
the cells in). `plot_cellmap_and_traces.m` shows the `-fov` map when there is
one; set `showFieldOfView = false` at its top (or in a parent script) for the
cells-only map.

Started without a folder (Spyder Run/F5, or `python isx_cnmfe_dff.py`), it
opens a folder-selection dialog, then a form listing the movies it found with
every run setting editable (binning, cell diameter, min corr, min PNR, merge
threshold, threads, the auto accept/reject tests, duplicate rejection, the
field-of-view map and overwrite); Run starts with those values, Cancel stops; progress is printed in the console and a message box reports the
result per movie at the end.

```
python isx_cnmfe_dff.py
python isx_cnmfe_dff.py "D:/experiment" --dry-run
python isx_cnmfe_dff.py "D:/experiment"
python isx_cnmfe_dff.py testData
python isx_cnmfe_dff.py rec1-DFF.isxd rec2-DFF.isxd -o cnmfe_out --min-pnr 6
python isx_cnmfe_dff.py --help
```

Load an `.isxd` file in Python:

```python
import isxd_numpy as ix
mov = ix.IsxdMovie("rec.isxd")       # mov.shape, mov.period
frames = mov.get_frames(0, 100)      # float32 (frames, height, width)
```
