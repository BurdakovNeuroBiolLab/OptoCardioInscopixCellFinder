#!/usr/bin/env python
"""
Run CNMFe on existing DF/F .isxd movies and export the results for the MATLAB scripts.

Use this when the movies have already been through IDPS (or isx_batch_process.py) up to
DF/F, e.g. "<rec>_video-PP-BP-MC-DFF.isxd", and only cell finding is needed:

    DF/F .isxd
      -> spatial binning (isx.preprocess, default 2x2; skipped with --spatial-ds 1)
      -> CNMFe                                         <name>-CNMFE.isxd
      -> event detection + auto accept/reject          <name>-CNMFE-ED.isxd
      -> export:  <name>_cnmfe_celltrace.csv, <name>_cnmfe_celltrace-props.csv,
                  <name>_cnmfe_cellmap.tif (cells only), <name>_cnmfe_cellmap-fov.tif
                  (cells on the field of view), <name>_cnmfe-params.json
                  (duplicate ROIs rejected as in isx_batch_process.py)

<name> is the input file name without .isxd. Outputs go next to each input unless -o is
given (then into the same day/mouse subfolders under that folder).

Folder layout: a folder argument is searched for DFF movies in itself and in every subfolder
whose name is a mouse ID (m + digits, e.g. m945; change with --mouse-pattern), at any depth:

    experiment/
        day 1/  m943/ ...-DFF.isxd     -> exports in experiment/day 1/m943/
                m945/ ...-DFF.isxd
        day 2/  m945/ ...-DFF.isxd

Mouse folders without a DFF movie are reported. --dry-run lists what would be processed. CNMFe parameters default to the Params defaults in isx_batch_process.py, which were
tuned on the lab's nVista3 DF/F movies at spatial binning 2 (cell diameter 11, min corr 0.8,
min PNR 5). If you change --spatial-ds, scale --cell-diameter with it (about 22 at 1).

Needs the `isx` API that ships with IDPS 1.9.x. If it is not installed in the Python
environment, the script looks for it in the default IDPS install folder.

Started without a folder (double-click, Spyder Run/F5, or `python isx_cnmfe_dff.py`), it
opens a folder-selection dialog, then a form with the movies it found and every run
setting, editable before pressing Run; a message box reports the result at the end.

Examples
  python isx_cnmfe_dff.py                               # choose the folder in a dialog
  python isx_cnmfe_dff.py "D:/experiment" --dry-run     # list day/mouse movies found
  python isx_cnmfe_dff.py "D:/experiment"               # run them all
  python isx_cnmfe_dff.py "D:/experiment/day 1"         # one day only
  python isx_cnmfe_dff.py testData
  python isx_cnmfe_dff.py rec1-DFF.isxd rec2-DFF.isxd -o cnmfe_out
  python isx_cnmfe_dff.py testData --min-pnr 6          # stricter cell set
  python isx_cnmfe_dff.py testData --overwrite          # redo existing exports
"""

# ======================= Settings you can change =======================
# Auto accept/reject, run after CNMFe and event detection. A cell is accepted only if it
# passes all three tests; otherwise its Status in _cnmfe_celltrace-props.csv is
# "rejected" (it stays in the exports; plot_cellmap_and_traces.m draws it grey).
AUTO_ACCEPT_REJECT = True   # False: skip this step, so no cell is rejected by it
NUM_COMPONENTS = 1          # keep cells whose ROI is exactly this many connected pieces
MIN_CELL_SIZE = 0           # keep cells larger than this (pixels of the CNMFe movie)
MIN_SNR = 3                 # keep cells with a signal-to-noise ratio above this
# Set any one of the three to None to drop that test.
# SNR is computed from the detected events: a cell with no events has SNR 0, so ANY SNR
# test (even MIN_SNR = 0) rejects it. Use MIN_SNR = None to keep cells without events.
# Ignored when --config is given (the JSON's accept_filters are used instead).
# Duplicate ROIs are rejected separately (turn off with --no-duplicate-rejection).

# Two cell maps are saved: <name>_cnmfe_cellmap.tif (the cells only, black elsewhere) and
# <name>_cnmfe_cellmap-fov.tif, with this projection of the movie CNMFe ran on behind the
# outlines so the whole field of view shows: "standard_deviation" (lens, vessels and active
# cells), "max" or "mean"; None = do not save the -fov map.
CELLMAP_BACKGROUND = "standard_deviation"
# ========================================================================

import argparse
import glob
import json
import logging
import os
import re
import shutil
import sys
import time
from dataclasses import asdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

IDPS_DIRS = [r"C:\Program Files\Inscopix\Data Processing",
             "/Applications/Inscopix Data Processing.app/Contents/API/Python"]


def import_isx():
    """The IDPS 1.9.x `isx` API: from the environment, else from the default install folder."""
    try:
        import isx
        if hasattr(isx, "run_cnmfe") or hasattr(isx, "cnmfe"):
            return isx
    except ImportError:
        pass
    for d in IDPS_DIRS:
        if os.path.isdir(os.path.join(d, "isx")):
            sys.path.insert(0, d)
            sys.modules.pop("isx", None)
            import isx
            if hasattr(isx, "run_cnmfe") or hasattr(isx, "cnmfe"):
                return isx
    sys.exit("Could not import the IDPS 1.9.x `isx` API (needed for CNMFe). Run this from "
             "the IDPS Python environment or set PYTHONPATH to the IDPS install folder.")


isx = import_isx()
import isx_batch_process as pipeline  # noqa: E402  (Params, cell-image reader)
import isxd_numpy  # noqa: E402  (cell map writer)
import cell_quality  # noqa: E402  (duplicate ROI rejection)

log = logging.getLogger("isx_cnmfe_dff")
OWN_SUFFIXES = ("-CNMFE.isxd", "-ED.isxd", "-BIN.isxd")


def is_dff_movie(path):
    b = os.path.basename(path)
    return (b.lower().endswith(".isxd") and "dff" in b.lower()
            and not b.endswith(OWN_SUFFIXES))


def dff_in(folder):
    return sorted(f for f in glob.glob(os.path.join(glob.escape(folder), "*.isxd"))
                  if is_dff_movie(f))


def collect_inputs(paths, recursive, mouse_regex):
    """Expand the arguments into DF/F movies.

    A file is taken as given. For a folder, the DF/F movies (*.isxd with DFF in the name)
    are taken from the folder itself and from every subfolder, at any depth, whose name
    matches mouse_regex (default m<digits>, e.g. "day 1/m945"). With --recursive, every
    subfolder is searched. Mouse folders without a DF/F movie are reported.

    Returns (movie, base folder) pairs, sorted; the base folder is the folder argument the
    movie was found under (the movie's own folder for file arguments). With -o, outputs go
    to the movie's folder relative to its base, so "day 1/m945" keeps its own exports."""
    found = {}
    for p in paths:
        if os.path.isdir(p):
            base = os.path.abspath(p)
            movies = dff_in(p)
            for root, dirs, _ in os.walk(p):
                dirs[:] = sorted(d for d in dirs if not d.endswith("_cnmfe_tmp"))
                for d in dirs:
                    sub = os.path.join(root, d)
                    if recursive or mouse_regex.fullmatch(d):
                        sub_movies = dff_in(sub)
                        if not sub_movies and mouse_regex.fullmatch(d):
                            log.warning("No DFF .isxd file in %s", sub)
                        movies += sub_movies
            for f in movies:
                found.setdefault(os.path.abspath(f), base)
        else:
            files = glob.glob(p, recursive=recursive) if any(c in p for c in "*?[") else [p]
            for f in files:
                if os.path.isfile(f) and f.lower().endswith(".isxd") and not f.endswith(OWN_SUFFIXES):
                    f = os.path.abspath(f)
                    found.setdefault(f, os.path.dirname(f))
            if not files or not any(os.path.isfile(f) for f in files):
                log.warning("Not found, skipped: %s", p)
    # The MATLAB scripts expect one set of exports per recording folder.
    by_dir = {}
    for f in found:
        by_dir.setdefault(os.path.dirname(f), []).append(f)
    for d, fs in by_dir.items():
        if len(fs) > 1:
            log.warning("%d DFF movies in %s; each gets its own exports, but the MATLAB "
                        "scripts expect one per folder", len(fs), d)
    return sorted(found.items())


def out_dir_for(movie, base, out_root):
    """Next to the movie, or under out_root at the movie's path relative to its base."""
    if not out_root:
        return os.path.dirname(movie)
    rel = os.path.relpath(os.path.dirname(movie), base)
    return os.path.normpath(os.path.join(out_root, rel))


def export_paths(movie, out_dir):
    name = os.path.splitext(os.path.basename(movie))[0]
    return [os.path.join(out_dir, f"{name}{s}")
            for s in ("_cnmfe_celltrace.csv", "_cnmfe_celltrace-props.csv", "_cnmfe_cellmap.tif")]


def projection(movie, work, stat):
    """Projection image of the movie (None if stat is None or it fails)."""
    if not stat:
        return None
    out = os.path.join(work, f"projection_{stat}.isxd")
    try:
        if os.path.exists(out):
            os.remove(out)
        log.info("  cell map background: %s projection", stat)
        isx.project_movie(movie, out, stat_type=stat)
        return isx.Image.read(out).get_data()
    except Exception as e:  # the map then shows only the cells
        log.warning("  projection failed (%s); cell map shows only the cells",
                    " ".join(str(e).split()))
        return None


def process(movie, out_dir, P, a):
    """Returns a short status for the summary."""
    name = os.path.splitext(os.path.basename(movie))[0]
    os.makedirs(out_dir, exist_ok=True)
    traces, props, cellmap = export_paths(movie, out_dir)
    if not a.overwrite and all(os.path.exists(p) for p in (traces, props, cellmap)):
        log.info("%s: exports exist, skipped (use --overwrite to redo)", name)
        return "skipped (exports exist)"
    cellset = os.path.join(out_dir, f"{name}-CNMFE.isxd")
    events = os.path.join(out_dir, f"{name}-CNMFE-ED.isxd")
    work = os.path.join(out_dir, f"{name}_cnmfe_tmp")
    os.makedirs(work, exist_ok=True)
    t0 = time.time()
    try:
        m = isx.Movie.read(movie)
        log.info("%s: %d frames, %s px, %.2f Hz", name, m.timing.num_samples,
                 m.spacing.num_pixels, 1 / m.timing.period.secs_float)
        src = movie
        if P.spatial_downsample_factor > 1:
            src = os.path.join(work, f"{name}-CNMFE-BIN.isxd")
            log.info("  binning %dx%d", P.spatial_downsample_factor, P.spatial_downsample_factor)
            isx.preprocess(movie, src, spatial_downsample_factor=P.spatial_downsample_factor,
                           fix_defective_pixels=False)
        for p in (cellset, events):
            if os.path.exists(p):
                os.remove(p)
        log.info("  CNMFe: cell_diameter=%d min_corr=%g min_pnr=%g", P.cell_diameter,
                 P.min_corr, P.min_pnr)
        run_cnmfe = getattr(isx, "run_cnmfe", None) or getattr(isx, "cnmfe")
        run_cnmfe([src], [cellset], output_dir=work, cell_diameter=P.cell_diameter,
                  min_corr=P.min_corr, min_pnr=P.min_pnr,
                  bg_spatial_subsampling=P.bg_spatial_subsampling,
                  ring_size_factor=P.ring_size_factor,
                  gaussian_kernel_size=P.gaussian_kernel_size,
                  closing_kernel_size=P.closing_kernel_size,
                  merge_threshold=P.merge_threshold, processing_mode=P.processing_mode,
                  num_threads=P.num_threads, patch_size=P.patch_size,
                  patch_overlap=P.patch_overlap, output_unit_type=P.output_unit_type)
        n = isx.CellSet.read(cellset).num_cells if os.path.exists(cellset) else 0
        log.info("  %d cells (%.0f s)", n, time.time() - t0)
        if n == 0:
            log.warning("  no cells found: try a lower --min-pnr / --min-corr or check "
                        "--cell-diameter; nothing exported")
            return "no cells found"
        isx.event_detection(input_cell_set_files=[cellset], output_event_set_files=[events],
                            threshold=P.ed_threshold, tau=P.ed_tau,
                            event_time_ref=P.ed_event_time_ref,
                            ignore_negative_transients=P.ed_ignore_negative_transients,
                            accepted_cells_only=P.ed_accepted_cells_only)
        if P.accept_filters:
            log.info("  auto accept/reject: %s",
                     ", ".join(f"{m} {o} {v:g}" for m, o, v in P.accept_filters))
            isx.auto_accept_reject([cellset], [events], filters=P.accept_filters)
        else:
            log.info("  auto accept/reject: off")
        cellmap_fov = cellmap[:-len(".tif")] + "-fov.tif"
        for p in (traces, props, cellmap, cellmap_fov):
            if os.path.exists(p):
                os.remove(p)
        isx.export_cell_set_to_csv_tiff([cellset], traces, "", time_ref=P.export_time_ref,
                                        output_props_file=props)
        cell_images = pipeline.read_cell_images(cellset)
        isxd_numpy.write_cell_map(cellmap, cell_images)
        fov = projection(src, work, a.cellmap_background)
        if fov is not None:
            isxd_numpy.write_cell_map(cellmap_fov, cell_images, background=fov)
        if P.reject_duplicates:
            pairs = cell_quality.reject_duplicates_in_exports(props, traces,
                                                              P.dup_distance_frac,
                                                              P.dup_min_corr)
            log.info("  duplicate ROIs rejected: %s",
                     ", ".join(f"{x} (dup. of {y})" for x, y in pairs) or "none")
        with open(os.path.join(out_dir, f"{name}_cnmfe-params.json"), "w") as f:
            json.dump({"input": movie, **asdict(P)}, f, indent=2)
        log.info("  exported %s_cnmfe_celltrace.csv, _cnmfe_celltrace-props.csv, _cnmfe_cellmap.tif, _cnmfe_cellmap-fov.tif (%.0f s)",
                 name, time.time() - t0)
        return f"done: {n} cells ({(time.time() - t0) / 60:.0f} min)"
    finally:
        if not a.keep_temp:
            shutil.rmtree(work, ignore_errors=True)


class Dialogs:
    """Folder picker and message boxes (tkinter), used when no folder is given."""

    def __init__(self):
        import tkinter as tk
        from tkinter import filedialog, messagebox
        self.filedialog, self.messagebox = filedialog, messagebox
        self.root = tk.Tk()
        self.root.withdraw()
        self.root.attributes("-topmost", True)  # open in front of the console / Spyder

    def choose_folder(self):
        return self.filedialog.askdirectory(
            parent=self.root, mustexist=True,
            title="Select the folder to run CNMFe through (e.g. the experiment or a day folder)")

    def confirm(self, text):
        return self.messagebox.askyesno("Run CNMFe", text, parent=self.root)

    def edit_settings(self, header, movies_text, fields):
        """Form with the run settings, editable; returns {key: value}, or None if cancelled.

        fields: (key, label, kind, value, hint); kind is "int", "float", "opt_int" /
        "opt_float" (blank = None), "bool", or a list of choices."""
        import tkinter as tk
        from tkinter import ttk
        win = tk.Toplevel(self.root)
        win.title("Run CNMFe")
        win.attributes("-topmost", True)
        win.resizable(False, False)
        frm = ttk.Frame(win, padding=12)
        frm.grid(sticky="nsew")
        ttk.Label(frm, text=header, font=("TkDefaultFont", 10, "bold")).grid(
            row=0, column=0, columnspan=3, sticky="w")
        box = tk.Text(frm, height=min(8, max(2, movies_text.count("\n") + 1)), width=70,
                      relief="sunken", borderwidth=1)
        box.insert("1.0", movies_text)
        box.configure(state="disabled")
        box.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(4, 10))
        widgets = {}
        for r, (key, label, kind, value, hint) in enumerate(fields, start=2):
            ttk.Label(frm, text=label).grid(row=r, column=0, sticky="w", padx=(0, 8), pady=2)
            if kind == "bool":
                var = tk.BooleanVar(win, value=bool(value))
                ttk.Checkbutton(frm, variable=var).grid(row=r, column=1, sticky="w")
            elif isinstance(kind, list):
                var = tk.StringVar(win, value=str(value))
                ttk.Combobox(frm, textvariable=var, values=kind, state="readonly",
                             width=20).grid(row=r, column=1, sticky="w")
            else:
                var = tk.StringVar(win, value="" if value is None else f"{value:g}"
                                   if isinstance(value, float) else str(value))
                ttk.Entry(frm, textvariable=var, width=12).grid(row=r, column=1, sticky="w")
            ttk.Label(frm, text=hint, foreground="gray").grid(row=r, column=2, sticky="w",
                                                              padx=(8, 0))
            widgets[key] = (label, kind, var)
        result = {}

        def parse():
            out = {}
            for key, (label, kind, var) in widgets.items():
                v = var.get()
                if kind == "bool" or isinstance(kind, list):
                    out[key] = v
                    continue
                v = v.strip()
                if not v and kind.startswith("opt_"):
                    out[key] = None
                    continue
                try:
                    out[key] = int(v) if kind.endswith("int") else float(v)
                except ValueError:
                    raise ValueError(f"{label}: '{v}' is not a "
                                     f"{'whole ' if kind.endswith('int') else ''}number"
                                     + (" (leave it empty for no test)"
                                        if kind.startswith("opt_") else ""))
            return out

        def ok():
            try:
                result.update(parse())
            except ValueError as e:
                self.messagebox.showerror("Run CNMFe", str(e), parent=win)
                return
            win.destroy()

        def cancel():
            result.clear()
            win.destroy()

        btns = ttk.Frame(frm)
        btns.grid(row=len(fields) + 2, column=0, columnspan=3, sticky="e", pady=(12, 0))
        ttk.Button(btns, text="Run", command=ok).pack(side="left", padx=4)
        ttk.Button(btns, text="Cancel", command=cancel).pack(side="left")
        win.bind("<Return>", lambda e: ok())
        win.bind("<Escape>", lambda e: cancel())
        win.protocol("WM_DELETE_WINDOW", cancel)
        win.grab_set()
        win.focus_force()
        self.root.wait_window(win)
        return result or None

    def info(self, text, error=False):
        (self.messagebox.showerror if error else self.messagebox.showinfo)(
            "Run CNMFe", text, parent=self.root)

    def close(self):
        self.root.destroy()


def short_list(lines, n=25):
    return "\n".join(lines[:n] + ([f"... and {len(lines) - n} more"] if len(lines) > n else []))


def main(argv=None):
    d = pipeline.Params()
    p = argparse.ArgumentParser(description="Run CNMFe on existing DF/F .isxd movies.",
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("inputs", nargs="*",
                   help=".isxd files, or folders: their *.isxd files with DFF in the name, and "
                        "those in mouse subfolders at any depth (e.g. 'day 1/m945'). "
                        "None: a dialog asks for the folder")
    p.add_argument("-o", "--out-dir", default=None,
                   help="output folder, mirroring the day/mouse subfolders (default: next to each movie)")
    p.add_argument("-r", "--recursive", action="store_true",
                   help="search every subfolder, not only mouse folders")
    p.add_argument("--mouse-pattern", default=r"m\d+",
                   help="regular expression a subfolder name must match to be searched "
                        "(case-insensitive, whole name)")
    p.add_argument("-n", "--dry-run", action="store_true",
                   help="only list the movies that would be processed and where outputs go")
    p.add_argument("--config", help="parameter JSON saved by the GUI / isx_batch_process.py")
    # Unset options keep the value from --config (or the Params default).
    p.add_argument("--spatial-ds", type=int,
                   help=f"spatial binning before CNMFe, 1 = none (default {d.spatial_downsample_factor})")
    p.add_argument("--cell-diameter", type=int,
                   help=f"cell diameter in pixels of the binned movie (default {d.cell_diameter})")
    p.add_argument("--min-corr", type=float, help=f"seed correlation threshold (default {d.min_corr})")
    p.add_argument("--min-pnr", type=float, help=f"seed peak-to-noise threshold (default {d.min_pnr})")
    p.add_argument("--merge-threshold", type=float, help=f"(default {d.merge_threshold})")
    p.add_argument("--num-threads", type=int, default=max(d.num_threads, (os.cpu_count() or 4) // 2))
    p.add_argument("--no-duplicate-rejection", action="store_true")
    p.add_argument("--overwrite", action="store_true", help="redo inputs that already have exports")
    p.add_argument("--keep-temp", action="store_true",
                   help="keep the binned movie and CNMFe intermediate files")
    a = p.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")
    if a.config:
        P = pipeline.params_from_json(a.config)
    else:
        P = pipeline.Params()
        tests = [("# Comps", "=", NUM_COMPONENTS), ("Cell Size", ">", MIN_CELL_SIZE),
                 ("SNR", ">", MIN_SNR)]
        P.accept_filters = ([(m, o, v) for m, o, v in tests if v is not None]
                            if AUTO_ACCEPT_REJECT else [])
    for opt, attr in [("spatial_ds", "spatial_downsample_factor"), ("cell_diameter", "cell_diameter"),
                      ("min_corr", "min_corr"), ("min_pnr", "min_pnr"),
                      ("merge_threshold", "merge_threshold")]:
        if getattr(a, opt) is not None:
            setattr(P, attr, getattr(a, opt))
    P.num_threads = a.num_threads
    a.cellmap_background = CELLMAP_BACKGROUND
    if a.no_duplicate_rejection:
        P.reject_duplicates = False

    ui = None
    if not a.inputs:  # started without a folder (double-click, Spyder F5): ask for one
        ui = Dialogs()
        folder = ui.choose_folder()
        if not folder:
            ui.close()
            log.info("No folder selected; nothing to do.")
            return
        a.inputs = [folder]
        log.info("Selected folder: %s", folder)
    try:
        run(a, P, ui)
    finally:
        if ui:
            ui.close()


ACCEPT_TESTS = (("# Comps", "=", "num_components"), ("Cell Size", ">", "min_cell_size"),
                ("SNR", ">", "min_snr"))
BACKGROUNDS = ["standard_deviation", "max", "mean", "none"]


def ask_settings(ui, a, P, movies, lines):
    """Show the movies and the settings in an editable form; apply the edits to P and a.
    Returns False if cancelled."""
    current = {m: v for m, o, v in P.accept_filters}
    auto = bool(P.accept_filters)
    module = {"num_components": NUM_COMPONENTS, "min_cell_size": MIN_CELL_SIZE,
              "min_snr": MIN_SNR}
    # With auto accept/reject off, the boxes show the script's values to start from.
    tests = {key: (current.get(m) if auto else module[key]) for m, _, key in ACCEPT_TESTS}
    as_int = lambda v: None if v is None else int(v)  # noqa: E731
    fields = [
        ("spatial_ds", "Spatial binning", "int", P.spatial_downsample_factor, "1 = none"),
        ("cell_diameter", "Cell diameter (px)", "int", P.cell_diameter,
         "of the binned movie; about 11 at binning 2, 22 at 1"),
        ("min_corr", "Min corr", "float", float(P.min_corr), "seed correlation threshold"),
        ("min_pnr", "Min PNR", "float", float(P.min_pnr), "seed peak-to-noise; higher = fewer cells"),
        ("merge_threshold", "Merge threshold", "float", float(P.merge_threshold), ""),
        ("num_threads", "Threads", "int", P.num_threads, "lower (e.g. 6) if a long movie runs out of memory"),
        ("auto", "Auto accept/reject", "bool", auto, "untick: no cell is rejected by this step"),
        ("num_components", "  # components =", "opt_int", as_int(tests["num_components"]),
         "empty = no test"),
        ("min_cell_size", "  Cell size >", "opt_float", tests["min_cell_size"], "empty = no test"),
        ("min_snr", "  SNR >", "opt_float", tests["min_snr"],
         "empty = no test (cells without events have SNR 0)"),
        ("reject_duplicates", "Reject duplicate ROIs", "bool", P.reject_duplicates, ""),
        ("background", "Field-of-view cell map", BACKGROUNDS, a.cellmap_background or "none",
         "projection behind the -fov map; none = no -fov map"),
        ("overwrite", "Overwrite existing exports", "bool", a.overwrite,
         "redo movies marked [exports exist]"),
    ]
    v = ui.edit_settings(f"Run CNMFe on {len(movies)} DFF movie(s):", "\n".join(lines), fields)
    if v is None:
        return False
    if v["spatial_ds"] < 1 or v["cell_diameter"] < 1 or v["num_threads"] < 1:
        ui.info("Spatial binning, cell diameter and threads must be 1 or more.", error=True)
        return ask_settings(ui, a, P, movies, lines)
    P.spatial_downsample_factor = v["spatial_ds"]
    P.cell_diameter, P.min_corr, P.min_pnr = v["cell_diameter"], v["min_corr"], v["min_pnr"]
    P.merge_threshold, P.num_threads = v["merge_threshold"], v["num_threads"]
    other = [f for f in P.accept_filters if f[0] not in {m for m, _, _ in ACCEPT_TESTS}]
    P.accept_filters = ([(m, o, v[key]) for m, o, key in ACCEPT_TESTS if v[key] is not None]
                        + other) if v["auto"] else []
    P.reject_duplicates = bool(v["reject_duplicates"])
    a.cellmap_background = None if v["background"] == "none" else v["background"]
    a.overwrite = bool(v["overwrite"])
    return True


def run(a, P, ui=None):
    def stop(msg):
        if ui:
            ui.info(msg, error=True)
        sys.exit(msg)

    mouse_regex = re.compile(a.mouse_pattern, re.IGNORECASE)
    movies = collect_inputs(a.inputs, a.recursive, mouse_regex)
    if not movies:
        stop("No DF/F .isxd files found in\n" + "\n".join(a.inputs) + "\n\n(looked for *.isxd "
             f"files with DFF in the name, in the folder and its subfolders matching "
             f"'{a.mouse_pattern}', e.g. m945).")

    def label(movie, base):
        rel = os.path.relpath(os.path.dirname(movie), os.path.dirname(base))
        return os.path.join(rel, os.path.basename(movie))

    log.info("%d movie(s):", len(movies))
    lines = []
    for f, base in movies:
        out = out_dir_for(f, base, a.out_dir)
        done = all(os.path.exists(x) for x in export_paths(f, out))
        tag = "  [exports exist]" if done else ""
        log.info("  %s%s", label(f, base), tag)
        lines.append(os.path.relpath(os.path.dirname(f), os.path.dirname(base)) + tag)
        if a.dry_run:
            log.info("      -> %s", out)
    if a.dry_run:
        if ui:
            ui.info(f"{len(movies)} DFF movie(s) found:\n\n" + short_list(lines))
        return
    if ui and not ask_settings(ui, a, P, movies, lines):
        log.info("Cancelled.")
        return
    log.info("Auto accept/reject: %s", ", ".join(f"{m} {o} {v:g}" for m, o, v in P.accept_filters)
             or "off")
    log.info("CNMFe: cell_diameter=%d min_corr=%g min_pnr=%g spatial binning %d", P.cell_diameter,
             P.min_corr, P.min_pnr, P.spatial_downsample_factor)

    status = []
    for i, (f, base) in enumerate(movies, 1):
        log.info("[%d/%d] %s", i, len(movies), label(f, base))
        try:
            s = process(f, out_dir_for(f, base, a.out_dir), P, a)
        except Exception as e:  # keep going with the other movies
            log.exception("%s failed: %s", os.path.basename(f), e)
            s = "FAILED: " + " ".join(str(e).split())
        status.append((label(f, base), s))
    log.info("Summary:")
    for lab, s in status:
        log.info("  %-60s %s", lab, s)
    failed = [lab for lab, s in status if s.startswith("FAILED")]
    if ui:
        ui.info("Finished.\n\n" + short_list(
            [f"{os.path.dirname(lab)}: {s[:120]}" for lab, s in status]), error=bool(failed))
    if failed:
        sys.exit(f"{len(failed)} movie(s) failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
