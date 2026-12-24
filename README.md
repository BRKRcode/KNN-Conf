# KNN-Conf

## GUI

Run `python KNNconf.py`. The GUI lets you choose a target spectrum, a
reference folder, K nearest neighbors, and up to five inclusive wavelength
ranges. It reports the nearest spectra and one CI per preprocessing method
(first derivative, standard SNV, and first derivative plus SNV). Each CI is
the maximum slide-7 Q value across all wavelengths selected by the ranges.
The program reports all three results without automatically choosing a best
method.

After an analysis, choose a destination folder and use **Copy listed files**
to copy the neighbor spectra shown in the active preprocessing tab. For
filename conflicts, the GUI lets you skip existing files or overwrite them.

CSV files must contain two columns: wavelength and signal. The target and
reference spectra must use the same wavelength grid. CSV support uses only
Python's standard library.

OPUS absorbance spectra are loaded through
`read_opus(file).a.wn` and `.a.y`; OPUS references are found recursively with
`find_opus_files`. Install the `brukeropus` package for the same Python
interpreter that runs the GUI:

```bash
python -m pip install brukeropus
```

Pandas is not required. To start the GUI on Windows, open Command Prompt in
the folder containing `KNNconf.py` and run:

```bat
python KNNconf.py
```

## Build a standalone Windows app

Build the executable on Windows (PyInstaller does not cross-build a Windows
`.exe` from Linux or macOS). Install the build-time packages in the Python
environment you want to use for building:

```bat
python -m pip install pyinstaller brukeropus
```

Then double-click `build_windows.bat` or run it from Command Prompt. The
standalone executable will be created as `KNNconf.exe` on the current
Windows user's Desktop (including a redirected Desktop folder when Windows
reports one). The computer running that executable does not need Python,
PyInstaller, or `brukeropus`. The app still reads the user's selected
CSV/OPUS files and does not bundle the repository's example spectra.

## Command-line CSV tool

`knn_conformity.py` is the earlier command-line version for CSV spectra. For
example:

```bash
python knn_conformity.py \
  --target "CSV_Group1/Sample 1.0.csv" \
  --reference-dir CSV_Group1 --reference-dir CSV_Group2 \
  --neighbors 5
```
