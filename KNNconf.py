#!/usr/bin/env python3
"""Standalone GUI for KNN spectral conformity with selectable preprocessing."""

from __future__ import annotations

import csv
import math
import queue
import shutil
import threading
import tkinter as tk
from dataclasses import dataclass
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Sequence


METHODS = (
    ("First derivative", "first_derivative"),
    ("Standard SNV", "snv"),
    ("First derivative + SNV", "first_derivative_snv"),
)


@dataclass(frozen=True)
class Spectrum:
    path: Path
    wavelengths: tuple[float, ...]
    values: tuple[float, ...]


@dataclass(frozen=True)
class MethodResult:
    ci: float
    neighbors: list[tuple[float, Path]]


def validate_spectrum(
    path: Path, wavelengths: Sequence[float], values: Sequence[float]
) -> Spectrum:
    if len(wavelengths) != len(values):
        raise ValueError(f"{path}: wavelength and signal columns have different lengths")
    if len(wavelengths) < 2:
        raise ValueError(f"{path}: expected at least two numeric data points")
    if not all(math.isfinite(value) for value in wavelengths):
        raise ValueError(f"{path}: wavelengths must be finite")
    if not all(math.isfinite(value) for value in values):
        raise ValueError(f"{path}: signal values must be finite")

    steps = [
        right - left for left, right in zip(wavelengths, wavelengths[1:])
    ]
    if not (all(step > 0 for step in steps) or all(step < 0 for step in steps)):
        raise ValueError(f"{path}: wavelengths must be strictly monotonic")

    return Spectrum(
        path,
        tuple(float(value) for value in wavelengths),
        tuple(float(value) for value in values),
    )


def load_csv_spectrum(path: Path) -> Spectrum:
    wavelengths: list[float] = []
    values: list[float] = []
    first_record = True

    with path.open(newline="", encoding="utf-8-sig") as file:
        for line_number, row in enumerate(csv.reader(file), start=1):
            if not row or all(not cell.strip() for cell in row):
                continue

            is_first_record = first_record
            first_record = False
            if len(row) != 2:
                raise ValueError(f"{path}:{line_number}: expected two CSV columns")

            try:
                wavelength, value = (float(cell.strip()) for cell in row)
            except ValueError:
                if is_first_record:
                    continue
                raise ValueError(
                    f"{path}:{line_number}: expected numeric wavelength and signal"
                )

            if not math.isfinite(wavelength) or not math.isfinite(value):
                raise ValueError(f"{path}:{line_number}: values must be finite")
            wavelengths.append(wavelength)
            values.append(value)

    return validate_spectrum(path, wavelengths, values)


def load_opus_spectrum(path: Path) -> Spectrum:
    try:
        from brukeropus import read_opus
    except ImportError as error:
        raise ValueError(
            "Reading OPUS files requires the brukeropus package. Install it with "
            "'python -m pip install brukeropus' using the same Python that runs this GUI."
        ) from error

    try:
        opus_info = read_opus(str(path))
        return validate_spectrum(path, opus_info.a.wn, opus_info.a.y)
    except (AttributeError, TypeError) as error:
        raise ValueError(
            f"{path}: could not find absorbance wavenumbers and values "
            "at read_opus(file).a.wn and .a.y"
        ) from error
    except Exception as error:
        raise ValueError(f"Could not read OPUS spectrum {path}: {error}") from error


def load_spectrum(path: Path) -> Spectrum:
    if path.suffix.lower() == ".csv":
        return load_csv_spectrum(path)
    return load_opus_spectrum(path)


def collect_reference_paths(reference_folder: Path) -> list[Path]:
    paths = {
        path.resolve()
        for path in reference_folder.rglob("*.csv")
        if path.is_file()
    }

    try:
        from brukeropus import find_opus_files
    except ImportError:
        has_non_csv_files = any(
            path.is_file() and path.suffix.lower() != ".csv"
            for path in reference_folder.rglob("*")
        )
        if has_non_csv_files:
            raise ValueError(
                "The reference folder contains non-CSV files, but OPUS discovery "
                "requires the brukeropus package. Install it with "
                "'python -m pip install brukeropus'."
            )
        return sorted(paths, key=str)

    try:
        opus_paths = find_opus_files(str(reference_folder), recursive=True)
    except Exception as error:
        raise ValueError(f"Could not search for OPUS files: {error}") from error
    paths.update(Path(path).resolve() for path in opus_paths)
    return sorted(paths, key=str)


def first_derivative(spectrum: Spectrum) -> tuple[float, ...]:
    """Estimate d(signal)/d(wavelength), including nonuniform wavelength grids."""
    x = spectrum.wavelengths
    y = spectrum.values
    derivative = [(y[1] - y[0]) / (x[1] - x[0])]

    for index in range(1, len(x) - 1):
        h0 = x[index] - x[index - 1]
        h1 = x[index + 1] - x[index]
        derivative.append(
            -h1 / (h0 * (h0 + h1)) * y[index - 1]
            + (h1 - h0) / (h0 * h1) * y[index]
            + h0 / (h1 * (h0 + h1)) * y[index + 1]
        )

    derivative.append((y[-1] - y[-2]) / (x[-1] - x[-2]))
    return tuple(derivative)


def standard_snv(values: Sequence[float]) -> tuple[float, ...]:
    """Standard normal variate: center each spectrum and divide by its std dev."""
    mean = math.fsum(values) / len(values)
    variance = math.fsum((value - mean) ** 2 for value in values) / len(values)
    standard_deviation = math.sqrt(variance)
    if standard_deviation == 0:
        raise ValueError("SNV is undefined for a constant spectrum")
    return tuple((value - mean) / standard_deviation for value in values)


def parse_ranges(
    range_texts: Sequence[tuple[str, str]], wavelengths: Sequence[float]
) -> list[tuple[float, float]]:
    ranges: list[tuple[float, float]] = []
    for start_text, end_text in range_texts:
        if not start_text.strip() and not end_text.strip():
            continue
        if not start_text.strip() or not end_text.strip():
            raise ValueError("Enter both endpoints for each wavelength range.")
        try:
            start = float(start_text)
            end = float(end_text)
        except ValueError:
            raise ValueError("Wavelength range endpoints must be numbers.")
        if not math.isfinite(start) or not math.isfinite(end) or start > end:
            raise ValueError("Each range must have finite endpoints with From <= To.")
        ranges.append((start, end))

    if not ranges:
        raise ValueError("Enter at least one wavelength range.")

    selected_count = sum(
        1 for wavelength in wavelengths
        if any(start <= wavelength <= end for start, end in ranges)
    )
    if selected_count < 2:
        raise ValueError(
            "The selected ranges must include at least two measured wavelengths."
        )
    return ranges


def select_indices(
    wavelengths: Sequence[float], ranges: Sequence[tuple[float, float]]
) -> list[int]:
    return [
        index
        for index, wavelength in enumerate(wavelengths)
        if any(start <= wavelength <= end for start, end in ranges)
    ]


def preprocess_selected(
    spectrum: Spectrum, method: str, indices: Sequence[int]
) -> tuple[float, ...]:
    if method == "snv":
        selected = [spectrum.values[index] for index in indices]
        return standard_snv(selected)

    derivative = first_derivative(spectrum)
    selected_derivative = [derivative[index] for index in indices]
    if method == "first_derivative":
        return tuple(selected_derivative)
    if method == "first_derivative_snv":
        return standard_snv(selected_derivative)
    raise ValueError(f"Unknown preprocessing method: {method}")


def euclidean_distance(left: Sequence[float], right: Sequence[float]) -> float:
    return math.sqrt(math.fsum((a - b) ** 2 for a, b in zip(left, right)))


def calculate_ci(
    target: Sequence[float],
    references: Sequence[Sequence[float]],
) -> float:
    if len(references) < 2:
        raise ValueError("At least two neighbors are needed to calculate CI.")

    maximum_q = -math.inf
    count = len(references)

    for index in range(len(target)):
        mean = math.fsum(reference[index] for reference in references) / count
        variance = math.fsum(
            (reference[index] - mean) ** 2 for reference in references
        ) / count
        deviation = math.sqrt(variance)
        if deviation == 0:
            continue

        q_value = (target[index] - mean) / deviation
        if q_value > maximum_q:
            maximum_q = q_value

    if maximum_q == -math.inf:
        raise ValueError("Reference neighbors have zero variance in selected ranges.")
    return maximum_q


def analyze(
    target_path: Path,
    reference_folder: Path,
    neighbor_count: int,
    ranges: Sequence[tuple[float, float]],
) -> dict[str, MethodResult]:
    if neighbor_count < 2:
        raise ValueError("K must be at least 2.")
    if not reference_folder.is_dir():
        raise ValueError(f"Reference folder does not exist: {reference_folder}")

    target = load_spectrum(target_path)
    indices = select_indices(target.wavelengths, ranges)
    reference_paths = [
        path
        for path in collect_reference_paths(reference_folder)
        if path != target.path.resolve()
    ]
    if neighbor_count > len(reference_paths):
        raise ValueError(
            f"K is {neighbor_count}, but only {len(reference_paths)} other CSV/OPUS "
            "spectra were found in the reference folder."
        )

    references = [load_spectrum(path) for path in reference_paths]
    for reference in references:
        if reference.wavelengths != target.wavelengths:
            raise ValueError(
                f"{reference.path} has a different wavelength grid than the target. "
                "Resample spectra to a common grid before analysis."
            )

    results: dict[str, MethodResult] = {}
    for label, method in METHODS:
        target_processed = preprocess_selected(target, method, indices)
        reference_processed = [
            preprocess_selected(reference, method, indices)
            for reference in references
        ]

        target_selected = target_processed
        reference_selected = reference_processed
        ranked = [
            (
                euclidean_distance(target_selected, values),
                reference.path,
                values,
            )
            for reference, values in zip(references, reference_selected)
        ]
        ranked.sort(key=lambda item: (item[0], str(item[1])))
        nearest = ranked[:neighbor_count]
        ci = calculate_ci(
            target_selected,
            [values for _, _, values in nearest],
        )
        results[method] = MethodResult(
            ci,
            [(distance, path) for distance, path, _ in nearest],
        )
    return results


class ConformityApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title("KNN Spectral Conformity")
        self.root.minsize(800, 570)

        self.target_var = tk.StringVar()
        self.folder_var = tk.StringVar()
        self.copy_folder_var = tk.StringVar()
        self.neighbors_var = tk.StringVar(value="5")
        self.conflict_var = tk.StringVar(value="Skip existing files")
        self.status_var = tk.StringVar(
            value="Choose the target, reference folder, K, and wavelength ranges."
        )
        self.copy_status_var = tk.StringVar()
        self.range_vars = [
            (tk.StringVar(), tk.StringVar()) for _ in range(5)
        ]
        self.results: queue.Queue[
            tuple[dict[str, MethodResult] | None, str | None]
        ] = queue.Queue()
        self.copy_results: queue.Queue[tuple[int, int, list[str]]] = queue.Queue()
        self.latest_results: dict[str, MethodResult] | None = None
        self.tab_methods: dict[str, str] = {}

        self._build_interface()

    def _build_interface(self) -> None:
        frame = ttk.Frame(self.root, padding=14)
        frame.pack(fill="both", expand=True)
        frame.columnconfigure(1, weight=1)
        frame.rowconfigure(6, weight=1)

        ttk.Label(frame, text="Target spectrum CSV or OPUS:").grid(
            row=0, column=0, sticky="w", pady=4
        )
        ttk.Entry(frame, textvariable=self.target_var).grid(
            row=0, column=1, sticky="ew", padx=8, pady=4
        )
        ttk.Button(frame, text="Browse...", command=self._choose_target).grid(
            row=0, column=2, pady=4
        )

        ttk.Label(frame, text="Reference folder:").grid(
            row=1, column=0, sticky="w", pady=4
        )
        ttk.Entry(frame, textvariable=self.folder_var).grid(
            row=1, column=1, sticky="ew", padx=8, pady=4
        )
        ttk.Button(frame, text="Browse...", command=self._choose_folder).grid(
            row=1, column=2, pady=4
        )

        ttk.Label(frame, text="Nearest neighbors (K):").grid(
            row=2, column=0, sticky="w", pady=4
        )
        ttk.Spinbox(
            frame, from_=2, to=100000, textvariable=self.neighbors_var, width=8
        ).grid(row=2, column=1, sticky="w", padx=8, pady=4)

        ranges_frame = ttk.LabelFrame(
            frame, text="Wavelength ranges (inclusive; used for distances and CI)", padding=8
        )
        ranges_frame.grid(
            row=3, column=0, columnspan=3, sticky="ew", pady=(8, 4)
        )
        ttk.Label(ranges_frame, text="Range").grid(row=0, column=0, padx=4)
        ttk.Label(ranges_frame, text="From").grid(row=0, column=1, padx=4)
        ttk.Label(ranges_frame, text="To").grid(row=0, column=2, padx=4)
        for index, (start_var, end_var) in enumerate(self.range_vars, start=1):
            ttk.Label(ranges_frame, text=str(index)).grid(
                row=index, column=0, padx=4, pady=2
            )
            ttk.Entry(ranges_frame, textvariable=start_var, width=16).grid(
                row=index, column=1, padx=4, pady=2
            )
            ttk.Entry(ranges_frame, textvariable=end_var, width=16).grid(
                row=index, column=2, padx=4, pady=2
            )
        ttk.Label(
            ranges_frame,
            text="Leave unused rows blank. Use the same wavelength units as column 1.",
        ).grid(row=6, column=0, columnspan=3, sticky="w", padx=4, pady=(4, 0))

        self.run_button = ttk.Button(
            frame,
            text="Run all three preprocessing methods",
            command=self._run,
        )
        self.run_button.grid(
            row=4, column=0, columnspan=3, sticky="ew", pady=(8, 6)
        )

        copy_frame = ttk.LabelFrame(
            frame, text="Copy neighbors from the active method tab", padding=8
        )
        copy_frame.grid(
            row=5, column=0, columnspan=3, sticky="ew", pady=(4, 8)
        )
        copy_frame.columnconfigure(1, weight=1)
        ttk.Label(copy_frame, text="Destination folder:").grid(
            row=0, column=0, sticky="w", padx=4, pady=3
        )
        ttk.Entry(copy_frame, textvariable=self.copy_folder_var).grid(
            row=0, column=1, sticky="ew", padx=6, pady=3
        )
        ttk.Button(
            copy_frame, text="Browse...", command=self._choose_copy_folder
        ).grid(row=0, column=2, padx=4, pady=3)
        ttk.Label(copy_frame, text="If a filename already exists:").grid(
            row=1, column=0, sticky="w", padx=4, pady=3
        )
        ttk.Combobox(
            copy_frame,
            textvariable=self.conflict_var,
            values=("Skip existing files", "Overwrite existing files"),
            state="readonly",
            width=24,
        ).grid(row=1, column=1, sticky="w", padx=6, pady=3)
        self.copy_button = ttk.Button(
            copy_frame,
            text="Copy listed files",
            command=self._copy_active_tab_files,
            state="disabled",
        )
        self.copy_button.grid(row=1, column=2, padx=4, pady=3)
        ttk.Label(copy_frame, textvariable=self.copy_status_var).grid(
            row=2, column=0, columnspan=3, sticky="w", padx=4, pady=(4, 0)
        )

        self.notebook = ttk.Notebook(frame)
        self.notebook.grid(row=6, column=0, columnspan=3, sticky="nsew")
        self.method_views: dict[str, tuple[tk.StringVar, ttk.Treeview]] = {}
        for label, method in METHODS:
            tab = ttk.Frame(self.notebook, padding=8)
            tab.columnconfigure(0, weight=1)
            tab.rowconfigure(1, weight=1)
            self.notebook.add(tab, text=label)
            self.tab_methods[str(tab)] = method

            ci_var = tk.StringVar(value="CI: —")
            ttk.Label(tab, textvariable=ci_var, font=("TkDefaultFont", 11, "bold")).grid(
                row=0, column=0, sticky="w", pady=(0, 6)
            )

            table = ttk.Treeview(
                tab, columns=("rank", "path", "distance"), show="headings"
            )
            table.heading("rank", text="#")
            table.heading("path", text="Nearest reference spectrum")
            table.heading("distance", text="Euclidean distance")
            table.column("rank", width=45, anchor="center", stretch=False)
            table.column("path", width=560, anchor="w")
            table.column("distance", width=150, anchor="e", stretch=False)
            table.grid(row=1, column=0, sticky="nsew")
            scrollbar = ttk.Scrollbar(tab, orient="vertical", command=table.yview)
            scrollbar.grid(row=1, column=1, sticky="ns")
            table.configure(yscrollcommand=scrollbar.set)
            self.method_views[method] = (ci_var, table)

        ttk.Label(frame, textvariable=self.status_var).grid(
            row=7, column=0, columnspan=3, sticky="w", pady=(8, 0)
        )
        ttk.Label(
            frame,
            text=(
                "Each tab reports its own neighbors and CI. Review all three; "
                "the program does not automatically choose a best method."
            ),
            foreground="#555555",
            wraplength=760,
        ).grid(row=8, column=0, columnspan=3, sticky="w", pady=(4, 0))

    def _choose_target(self) -> None:
        filename = filedialog.askopenfilename(
            title="Select target spectrum",
            filetypes=(
                ("CSV files", "*.csv"),
                ("All files (including OPUS)", "*.*"),
            ),
        )
        if filename:
            self.target_var.set(filename)

    def _choose_folder(self) -> None:
        directory = filedialog.askdirectory(title="Select reference folder")
        if directory:
            self.folder_var.set(directory)

    def _choose_copy_folder(self) -> None:
        directory = filedialog.askdirectory(
            title="Select folder for copies", mustexist=True
        )
        if directory:
            self.copy_folder_var.set(directory)

    def _copy_active_tab_files(self) -> None:
        destination = Path(self.copy_folder_var.get()).expanduser()
        if not destination.is_dir():
            messagebox.showerror(
                "Destination required",
                "Choose an existing destination folder.",
            )
            return

        selected_tab = self.notebook.select()
        method = self.tab_methods.get(selected_tab)
        if method is None or self.latest_results is None:
            messagebox.showerror(
                "No results to copy",
                "Run the analysis first, then select a method tab.",
            )
            return

        result = self.latest_results.get(method)
        if result is None or not result.neighbors:
            messagebox.showerror(
                "No files to copy",
                "The active tab does not contain any neighbor files.",
            )
            return

        source_paths = [path for _, path in result.neighbors]
        overwrite = self.conflict_var.get() == "Overwrite existing files"
        self.copy_button.configure(state="disabled")
        self.copy_status_var.set("Copying files...")
        worker = threading.Thread(
            target=self._copy_worker,
            args=(source_paths, destination, overwrite),
            daemon=True,
        )
        worker.start()
        self.root.after(100, self._check_copy_results)

    def _copy_worker(
        self, source_paths: Sequence[Path], destination: Path, overwrite: bool
    ) -> None:
        copied = 0
        skipped = 0
        errors: list[str] = []

        for source in source_paths:
            target = destination / source.name
            try:
                if source.resolve() == target.resolve():
                    skipped += 1
                    errors.append(
                        f"{source.name}: source is already in the destination folder"
                    )
                    continue
                if target.exists() and not overwrite:
                    skipped += 1
                    errors.append(f"{source.name}: already exists; skipped")
                    continue
                shutil.copy2(source, target)
                copied += 1
            except OSError as error:
                errors.append(f"{source.name}: {error}")

        self.copy_results.put((copied, skipped, errors))

    def _check_copy_results(self) -> None:
        try:
            copied, skipped, errors = self.copy_results.get_nowait()
        except queue.Empty:
            self.root.after(100, self._check_copy_results)
            return

        self.copy_button.configure(state="normal")
        self.copy_status_var.set(
            f"Copied {copied} file(s); skipped {skipped} file(s)."
        )

        if errors:
            details = "\n".join(errors[:10])
            if len(errors) > 10:
                details += f"\n...and {len(errors) - 10} more."
            messagebox.showwarning(
                "Copy completed with skipped files",
                f"Copied: {copied}\nSkipped: {skipped}\n\n{details}",
            )
        else:
            messagebox.showinfo(
                "Copy complete",
                f"Copied {copied} file(s) to:\n{self.copy_folder_var.get()}",
            )

    def _run(self) -> None:
        target = Path(self.target_var.get()).expanduser()
        folder = Path(self.folder_var.get()).expanduser()
        if not target.is_file():
            messagebox.showerror(
                "Target required",
                "Choose an existing target CSV or OPUS spectrum file.",
            )
            return
        if not folder.is_dir():
            messagebox.showerror("Folder required", "Choose an existing reference folder.")
            return
        try:
            neighbor_count = int(self.neighbors_var.get())
        except ValueError:
            messagebox.showerror("Invalid K", "K must be a whole number of at least 2.")
            return
        if neighbor_count < 2:
            messagebox.showerror("Invalid K", "K must be at least 2.")
            return

        try:
            target_spectrum = load_spectrum(target)
            ranges = parse_ranges(
                [(start.get(), end.get()) for start, end in self.range_vars],
                target_spectrum.wavelengths,
            )
        except (OSError, ValueError) as error:
            messagebox.showerror("Invalid wavelength ranges or target", str(error))
            return

        self.run_button.configure(state="disabled")
        self.copy_button.configure(state="disabled")
        self.latest_results = None
        self.status_var.set("Analyzing spectra with all three methods...")
        for method, (ci_var, table) in self.method_views.items():
            ci_var.set("CI: calculating...")
            for item in table.get_children():
                table.delete(item)

        worker = threading.Thread(
            target=self._calculate,
            args=(target, folder, neighbor_count, ranges),
            daemon=True,
        )
        worker.start()
        self.root.after(100, self._check_results)

    def _calculate(
        self,
        target: Path,
        folder: Path,
        neighbor_count: int,
        ranges: Sequence[tuple[float, float]],
    ) -> None:
        try:
            result = analyze(target, folder, neighbor_count, ranges)
        except (OSError, ValueError, OverflowError) as error:
            self.results.put((None, str(error)))
            return
        self.results.put((result, None))

    def _check_results(self) -> None:
        try:
            results, error = self.results.get_nowait()
        except queue.Empty:
            self.root.after(100, self._check_results)
            return

        self.run_button.configure(state="normal")
        if error is not None:
            self.status_var.set("Analysis failed.")
            messagebox.showerror("Analysis failed", error)
            return

        assert results is not None
        self.latest_results = results
        self.copy_button.configure(state="normal")
        for label, method in METHODS:
            result = results[method]
            ci_var, table = self.method_views[method]
            ci_var.set(f"CI across selected ranges: {result.ci:.8g}")
            for rank, (distance, path) in enumerate(result.neighbors, start=1):
                table.insert(
                    "", "end",
                    values=(rank, str(path), f"{distance:.8g}"),
                )
        self.status_var.set("All three preprocessing results are ready for comparison.")


def main() -> None:
    root = tk.Tk()
    ConformityApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
