#!/usr/bin/env python3
"""Select nearby reference spectra and calculate the slide-7 conformity index."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


@dataclass(frozen=True)
class Spectrum:
    path: Path
    wavelengths: tuple[float, ...]
    values: tuple[float, ...]


def load_spectrum(path: Path) -> Spectrum:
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
                raise ValueError(f"{path}:{line_number}: expected 2 CSV columns")
            try:
                wavelength, value = (float(cell.strip()) for cell in row)
            except ValueError:
                if is_first_record:
                    continue
                raise ValueError(f"{path}:{line_number}: expected numeric wavelength and signal")
            if not math.isfinite(wavelength) or not math.isfinite(value):
                raise ValueError(f"{path}:{line_number}: values must be finite")
            wavelengths.append(wavelength)
            values.append(value)

    if len(wavelengths) < 2:
        raise ValueError(f"{path}: expected at least 2 numeric data rows")
    differences = [right - left for left, right in zip(wavelengths, wavelengths[1:])]
    if not (all(delta > 0 for delta in differences) or all(delta < 0 for delta in differences)):
        raise ValueError(f"{path}: wavelengths must be strictly monotonic")
    return Spectrum(path, tuple(wavelengths), tuple(values))


def euclidean_distance(left: Sequence[float], right: Sequence[float]) -> float:
    return math.sqrt(math.fsum((a - b) ** 2 for a, b in zip(left, right)))


def select_neighbors(
    target: Spectrum, references: Sequence[Spectrum], count: int
) -> list[tuple[float, Spectrum]]:
    if count < 2:
        raise ValueError("at least 2 neighbors are required to estimate reference standard deviation")
    if count > len(references):
        raise ValueError(f"requested {count} neighbors, but only {len(references)} references are available")

    for reference in references:
        if reference.wavelengths != target.wavelengths:
            raise ValueError(
                f"{reference.path} has a different wavelength grid from target {target.path}; "
                "resample spectra onto a common grid before analysis"
            )
    ranked = [
        (euclidean_distance(target.values, reference.values), reference)
        for reference in references
    ]
    ranked.sort(key=lambda item: (item[0], str(item[1].path)))
    return ranked[:count]


def conformity_index(target: Spectrum, neighbors: Sequence[Spectrum]) -> tuple[float, float]:
    if len(neighbors) < 2:
        raise ValueError("at least 2 reference neighbors are required to estimate standard deviation")
    largest_q = -math.inf
    largest_wavelength = target.wavelengths[0]
    n = len(neighbors)

    for index, wavelength in enumerate(target.wavelengths):
        mean = math.fsum(reference.values[index] for reference in neighbors) / n
        variance = math.fsum(
            (reference.values[index] - mean) ** 2 for reference in neighbors
        ) / n
        standard_deviation = math.sqrt(variance)
        if standard_deviation == 0:
            continue
        q = (target.values[index] - mean) / standard_deviation
        if q > largest_q:
            largest_q = q
            largest_wavelength = wavelength

    if largest_q == -math.inf:
        raise ValueError("selected references have zero variance at every wavelength")
    return largest_q, largest_wavelength


def collect_reference_paths(files: Sequence[Path], directories: Sequence[Path]) -> list[Path]:
    paths = {path.resolve() for path in files}
    for directory in directories:
        if not directory.is_dir():
            raise ValueError(f"reference directory does not exist: {directory}")
        paths.update(path.resolve() for path in directory.rglob("*.csv") if path.is_file())
    return sorted(paths, key=str)


def analyze_spectrum(
    target_path: Path,
    reference_files: Sequence[Path],
    reference_dirs: Sequence[Path],
    neighbors_count: int,
) -> tuple[float, float, list[tuple[float, Spectrum]]]:
    target = load_spectrum(target_path)
    target_resolved = target.path.resolve()
    paths = [
        path
        for path in collect_reference_paths(reference_files, reference_dirs)
        if path != target_resolved
    ]
    if not paths:
        raise ValueError("no reference CSV files found after excluding the target")
    if neighbors_count > len(paths):
        raise ValueError(
            f"requested {neighbors_count} neighbors, but found only {len(paths)} reference files "
            "after excluding the target"
        )

    references = [load_spectrum(path) for path in paths]
    selected = select_neighbors(target, references, neighbors_count)
    ci, wavelength = conformity_index(
        target, [spectrum for _, spectrum in selected]
    )
    return ci, wavelength, selected


def run(
    target_path: Path,
    reference_files: Sequence[Path],
    reference_dirs: Sequence[Path],
    neighbors_count: int,
) -> int:
    ci, wavelength, selected = analyze_spectrum(
        target_path, reference_files, reference_dirs, neighbors_count
    )

    print(f"Target: {target_path}")
    print(f"Distance: Euclidean; selected neighbors: {neighbors_count}")
    for rank, (score, spectrum) in enumerate(selected, start=1):
        print(f"  {rank}. {spectrum.path} (distance={score:.8g})")
    print(f"CI: {ci:.8g} at wavelength {wavelength:g}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Find K nearest reference spectra, then calculate CI from slide 7."
    )
    parser.add_argument("--target", required=True, type=Path, help="target spectrum CSV")
    parser.add_argument(
        "--reference-dir", action="append", default=[], type=Path,
        help="directory to search recursively for reference CSVs (repeatable)",
    )
    parser.add_argument(
        "--reference", action="append", default=[], type=Path,
        help="explicit reference CSV (repeatable)",
    )
    parser.add_argument("--neighbors", required=True, type=int, help="number of KNN references")
    args = parser.parse_args(argv)
    if not args.reference_dir and not args.reference:
        parser.error("provide at least one --reference-dir or --reference")
    try:
        return run(
            args.target, args.reference, args.reference_dir, args.neighbors
        )
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
