import tempfile
import unittest
from pathlib import Path

from knn_conformity import conformity_index, load_spectrum, select_neighbors


class ConformityTests(unittest.TestCase):
    def write_spectrum(self, directory: Path, name: str, values: tuple[float, ...]) -> Path:
        path = directory / name
        path.write_text(
            "".join(f"{wavelength},{value}\n" for wavelength, value in zip((1000, 900, 800), values)),
            encoding="utf-8",
        )
        return path

    def test_selects_nearest_spectra_and_calculates_slide_ci(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            target = load_spectrum(self.write_spectrum(directory, "target.csv", (3, 5, 6)))
            near_1 = load_spectrum(self.write_spectrum(directory, "near-1.csv", (1, 2, 3)))
            near_2 = load_spectrum(self.write_spectrum(directory, "near-2.csv", (2, 3, 4)))
            far = load_spectrum(self.write_spectrum(directory, "far.csv", (10, 11, 12)))

            selected = select_neighbors(target, [far, near_2, near_1], 2)
            self.assertEqual([spectrum.path.name for _, spectrum in selected], ["near-2.csv", "near-1.csv"])
            ci, wavelength = conformity_index(target, [spectrum for _, spectrum in selected])
            self.assertAlmostEqual(ci, 5.0)
            self.assertEqual(wavelength, 900)

    def test_requires_two_neighbors_for_reference_variance(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            target = load_spectrum(self.write_spectrum(directory, "target.csv", (1, 2, 3)))
            reference = load_spectrum(self.write_spectrum(directory, "reference.csv", (2, 3, 4)))
            with self.assertRaisesRegex(ValueError, "at least 2 neighbors"):
                select_neighbors(target, [reference], 1)

    def test_rejects_mismatched_wavelength_grid(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            target_path = self.write_spectrum(directory, "target.csv", (1, 2, 3))
            other_path = directory / "other.csv"
            other_path.write_text("1000,1\n900,2\n700,3\n", encoding="utf-8")
            second_path = self.write_spectrum(directory, "second.csv", (2, 3, 4))
            with self.assertRaisesRegex(ValueError, "different wavelength grid"):
                select_neighbors(
                    load_spectrum(target_path),
                    [load_spectrum(other_path), load_spectrum(second_path)],
                    2,
                )


if __name__ == "__main__":
    unittest.main()
