"""Regression checks for both examples. Run with python -m unittest -v."""
import io
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import result
import simulate
from solve import solve
from verify import certify

with redirect_stdout(io.StringIO()):
    import factory

HERE = Path(__file__).resolve().parent


class FactoryExample(unittest.TestCase):
    def test_mass_and_inertia_match(self):
        self.assertAlmostEqual(factory.b**3 - factory.a**3, 0.5, places=14)
        self.assertAlmostEqual(factory.b**5 - factory.a**5, 0.5, places=14)
        for mode in (0, 1):
            ref, part = factory.readings(0, mode)
            self.assertAlmostEqual(ref, part, places=12)

    def test_center_and_rim_reveal_the_defect(self):
        for microns in (0, 10, 25, 35, 50):
            ref, part = factory.readings(microns / 10000, 2)
            self.assertAlmostEqual(ref - part, 0.374089785744, places=11)
            self.assertLess(part + 0.18, 10.308)
            self.assertGreater(ref - 0.18, 10.308)


class SilverExample(unittest.TestCase):
    def test_mass_bound(self):
        self.assertEqual(result.QSTAR, Fraction(365, 458))
        self.assertAlmostEqual(float(result.gross), 298.019906442, places=8)
        self.assertAlmostEqual(float(result.low), 12.193509578, places=8)
        self.assertAlmostEqual(float(result.high), 268.115421095, places=8)

    def test_all_certificates(self):
        with redirect_stdout(io.StringIO()):
            for count in (2, 12, 100):
                signal = result.certificate(count)
                self.assertGreater(signal, 0)
        self.assertGreater(signal, Fraction('0.931876655228'))
        self.assertLess(signal, Fraction('0.931876655229'))

    def test_regenerate_small_case(self):
        self.assertEqual(solve(12), (HERE/'radii-12.txt').read_text().splitlines())

    def test_tampered_radius_rejected(self):
        lines = (HERE/'radii-100.txt').read_text(encoding='ascii').splitlines()
        # Alter one digit while preserving the file format and radius order.
        first = lines[0]
        lines[0] = first[:20] + str((int(first[20]) + 1) % 10) + first[21:]
        with TemporaryDirectory() as temp:
            corrupted = Path(temp)/'radii.txt'
            corrupted.write_text('\n'.join(lines) + '\n', encoding='ascii')
            with self.assertRaisesRegex(ValueError, 'Moment 0 outside bound'):
                certify(corrupted, 100)

    def test_shared_shift_and_control(self):
        a0, b0 = simulate.compare(0)
        a1, b1 = simulate.compare(50)
        self.assertAlmostEqual(a0 - b0, 0.931876655228, places=8)
        self.assertAlmostEqual(a0 - b0, a1 - b1, places=8)
        # Mismatched positions break the exact invariance.
        self.assertGreater(abs((a0 - b1) - (a0 - b0)), 0.001)


if __name__ == '__main__':
    unittest.main()
