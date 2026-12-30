"""Exhaustive comparison of monotone interval classification and direct masks."""
from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from wang_scan import classify_thresholds, CROSSES, TEXT, DELAYS, MIX, ENERGY


class Bounds(unittest.TestCase):
    def check(self, axis, thresholds):
        spans = classify_thresholds(axis, thresholds)
        for i, x in enumerate(axis):
            mask = sum(1 << j for j, t in enumerate(thresholds) if x < t)
            wanted = (mask == CROSSES, mask == TEXT)
            self.assertEqual(tuple(lo <= i < hi for lo, hi in spans), wanted)

    def test_all_subsets_and_threshold_ties(self):
        for bits in range(1 << len(DELAYS)):
            for axis in (MIX, ENERGY):
                t = axis[len(axis)//2]
                above = math.nextafter(t, math.inf)
                self.check(axis, [above if bits & (1 << j) else t for j in range(len(DELAYS))])

    def test_monotonic_ranges_at_endpoints(self):
        for axis in (MIX, ENERGY):
            for mask in (CROSSES, TEXT):
                for lo in (axis[0]-1, axis[0], axis[-1], axis[-1]+1):
                    for hi in (axis[0], axis[-1], axis[-1]+1):
                        self.check(axis, [hi if mask & (1 << j) else lo for j in range(len(DELAYS))])


if __name__ == '__main__':
    unittest.main()
