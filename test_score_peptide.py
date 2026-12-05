"""Small metric controls. Run at the repository root with python -m unittest."""
import unittest

from score_peptide import match


def residue(aa, number, x):
    return (aa, str(number), (x, 0.0, 0.0))


class PeptideScoringControls(unittest.TestCase):
    def test_inclusive_distance_boundary(self):
        ref = [residue("K", 1, 0)]
        for distance, expected in [(3.0, 1), (3.001, 0)]:
            with self.subTest(distance=distance):
                pred = [residue("K", 42, distance)]
                self.assertEqual(match(ref, pred, True, 3)["count"], expected)

    def test_identity_and_geometry_are_distinct(self):
        ref = [residue("A", 1, 0)]
        pred = [residue("V", 101, 0)]
        self.assertEqual(match(ref, pred, False, 3)["count"], 1)
        self.assertEqual(match(ref, pred, True, 3)["count"], 0)

    def test_one_atom_cannot_explain_two_reference_sites(self):
        ref = [residue("G", 1, 0), residue("G", 2, 3)]
        pred = [residue("G", 201, 2)]
        result = match(ref, pred, True, 3)
        self.assertEqual(result["count"], 1)
        self.assertEqual(result["pairs"][0]["ref"], "G2")

    def test_reversed_register_cannot_be_joined(self):
        ref = [residue("A", 1, 0), residue("K", 2, 7)]
        pred = [residue("K", 101, 7), residue("A", 102, 0)]
        self.assertEqual(match(ref, pred, True, 3)["count"], 1)

    def test_displaced_chain_stays_displaced(self):
        ref = [residue("A", 1, 0), residue("K", 2, 7)]
        pred = [residue("A", 101, 15), residue("K", 102, 22)]
        self.assertEqual(match(ref, pred, True, 3)["count"], 0)


if __name__ == "__main__":
    unittest.main()
