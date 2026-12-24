# Copyright 2026 by Ayush Nandi.  All rights reserved.
# This code is part of the Biopython distribution and governed by its
# license.  Please see the LICENSE file that should have been included
# as part of this package.
"""Tests for the Bio.SeqUtils.MeltingTemp module."""

import unittest

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt


class MeltingTempEmptySequenceTests(unittest.TestCase):
    """Empty and all-invalid inputs should raise a clear ValueError."""

    def test_tm_nn_empty_sequence(self):
        for seq in ("", "   ", "NNN", "---", Seq("")):
            with self.subTest(seq=seq):
                with self.assertRaisesRegex(ValueError, "no bases available"):
                    mt.Tm_NN(seq)

    def test_tm_nn_empty_complementary_sequence(self):
        with self.assertRaisesRegex(ValueError, "no bases available"):
            mt.Tm_NN("ATGC", c_seq="NNN")

    def test_tm_gc_empty_sequence(self):
        for seq in ("", "   ", "---", Seq("")):
            with self.subTest(seq=seq):
                with self.assertRaisesRegex(ValueError, "no bases available"):
                    mt.Tm_GC(seq)

    def test_tm_gc_all_ambiguous_strict(self):
        with self.assertRaises(ValueError):
            mt.Tm_GC("NNN")

    def test_valid_sequences_still_work(self):
        self.assertAlmostEqual(mt.Tm_Wallace(""), 0.0)
        self.assertGreater(mt.Tm_NN("CTGCTGATGCACGAGGTTATGG"), 0.0)
        self.assertGreater(mt.Tm_GC("CTGCTGATGCACGAGGTTATGG"), 0.0)


if __name__ == "__main__":
    runner = unittest.TextTestRunner(verbosity=2)
    unittest.main(testRunner=runner)
