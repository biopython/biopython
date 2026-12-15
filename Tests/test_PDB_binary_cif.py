"""
Tests for BinaryCIF code in the PDB package.
"""

import unittest

import numpy as np

from Bio.PDB import MMCIFParser
from Bio.PDB import _bcif_helper
from Bio.PDB.binary_cif import BinaryCIFParser

class TestBinaryCIFParser(unittest.TestCase):
    def test_get_structure(self):
        mmcif_parser = MMCIFParser(auth_chains=False)
        bcif_parser = BinaryCIFParser()

        for entry in ["1GBT", "6WG6", "3JQH"]:
            mmcif_structure = mmcif_parser.get_structure(entry, f"PDB/{entry}.cif")
            bcif_structure = bcif_parser.get_structure(
                entry, f"PDB/{entry.lower()}.bcif.gz"
            )
            self.assertTrue(
                mmcif_structure.strictly_equals(
                    bcif_structure, compare_coordinates=True
                )
            )

class TestIntegerUnpack(unittest.TestCase):
    def test_first_not_buffer(self):
        out_arr = np.zeros(10, dtype=int)
        with self.assertRaises(TypeError):
            _bcif_helper.integer_unpack(3, out_arr)

    def test_second_not_buffer(self):
        in_arr = np.zeros(10, dtype=int)
        with self.assertRaises(TypeError):
            _bcif_helper.integer_unpack(in_arr, 3)

    def test_second_not_writable(self):
        in_arr = np.zeros(10, dtype=int)
        with self.assertRaises(BufferError):
            _bcif_helper.integer_unpack(in_arr, b"aaaaaaaaa")

    def test_first_not_1D(self):
        in_arr = np.zeros((2, 5), dtype=int)
        out_arr = np.zeros(10, dtype=int)
        with self.assertRaisesRegex(ValueError, "First argument should be one-dimensional"):
            _bcif_helper.integer_unpack(in_arr, out_arr)

    def test_second_not_1D(self):
        in_arr = np.zeros(10, dtype=int)
        out_arr = np.zeros((2, 5), dtype=int)
        with self.assertRaisesRegex(ValueError, "Second argument should be one-dimensional"):
            _bcif_helper.integer_unpack(in_arr, out_arr)
        
    def test_first_has_wrong_type(self):
        in_arr = np.zeros(10, dtype=float)
        out_arr = np.zeros(10, dtype=int)
        with self.assertRaisesRegex(ValueError, "Unexpected buffer format: d"):
            _bcif_helper.integer_unpack(in_arr, out_arr)

if __name__ == "__main__":
    unittest.main()

