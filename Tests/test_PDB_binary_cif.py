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
        with self.assertRaisesRegex(ValueError, "Unexpected input buffer format: d"):
            _bcif_helper.integer_unpack(in_arr, out_arr)

    def test_output_not_int32(self):
        out_arr = np.zeros(10, dtype=np.uint32)
        for in_dtype in (np.int8, np.int16):
            in_arr = np.zeros(10, dtype=in_dtype)
            with self.assertRaisesRegex(
                    ValueError, "Expected int32 output buffer format, got: I"
            ):
                _bcif_helper.integer_unpack(in_arr, out_arr)
        
    def test_output_not_uint32(self):
        out_arr = np.zeros(10, dtype=np.int32)
        for in_dtype in (np.uint8, np.uint16):
            in_arr = np.zeros(10, dtype=in_dtype)
            with self.assertRaisesRegex(
                    ValueError, "Expected uint32 output buffer format, got: i"
            ):
                _bcif_helper.integer_unpack(in_arr, out_arr)
        

    ## Helper functions for the overflow/underflow exceptions
    
    def too_much_space(self):
        re_text = "Too much space for the decoded packed integers"
        return self.assertRaisesRegex(ValueError, re_text)
    
    def not_enough_space(self):
        re_text = "Not enough space to decode the packed integers"
        return self.assertRaisesRegex(ValueError, re_text)

    # "B" - unsigned bytes
    
    def test_unsigned_byte(self):
        in_arr = b'\x00\xff\xff\xff\xff\xff\xffc\x01\x01\x02\x01\x03\x01\x04\x0c\x05u'
        out_arr = np.zeros(12, np.uint32)
        _bcif_helper.integer_unpack(in_arr, out_arr)
        self.assertEqual(list(out_arr), [0, 1629, 1, 1, 2, 1, 3, 1, 4, 12, 5, 117])
        
    def test_unsigned_byte_output_too_small(self):
        in_arr = b'\x00\xff\xff\xff\xff\xff\xffc\x01\x01\x02\x01\x03\x01\x04\x0c\x05u'
        out_arr = np.zeros(11, np.uint32)
        with self.not_enough_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    def test_unsigned_byte_output_too_large(self):
        in_arr = b'\x00\xff\xff\xff\xff\xff\xffc\x01\x01\x02\x01\x03\x01\x04\x0c\x05u'
        out_arr = np.zeros(13, np.uint32)
        with self.too_much_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    # "b" - signed bytes
    
    def test_signed_byte(self):
        in_arr = np.array([3, 9, 127, 100, -3, -128, -10, 5, 3], np.int8)
        out_arr = np.zeros(7, np.int32)
        _bcif_helper.integer_unpack(in_arr, out_arr)
        self.assertEqual(list(out_arr), [3, 9, 227, -3, -138, 5, 3])
        
    def test_signed_byte_output_too_small(self):
        in_arr = np.array([3, 9, 127, 100, -3, -128, -10, 5, 3], np.int8)
        out_arr = np.zeros(6, np.int32)
        with self.not_enough_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    def test_signed_byte_output_too_large(self):
        in_arr = np.array([3, 9, 127, 100, -3, -128, -10, 5, 3], np.int8)
        out_arr = np.zeros(8, np.int32)
        with self.too_much_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)

    # "H" - unsigned short
    
    def test_unsigned_short(self):
        in_arr = np.array([0, 9, 65535, 100, 3, 65534, 5, 65535, 3], np.uint16)
        out_arr = np.zeros(7, np.uint32)
        _bcif_helper.integer_unpack(in_arr, out_arr)
        self.assertEqual(list(out_arr), [0, 9, 65635, 3, 65534, 5, 65538])
        
    def test_unsigned_short_output_too_small(self):
        in_arr = np.array([0, 9, 65535, 100, 3, 65534, 5, 65535, 3], np.uint16)
        out_arr = np.zeros(6, np.uint32)
        with self.not_enough_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    def test_unsigned_short_output_too_large(self):
        in_arr = np.array([0, 9, 65535, 100, 3, 65534, 5, 65535, 3], np.uint16)
        out_arr = np.zeros(8, np.uint32)
        with self.too_much_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    # "h" - signed short
    
    def test_signed_short(self):
        in_arr = np.array([3, 0, 32767, 3, -3, -32768, -10, 5, 3], np.int16)
        out_arr = np.zeros(7, np.int32)
        _bcif_helper.integer_unpack(in_arr, out_arr)
        self.assertEqual(list(out_arr), [3, 0, 32770, -3, -32778, 5, 3])
        
    def test_signed_short_output_too_small(self):
        in_arr = np.array([3, 0, 32767, 3, -3, -32768, -10, 5, 3], np.int16)
        out_arr = np.zeros(6, np.int32)
        with self.not_enough_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)
    
    def test_signed_short_output_too_large(self):
        in_arr = np.array([3, 0, 32767, 3, -3, -32768, -10, 5, 3], np.int16)
        out_arr = np.zeros(8, np.int32)
        with self.too_much_space():
            _bcif_helper.integer_unpack(in_arr, out_arr)


if __name__ == "__main__":
    unittest.main()

