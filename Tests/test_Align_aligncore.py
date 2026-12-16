"""Unit tests for PrintedAlignmentParser."""

import unittest
import numpy as np

from Bio.Align._aligncore import PrintedAlignmentParser


class TestEol(unittest.TestCase):
    def test_default_is_newline(self):
        parser = PrintedAlignmentParser()
        self.assertEqual(parser.shape, (0, 1))
        
        n1, seq1 = parser.feed(b"ACCGGGTTTT\nATCG\n")
        self.assertEqual((n1, seq1), (10, b"ACCGGGTTTT"))
        self.assertEqual(parser.shape, (1, 2))
        
        n2, seq2 = parser.feed(b"AC-GAG--TT\nAT-G\n")
        self.assertEqual((n2, seq2), (10, b"ACGAGTT"))
        self.assertEqual(parser.shape, (2, 6))
    
        n3, seq3 = parser.feed(b"AC--AG--TT\nA-CG\n")
        self.assertEqual((n3, seq3), (10, b"ACAGTT"))
        self.assertEqual(parser.shape, (3, 7))
    
    def test_with_NUL(self):
        parser = PrintedAlignmentParser(b"\0")
        n1, seq1 = parser.feed(b"ACCGGGTTTT\nATCG\0")
        self.assertEqual((n1, seq1), (15, b"ACCGGGTTTT\nATCG"))
        self.assertEqual(parser.shape, (1, 2))
        
        n2, seq2 = parser.feed(b"AC-GAG--TT\nAT-G\0")
        self.assertEqual((n2, seq2), (15, b"ACGAGTT\nATG"))
        self.assertEqual(parser.shape, (2, 8))

    def test_with_non_character_eol(self):
        for eol in (b"", b"\n\n"):
            self.assertRaises(TypeError, PrintedAlignmentParser, eol)

    def test_alignment_with_embedded_NUL(self):
        # The parser always stops a NUL
        parser = PrintedAlignmentParser()
        n1, seq1 = parser.feed(b"ACCGGGTTTT\0ATCG\n")
        self.assertEqual((n1, seq1), (10, b"ACCGGGTTTT"))
        self.assertEqual(parser.shape, (1, 2))
        
        n2, seq2 = parser.feed(b"AC-GAG--TT\0AT-G\n")
        self.assertEqual((n2, seq2), (10, b"ACGAGTT"))
        self.assertEqual(parser.shape, (2, 6))

# These tests verify normal parsing with an offset, and rejection of
# offsets outside the bounds of the input bytes object.

class TestFeedOffsets(unittest.TestCase):
    def setUp(self):
        self.parser = PrintedAlignmentParser(b";")

    def test_feed_without_offset(self):
        result = self.parser.feed(b"AC-GT;")
        self.assertEqual(result, (5, b"ACGT"))

    def test_valid_offset_parses_remaining_bytes(self):
        result = self.parser.feed(b"XXAC-GT;", 2)
        self.assertEqual(result, (5, b"ACGT"))

    def test_offset_equal_to_length_is_accepted(self):
        result = self.parser.feed(b"ACGT", 4)
        self.assertEqual(result, (0, b""))

    def test_negative_offset_rejected(self):
        with self.assertRaisesRegex(ValueError, "offset -1 is out of range"):
            self.parser.feed(b"ACGT", -1)

    def test_large_offset_rejected(self):
        with self.assertRaisesRegex(ValueError, "offset 100 is out of range"):
            self.parser.feed(b"ACGT", 100)

    def test_offset_one_past_end_rejected(self):
        with self.assertRaisesRegex(ValueError, "offset 5 is out of range"):
            self.parser.feed(b"ACGT", 5)

class TestFill(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        parser = PrintedAlignmentParser()
        parser.feed(b'ACCGGGTTTT')
        parser.feed(b'AC-GAG--TT')
        parser.feed(b'AC--AG--TT')
        parser.shape # compute and cache the number of columns in the coordinates array
        cls.parser = parser
    
    def test_valid(self):
        shape = self.parser.shape
        self.assertEqual(shape, (3, 7))
        coordinates = np.zeros(shape, np.intp)
        self.parser.fill(coordinates)
        self.assertEqual(list(coordinates[0]),
                         [0, 2, 3, 4, 6, 8, 10])
        self.assertEqual(list(coordinates[1]),
                         [0, 2, 2, 3, 5, 5, 7])
        self.assertEqual(list(coordinates[2]),
                         [0, 2, 2, 2, 4, 4, 6])

    def test_wrong_shape_not_enough_rows(self):
        coordinates = np.zeros((2, 7), np.intp)
        with self.assertRaisesRegex(RuntimeError, "rows 2.*expected 3"):
            self.parser.fill(coordinates)
            
    def test_wrong_shape_too_many_rows(self):
        coordinates = np.zeros((4, 7), np.intp)
        with self.assertRaisesRegex(RuntimeError, "rows 4.*expected 3"):
            self.parser.fill(coordinates)
            
    def test_wrong_shape_not_enough_columns(self):
        coordinates = np.zeros((3, 6), np.intp)
        with self.assertRaisesRegex(RuntimeError, "columns 6.*expected 7"):
            self.parser.fill(coordinates)
            
    def test_wrong_shape_too_many_columns(self):
        coordinates = np.zeros((3, 8), np.intp)
        with self.assertRaisesRegex(RuntimeError, "columns 8.*expected 7"):
            self.parser.fill(coordinates)

    def test_not_a_buffer(self):
        with self.assertRaisesRegex(RuntimeError, "does not implement the buffer protocol"):
            self.parser.fill(4)

    def test_1D_buffer(self):
        arr = np.zeros((3,), np.intp)
        with self.assertRaisesRegex(RuntimeError, "rank 1.*expected 2"):
            self.parser.fill(arr)

    def test_3D_buffer(self):
        arr = np.zeros((3, 4, 5), np.intp)
        with self.assertRaisesRegex(RuntimeError, "rank 3.*expected 2"):
            self.parser.fill(arr)

    def test_buffer_itemsize(self):
        arr = np.zeros((3, 7), np.uint16)
        with self.assertRaisesRegex(RuntimeError, "unexpected item byte size.*2, expected 8"):
            self.parser.fill(arr)
        
    def test_shape_needed_before_fill(self):
        parser = PrintedAlignmentParser()
        parser.feed(b'ACCGGGTTTT')
        parser.feed(b'AC-GAG--TT')

        arr = np.zeros((2, 6), np.intp)
        with self.assertRaisesRegex(
                RuntimeError,
                r"Must get parser.shape before calling parser.fill\(\)"
        ):
            parser.fill(arr)

        self.assertEqual(parser.shape, (2, 6))
        parser.fill(arr)

        # Feeding should reset the cache
        parser.feed(b'AC--AG--TT')
        arr2 = np.zeros((3, 7), np.intp)
        with self.assertRaisesRegex(
                RuntimeError,
                r"Must get parser.shape before calling parser.fill\(\)"
        ):
            parser.fill(arr2)
            
        self.assertEqual(parser.shape, (3, 7))
        parser.fill(arr2)

        


if __name__ == "__main__":
    unittest.main()
