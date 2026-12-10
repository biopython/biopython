"""
Tests for BinaryCIF code in the PDB package.
"""

import unittest

from Bio.PDB import MMCIFParser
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


class TestDecoders(unittest.TestCase):
    """Tests for individual BinaryCIF column decoders."""

    def test_interval_quantization(self):
        import numpy as np

        from Bio.PDB.binary_cif import _decode

        # Values 1.0, 1.5, 2.0, 3.0 quantized on [1.0, 3.0] with 5 steps,
        # encoded as in the BinaryCIF specification (key "numSteps").
        column = {
            "data": {
                "data": np.array([0, 1, 2, 4], np.int32).tobytes(),
                "encoding": [
                    {
                        "kind": "IntervalQuantization",
                        "min": 1.0,
                        "max": 3.0,
                        "numSteps": 5,
                        "srcType": 33,
                    },
                    {"kind": "ByteArray", "type": 3},
                ],
            }
        }
        self.assertEqual(_decode(column).tolist(), [1.0, 1.5, 2.0, 3.0])
