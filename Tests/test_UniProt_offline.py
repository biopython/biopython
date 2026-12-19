"""Offline tests for indexing and slicing UniProt search results."""

import json
import unittest
from io import BytesIO
from itertools import product
from unittest.mock import patch

from Bio import UniProt


def mock_pages(records, batch_size):
    """Return a patch for a paginated UniProt search response."""
    pages = [
        records[start : start + batch_size]
        for start in range(0, len(records), batch_size)
    ] or [[]]
    responses = []
    for page_number, page in enumerate(pages, start=1):
        response = BytesIO(json.dumps({"results": page}).encode())
        response.headers = {"x-total-results": str(len(records))}
        if page_number < len(pages):
            response.headers["Link"] = (
                f"<https://rest.uniprot.org/uniprotkb/search?cursor={page_number}>; "
                'rel="next"'
            )
        responses.append(response)
    return patch.object(UniProt, "urlopen", side_effect=responses)


class SearchResultsTests(unittest.TestCase):
    def test_slices_match_list(self):
        bounds = (None, -10, -3, -1, 0, 1, 3, 7, 10)
        steps = (None, -3, -1, 1, 2)
        for size in (0, 1, 7):
            records = [{"primaryAccession": str(i)} for i in range(size)]
            for start, stop, step in product(bounds, bounds, steps):
                index = slice(start, stop, step)
                with self.subTest(size=size, index=index), mock_pages(records, 2):
                    results = UniProt.search("test", batch_size=2)
                    self.assertEqual(results[index], records[index])

    def test_integer_indices_match_list(self):
        for size in (0, 1, 7):
            records = [{"primaryAccession": str(i)} for i in range(size)]
            for index in range(-size - 1, size + 1):
                with self.subTest(size=size, index=index), mock_pages(records, 2):
                    results = UniProt.search("test", batch_size=2)
                    if -size <= index < size:
                        self.assertEqual(results[index], records[index])
                    else:
                        with self.assertRaises(IndexError):
                            results[index]

    def test_index_protocol(self):
        class Index:
            def __index__(self):
                return -4

        records = [{"primaryAccession": str(i)} for i in range(7)]
        with mock_pages(records, 2):
            results = UniProt.search("test", batch_size=2)
            self.assertEqual(results[Index()], records[-4])
            with self.assertRaises(TypeError):
                results[1.0]

    def test_invalid_slice_step(self):
        with mock_pages([], 2):
            results = UniProt.search("test", batch_size=2)
            with self.assertRaises(ValueError):
                results[::0]

    def test_slicing_fetches_only_required_pages(self):
        records = [{"primaryAccession": str(i)} for i in range(7)]
        with mock_pages(records, 2) as request:
            results = UniProt.search("test", batch_size=2)
            self.assertEqual(results[4:4], [])
            self.assertEqual(results[0:7:7], records[:1])
            self.assertEqual(results[0::-1], records[:1])
            self.assertEqual(request.call_count, 1)
            self.assertEqual(results[-4], records[-4])
            self.assertEqual(request.call_count, 2)
            self.assertEqual(results[5:2:-2], records[5:2:-2])
            self.assertEqual(request.call_count, 3)

    def test_indexing_preserves_iteration_position(self):
        records = [{"primaryAccession": str(i)} for i in range(7)]
        with mock_pages(records, 2):
            results = UniProt.search("test", batch_size=2)
            self.assertEqual(next(results), records[0])
            self.assertEqual(results[-4], records[-4])
            self.assertEqual(results[::-1], records[::-1])
            self.assertEqual(list(results), records[1:])
