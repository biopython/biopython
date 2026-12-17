# Copyright 2012 by Eric Talevich.  All rights reserved.
# This code is part of the Biopython distribution and governed by its
# license.  Please see the LICENSE file that should have been included
# as part of this package.
"""Tests for SeqIO PdbIO module."""

import io
import unittest
import warnings

try:
    import numpy as np
    from numpy import dot  # Missing on PyPy's micronumpy

    del dot
    # We don't need this (?) but Bio.PDB imports it automatically :(
    from numpy.linalg import det  # Missing in PyPy 2.0 numpypy
    from numpy.linalg import svd  # Missing in PyPy 2.0 numpypy
except ImportError:
    from Bio import MissingPythonDependencyError

    raise MissingPythonDependencyError(
        "Install NumPy if you want to use PDB formats with SeqIO."
    ) from None

from Bio import BiopythonParserWarning
from Bio import SeqIO
from Bio.PDB.PDBExceptions import PDBConstructionWarning

DNA_RESIDUES = (
    "DC",
    "DG",
    "DC",
    "DG",
    "DA",
    "DA",
    "DT",
    "DT",
    "DC",
    "DG",
    "DC",
    "DG",
)
DNA_SEQUENCE = "CGCGAATTCGCG"
RNA_RESIDUES = ("A", "C", "G", "U")


def _pdb_text(residues):
    """Build a minimal PDB entry containing one atom per residue."""
    lines = ["HEADER    NUCLEIC ACID".ljust(62) + "6BNA\n"]
    lines.append(f"SEQRES   1 A {len(residues):4d}  {' '.join(residues)}\n")
    for serial, residue in enumerate(residues, 1):
        lines.append(
            f"ATOM  {serial:5d}  P   {residue:>3} A{serial:4d}    "
            f"{serial:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{20.0:6.2f}"
            "          P\n"
        )
    return "".join(lines)


def _cif_text(residues):
    """Build a minimal mmCIF entry containing sequence and atom records."""
    lines = [
        "data_6BNA\n",
        "_entry.id 6BNA\n",
        "_exptl.entry_id 6BNA\n",
        "loop_\n",
        "_pdbx_poly_seq_scheme.asym_id\n",
        "_pdbx_poly_seq_scheme.mon_id\n",
    ]
    lines.extend(f"A {residue}\n" for residue in residues)
    lines.extend(
        [
            "#\n",
            "loop_\n",
            "_atom_site.group_PDB\n",
            "_atom_site.id\n",
            "_atom_site.type_symbol\n",
            "_atom_site.label_atom_id\n",
            "_atom_site.label_alt_id\n",
            "_atom_site.label_comp_id\n",
            "_atom_site.label_asym_id\n",
            "_atom_site.label_entity_id\n",
            "_atom_site.label_seq_id\n",
            "_atom_site.pdbx_PDB_ins_code\n",
            "_atom_site.Cartn_x\n",
            "_atom_site.Cartn_y\n",
            "_atom_site.Cartn_z\n",
            "_atom_site.occupancy\n",
            "_atom_site.B_iso_or_equiv\n",
            "_atom_site.auth_seq_id\n",
            "_atom_site.auth_asym_id\n",
            "_atom_site.auth_comp_id\n",
            "_atom_site.auth_atom_id\n",
            "_atom_site.pdbx_PDB_model_num\n",
        ]
    )
    for serial, residue in enumerate(residues, 1):
        lines.append(
            f"ATOM {serial} P P . {residue} A 1 {serial} ? "
            f"{serial}.0 0.0 0.0 1.0 20.0 {serial} A {residue} P 1\n"
        )
    lines.append("#\n")
    return "".join(lines)


def SeqresTestGenerator(extension, parser):
    """Test factory for tests reading SEQRES (or similar) records.

    This is a factory returning a parameterised superclass for tests reading
    sequences from the sequence records of structure files.

    Arguments:
        extension:
            The extension of the files to read from the ``PDB`` directory (e.g.
            ``pdb`` or ``cif``).
        parser:
            The name of the SeqIO parser to use (e.g. ``pdb-atom``).

    """

    class SeqresTests(unittest.TestCase):
        """Use "parser" to parse sequence records from a structure file.

        Args:
            parser (str): Name of the parser used by SeqIO.
            extension (str): Extension of the files to parse.

        """

        def test_seqres_parse(self):
            """Parse a multi-chain PDB by SEQRES entries.

            Reference:
            http://www.rcsb.org/pdb/files/fasta.txt?structureIdList=2BEG
            """
            chains = list(SeqIO.parse("PDB/2BEG." + extension, parser))
            self.assertEqual(len(chains), 5)
            actual_seq = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
            for chain, chn_id in zip(chains, "ABCDE"):
                self.assertEqual(chain.id, "2BEG:" + chn_id)
                self.assertEqual(chain.annotations["chain"], chn_id)
                self.assertEqual(chain.annotations["molecule_type"], "protein")
                self.assertEqual(chain.seq, actual_seq)

        def test_seqres_read(self):
            """Read a single-chain structure by sequence entries.

            Reference:
            http://www.rcsb.org/pdb/files/fasta.txt?structureIdList=1A8O
            """
            chain = SeqIO.read("PDB/1A8O." + extension, parser)
            self.assertEqual(chain.id, "1A8O:A")
            self.assertEqual(chain.annotations["chain"], "A")
            self.assertEqual(chain.annotations["molecule_type"], "protein")
            self.assertEqual(
                chain.seq,
                "MDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPD"
                "CKTILKALGPGATLEEMMTACQG",
            )

        def test_seqres_missing(self):
            """Parse a PDB with no SEQRES entries."""
            chains = list(SeqIO.parse("PDB/a_structure." + extension, parser))
            self.assertEqual(len(chains), 0)

    return SeqresTests


class TestPdbSeqres(SeqresTestGenerator("pdb", "pdb-seqres")):
    """Test pdb-seqres SeqIO driver."""


class TestCifSeqres(SeqresTestGenerator("cif", "cif-seqres")):
    """Test cif-seqres SeqIO driver."""


def AtomTestGenerator(extension, parser):
    """Test factory for tests reading ATOM (or similar) records.

    See SeqresTestGenerator for more information.
    """

    class AtomTests(unittest.TestCase):
        def test_atom_parse(self):
            """Parse a multi-chain structure by ATOM entries.

            Reference:
            http://www.rcsb.org/pdb/files/fasta.txt?structureIdList=2BEG
            """
            chains = list(SeqIO.parse("PDB/2BEG." + extension, parser))
            self.assertEqual(len(chains), 5)
            actual_seq = "LVFFAEDVGSNKGAIIGLMVGGVVIA"
            for chain, chn_id in zip(chains, "ABCDE"):
                self.assertEqual(chain.id, "2BEG:" + chn_id)
                self.assertEqual(chain.annotations["chain"], chn_id)
                self.assertEqual(chain.annotations["model"], 0)
                self.assertEqual(chain.annotations["molecule_type"], "protein")
                self.assertEqual(chain.seq, actual_seq)

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", PDBConstructionWarning)
                chains = list(SeqIO.parse("PDB/2XHE." + extension, parser))
            actual_seq = (
                "DRLSRLRQMAAENQXXXXXXXXXXXXXXXXXXXXXXXPEPFMADFFNRVK"
                "RIRDNIEDIEQAIEQVAQLHTESLVAVSKEDRDRLNEKLQDTMARISALG"
                "NKIRADLKQIEKENKRAQQEGTFEDGTVSTDLRIRQSQHSSLSRKFVKVM"
                "TRYNDVQAENKRRYGENVARQCRVVEPSLSDDAIQKVIEHGXXXXXXXXX"
                "XXXXXXXXNEIRDRHKDIQQLERSLLELHEMFTDMSTLVASQGEMIDRIE"
                "FSVEQSHNYV"
            )
            self.assertEqual(chains[1].seq, actual_seq)

        def test_atom_read(self):
            """Read a single-chain structure by ATOM entries.

            Reference:
            http://www.rcsb.org/pdb/files/fasta.txt?structureIdList=1A8O
            """
            chain = SeqIO.read("PDB/1A8O." + extension, parser)
            self.assertEqual(chain.id, "1A8O:A")
            self.assertEqual(chain.annotations["chain"], "A")
            self.assertEqual(chain.annotations["model"], 0)
            self.assertEqual(chain.annotations["molecule_type"], "protein")
            self.assertEqual(
                chain.seq,
                "MDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPDCKTIL"
                "KALGPGATLEEMMTACQG",
            )

    return AtomTests


class TestPdbAtom(AtomTestGenerator("pdb", "pdb-atom")):
    """Test pdb-atom SeqIO driver."""

    def test_atom_noheader(self):
        """Parse a PDB with no HEADER line."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PDBConstructionWarning)
            warnings.simplefilter("ignore", BiopythonParserWarning)
            chains = list(SeqIO.parse("PDB/1LCD.pdb", "pdb-atom"))

        self.assertEqual(len(chains), 3)
        self.assertEqual(
            chains[0].seq, "MKPVTLYDVAEYAGVSYQTVSRVVNQASHVSAKTREKVEAAMAELNYIPNR"
        )
        self.assertEqual(chains[0].annotations["molecule_type"], "protein")
        self.assertEqual(chains[1].seq, "AATTGTGAGCG")
        self.assertEqual(chains[1].annotations["molecule_type"], "DNA")
        self.assertEqual(chains[2].seq, "CGCTCACAATT")
        self.assertEqual(chains[2].annotations["molecule_type"], "DNA")

    def test_atom_read_noheader(self):
        """Read a single-chain PDB without a header by ATOM entries."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PDBConstructionWarning)
            warnings.simplefilter("ignore", BiopythonParserWarning)
            chain = SeqIO.read("PDB/a_structure.pdb", "pdb-atom")
        self.assertEqual(chain.id, "????:A")
        self.assertEqual(chain.annotations["chain"], "A")
        self.assertEqual(chain.seq, "Q")

    def test_atom_with_insertion(self):
        """Read a PDB with residue insertion code."""
        chain = SeqIO.read("PDB/2n0n_M1.pdb", "pdb-atom")
        self.assertEqual(chain.seq, "HAEGKFTSEF")


class TestCifAtom(AtomTestGenerator("cif", "cif-atom")):
    """Test cif-atom SeqIO driver."""

    def test_atom_read_noheader(self):
        """Read a single-chain CIF without a header by ATOM entries."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PDBConstructionWarning)
            warnings.simplefilter("ignore", BiopythonParserWarning)
            chain = SeqIO.read("PDB/a_structure.cif", "cif-atom")
        self.assertEqual(chain.id, "????:A")
        self.assertEqual(chain.annotations["chain"], "A")
        self.assertEqual(
            chain.seq,
            "MDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPDCKTILKALGPGATLEEMMTACQG",
        )


class TestNucleotideRecords(unittest.TestCase):
    """Test DNA and RNA handling across PDB and mmCIF iterators."""

    def test_dna_seqres_and_atom(self):
        entries = (
            ("pdb", _pdb_text(DNA_RESIDUES)),
            ("cif", _cif_text(DNA_RESIDUES)),
        )
        for extension, text in entries:
            for parser in (extension + "-seqres", extension + "-atom"):
                with self.subTest(format=parser):
                    records = list(SeqIO.parse(io.StringIO(text), parser))
                    self.assertEqual(len(records), 1)
                    self.assertEqual(str(records[0].seq), DNA_SEQUENCE)
                    self.assertEqual(records[0].annotations["molecule_type"], "DNA")

    def test_rna_seqres_and_atom(self):
        entries = (
            ("pdb", _pdb_text(RNA_RESIDUES)),
            ("cif", _cif_text(RNA_RESIDUES)),
        )
        for extension, text in entries:
            for parser in (extension + "-seqres", extension + "-atom"):
                with self.subTest(format=parser):
                    records = list(SeqIO.parse(io.StringIO(text), parser))
                    self.assertEqual(len(records), 1)
                    self.assertEqual(str(records[0].seq), "ACGU")
                    self.assertEqual(records[0].annotations["molecule_type"], "RNA")

    def test_unknown_seqres_residue(self):
        for parser, text in (
            ("pdb-seqres", _pdb_text(("ALA", "UNK"))),
            ("cif-seqres", _cif_text(("ALA", "UNK"))),
        ):
            with self.subTest(format=parser):
                record = SeqIO.read(io.StringIO(text), parser)
                self.assertEqual(str(record.seq), "AX")
                self.assertEqual(record.annotations["molecule_type"], "protein")

    def test_mixed_molecule_types_raise(self):
        mixed = ("DA", "ALA")
        for parser, text in (
            ("pdb-seqres", _pdb_text(mixed)),
            ("cif-seqres", _cif_text(mixed)),
            ("pdb-atom", _pdb_text(mixed)),
            ("cif-atom", _cif_text(mixed)),
        ):
            with (
                self.subTest(format=parser),
                self.assertRaisesRegex(ValueError, "Mixed molecule types"),
            ):
                list(SeqIO.parse(io.StringIO(text), parser))

    def test_mixed_dna_and_rna_raise(self):
        mixed = ("DA", "A")
        for parser, text in (
            ("pdb-seqres", _pdb_text(mixed)),
            ("cif-seqres", _cif_text(mixed)),
            ("pdb-atom", _pdb_text(mixed)),
            ("cif-atom", _cif_text(mixed)),
        ):
            with (
                self.subTest(format=parser),
                self.assertRaisesRegex(ValueError, "Mixed molecule types"),
            ):
                list(SeqIO.parse(io.StringIO(text), parser))


if __name__ == "__main__":
    runner = unittest.TextTestRunner(verbosity=2)
    unittest.main(testRunner=runner)
