# Copyright (C) 2020, Joao Rodrigues (j.p.g.l.m.rodrigues@gmail.com)
#
# This file is part of the Biopython distribution and governed by your
# choice of the "Biopython License Agreement" or the "BSD 3-Clause License".
# Please see the LICENSE file that should have been included as part of this
# package.

"""Calculation of solvent accessible surface areas for Bio.PDB entities.

Uses the "rolling ball" algorithm developed by Shrake & Rupley algorithm,
which uses a sphere (of equal radius to a solvent molecule) to probe the
surface of the molecule.

Reference:
    Shrake, A; Rupley, JA. (1973). J Mol Biol
    "Environment and exposure to solvent of protein atoms. Lysozyme and insulin".
"""

import collections
import math
from collections.abc import MutableMapping
from operator import attrgetter

import numpy as np

from Bio.PDB.kdtrees import KDTree

__all__ = ["ShrakeRupley"]

_POPCOUNT_LUT = np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1).sum(
    axis=1, dtype=np.int64
)

_ENTITY_HIERARCHY = {
    "A": 0,
    "R": 1,
    "C": 2,
    "M": 3,
    "S": 4,
}

# vdW radii taken from:
# https://en.wikipedia.org/wiki/Atomic_radii_of_the_elements_(data_page)
#
# Radii for CL, K, NA, etc are _not_ ionic radii.
#
# References:
# A. Bondi (1964). "van der Waals Volumes and Radii".
# M. Mantina, A.C. et al., J. Phys. Chem. 2009, 113, 5806.
ATOMIC_RADII: MutableMapping[str, float] = collections.defaultdict(lambda: 2.0)
ATOMIC_RADII.update(
    {
        "H": 1.200,
        "HE": 1.400,
        "C": 1.700,
        "N": 1.550,
        "O": 1.520,
        "F": 1.470,
        "NA": 2.270,
        "MG": 1.730,
        "P": 1.800,
        "S": 1.800,
        "CL": 1.750,
        "K": 2.750,
        "CA": 2.310,
        "NI": 1.630,
        "CU": 1.400,
        "ZN": 1.390,
        "SE": 1.900,
        "BR": 1.850,
        "CD": 1.580,
        "I": 1.980,
        "HG": 1.550,
    }
)


class ShrakeRupley:
    """Calculates SASAs using the Shrake-Rupley algorithm."""

    def __init__(self, probe_radius=1.40, n_points=100, radii_dict=None):
        """Initialize the class.

        :param probe_radius: radius of the probe in A. Default is 1.40, roughly
            the radius of a water molecule.
        :type probe_radius: float

        :param n_points: resolution of the surface of each atom. Default is 100.
            A higher number of points results in more precise measurements, but
            slows down the calculation.
        :type n_points: int

        :param radii_dict: user-provided dictionary of atomic radii to use in
            the calculation. Values will replace/complement those in the
            default ATOMIC_RADII dictionary.
        :type radii_dict: dict

        >>> sr = ShrakeRupley()
        >>> sr = ShrakeRupley(n_points=960)
        >>> sr = ShrakeRupley(radii_dict={"O": 3.1415})
        """
        if probe_radius <= 0.0:
            raise ValueError(
                f"Probe radius must be a positive number: {probe_radius} <= 0"
            )

        self.probe_radius = float(probe_radius)

        if n_points < 1:
            raise ValueError(
                f"Number of sphere points must be larger than 1: {n_points}"
            )
        self.n_points = n_points

        # Update radii list with user provided lists.
        self.radii_dict = ATOMIC_RADII.copy()
        if radii_dict is not None:
            self.radii_dict.update(radii_dict)

        # Pre-compute reference sphere
        self._sphere = self._compute_sphere()

    def _compute_sphere(self):
        """Return the 3D coordinates of n points on a sphere.

        Uses the golden spiral algorithm to place points 'evenly' on the sphere
        surface. We compute this once and then move the sphere to the centroid
        of each atom as we compute the ASAs.
        """
        n = self.n_points

        dl = np.pi * (3 - 5**0.5)
        dz = 2.0 / n

        longitude = 0
        z = 1 - dz / 2

        coords = np.zeros((n, 3), dtype=np.float32)
        for k in range(n):
            r = (1 - z * z) ** 0.5
            coords[k, 0] = math.cos(longitude) * r
            coords[k, 1] = math.sin(longitude) * r
            coords[k, 2] = z
            z -= dz
            longitude += dl

        return coords

    def compute(self, entity, level="A"):
        """Calculate surface accessibility surface area for an entity.

        The resulting atomic surface accessibility values are attached to the
        .sasa attribute of each entity (or atom), depending on the level. For
        example, if level="R", all residues will have a .sasa attribute. Atoms
        will always be assigned a .sasa attribute with their individual values.

        :param entity: input entity.
        :type entity: Bio.PDB.Entity, e.g. Residue, Chain, ...

        :param level: the level at which ASA values are assigned, which can be
            one of "A" (Atom), "R" (Residue), "C" (Chain), "M" (Model), or
            "S" (Structure). The ASA value of an entity is the sum of all ASA
            values of its children. Defaults to "A".
        :type entity: Bio.PDB.Entity

        >>> from Bio.PDB import PDBParser
        >>> from Bio.PDB.SASA import ShrakeRupley
        >>> p = PDBParser(QUIET=1)
        >>> # This assumes you have a local copy of 1LCD.pdb in a directory called "PDB"
        >>> struct = p.get_structure("1LCD", "PDB/1LCD.pdb")
        >>> sr = ShrakeRupley()
        >>> sr.compute(struct, level="S")
        >>> print(round(struct.sasa, 2))
        7053.43
        >>> print(round(struct[0]["A"][11]["OE1"].sasa, 2))
        9.64
        """
        is_valid = hasattr(entity, "level") and entity.level in {"R", "C", "M", "S"}
        if not is_valid:
            raise ValueError(
                f"Invalid entity type '{type(entity)}'. "
                "Must be Residue, Chain, Model, or Structure"
            )

        if level not in _ENTITY_HIERARCHY:
            raise ValueError(f"Invalid level '{level}'. Must be A, R, C, M, or S.")
        elif _ENTITY_HIERARCHY[level] > _ENTITY_HIERARCHY[entity.level]:
            raise ValueError(
                f"Level '{level}' must be equal or smaller than input entity: {entity.level}"
            )

        # Get atoms onto list for lookup
        atoms = list(entity.get_atoms())
        n_atoms = len(atoms)
        if not n_atoms:
            raise ValueError("Entity has no child atoms.")

        # Get coordinates as a numpy array
        # We trust DisorderedAtom and friends to pick representatives.
        coords = np.array([a.coord for a in atoms], dtype=np.float64)

        # Pre-compute atom neighbors using KDTree
        kdt = KDTree(coords, 10)

        # Pre-compute radius * probe table
        radii_dict = self.radii_dict
        radii = np.array([radii_dict[a.element] for a in atoms], dtype=np.float64)
        radii += self.probe_radius
        radii_sq = radii * radii
        twice_maxradii = np.max(radii) * 2

        # Find all candidate overlapping atom pairs in a single KDTree pass
        pairs = kdt.neighbor_search(twice_maxradii)
        n_raw = len(pairs)
        idx1 = np.fromiter(map(attrgetter("index1"), pairs), dtype=np.intp, count=n_raw)
        idx2 = np.fromiter(map(attrgetter("index2"), pairs), dtype=np.intp, count=n_raw)

        # Evaluate sphere-point occlusion in vectorized chunks with bit-packed masks.
        # For an atom pair (i, j) with delta = coords[j] - coords[i] and unit sphere
        # point p on atom i: ||r_i * p - delta||^2 <= r_j^2 is equivalent to
        # p . delta >= (r_i^2 + ||delta||^2 - r_j^2) / (2 * r_i), and symmetrically
        # for atom j: p . delta <= -(r_j^2 + ||delta||^2 - r_i^2) / (2 * r_j).
        sphere_T = np.ascontiguousarray(self._sphere.T, dtype=np.float64)
        n_pts = self.n_points
        n_bytes = (n_pts + 7) // 8
        n_u64 = (n_pts + 63) // 64
        occluded_u64 = np.zeros((n_atoms, n_u64), dtype=np.uint64)

        chunk = max(256, min(8192, (8192 * 100) // max(n_pts, 1)))
        buf1 = np.zeros((chunk, n_u64 * 8), dtype=np.uint8)
        buf2 = np.zeros((chunk, n_u64 * 8), dtype=np.uint8)
        for start in range(0, n_raw, chunk):
            end = min(start + chunk, n_raw)
            c1 = idx1[start:end]
            c2 = idx2[start:end]
            delta = coords[c2] - coords[c1]
            dist_sq = (delta * delta).sum(axis=1)
            r1 = radii[c1]
            r2 = radii[c2]
            r_sum = r1 + r2
            keep = dist_sq < r_sum * r_sum
            if not np.all(keep):
                c1 = c1[keep]
                c2 = c2[keep]
                delta = delta[keep]
                dist_sq = dist_sq[keep]
                r1 = r1[keep]
                r2 = r2[keep]
            m = len(c1)
            if m == 0:
                continue
            r1_sq = r1 * r1
            r2_sq = r2 * r2
            dots = delta @ sphere_T
            rhs1 = (r1_sq + dist_sq - r2_sq) * (0.5 / r1)
            rhs2 = -(r2_sq + dist_sq - r1_sq) * (0.5 / r2)
            b1 = buf1[:m]
            b2 = buf2[:m]
            b1[:, :n_bytes] = np.packbits(dots >= rhs1[:, None], axis=1)
            b2[:, :n_bytes] = np.packbits(dots <= rhs2[:, None], axis=1)
            np.bitwise_or.at(occluded_u64, c1, b1.view(np.uint64))
            np.bitwise_or.at(occluded_u64, c2, b2.view(np.uint64))

        asa_counts = n_pts - _POPCOUNT_LUT[occluded_u64.view(np.uint8)].sum(axis=1)

        # Convert accessible point count to surface area in A**2
        f = radii_sq * (4 * np.pi / n_pts)
        asa_array = asa_counts * f

        # Set atom .sasa
        for i, atom in enumerate(atoms):
            atom.sasa = asa_array[i]

        # Aggregate values per entity level if necessary
        if level != "A":
            entities = set(atoms)
            target = _ENTITY_HIERARCHY[level]
            for _ in range(target):
                entities = {e.parent for e in entities}

            atomdict = {a.full_id: idx for idx, a in enumerate(atoms)}
            for e in entities:
                e_atoms = [atomdict[a.full_id] for a in e.get_atoms()]
                e.sasa = asa_array[e_atoms].sum()
