# Copyright 2001 by Gavin E. Crooks.  All rights reserved.
# Modifications Copyright 2010 Jeffrey Finkelstein. All rights reserved.
#
# This code is part of the Biopython distribution and governed by its
# license.  Please see the LICENSE file that should have been included
# as part of this package.

"""Unit test for MySQL with Bio.SCOP."""

import unittest
from io import StringIO

from Bio import MissingExternalDependencyError
from Bio.SCOP import Astral
from Bio.SCOP import Scop

try:
    import MySQLdb as db_driver
except ImportError:
    try:
        import mysql.connector as db_driver
    except ImportError:
        raise MissingExternalDependencyError(
            "Install MySQLdb or mysql.connector to test MySQL with Bio.SCOP"
        ) from None

# Values match https://www.appveyor.com/docs/services-databases/
# TODO - Should this share the BioSQL test configuration?
dbhost = "localhost"
dbuser = "root"
dbpasswd = "Password12!"
testdb = "scop_test"

try:
    conn = db_driver.connect(host=dbhost, user=dbuser, password=dbpasswd)
except Exception as e:
    raise MissingExternalDependencyError(
        f"MySQL credential mis-match for testing with Bio.SCOP: {e}"
    ) from None

# drop any existing database
try:
    sql = r"DROP DATABASE " + testdb
    conn.cursor().execute(sql, ())
except (
    db_driver.OperationalError,
    db_driver.Error,
    db_driver.DatabaseError,
):
    # the database didn't exist
    pass

# create a new database
conn.cursor().execute("CREATE DATABASE " + testdb)
conn.cursor().execute("USE " + testdb)
conn.commit()


class AstralTests(unittest.TestCase):
    def test_astral_db(self):
        scop = Scop(dir_path="SCOP", version="test")
        astral = Astral(scop=scop, dir_path="SCOP", version="test")
        self.assertEqual(astral.getSeqBySid("d3sdha_"), "AAAAA")

        # Write to the DB:
        astral.writeToSQL(conn)
        conn.commit()
        del astral

        # Load from the DB:
        astral = Astral(scop=scop, db_handle=conn)
        self.assertEqual(astral.getSeqBySid("d3sdha_"), "AAAAA")


if __name__ == "__main__":
    runner = unittest.TextTestRunner(verbosity=2)
    unittest.main(testRunner=runner)
