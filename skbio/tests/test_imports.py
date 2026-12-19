# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import subprocess
import sys
import unittest


class TestDeferredImports(unittest.TestCase):
    def test_import_skbio_defers_heavy_scipy_subpackages(self):
        code = (
            "import sys, skbio\n"
            "deferred = ("
            "'scipy.stats', "
            "'scipy.optimize', "
            "'scipy.cluster', "
            "'scipy.cluster.hierarchy'"
            ")\n"
            "loaded = [m for m in deferred if m in sys.modules]\n"
            "assert not loaded, f'Unexpectedly loaded on import skbio: {loaded}'\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", code],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            result.returncode,
            0,
            msg=f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        )


if __name__ == "__main__":
    unittest.main()
