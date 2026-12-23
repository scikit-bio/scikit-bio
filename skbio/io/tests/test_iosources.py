# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import io
import unittest
from pathlib import Path
from tempfile import TemporaryFile
from unittest.mock import patch

import requests

from skbio.io._iosources import IOSource, Compressor, HTTPSource


class TestIOSource(unittest.TestCase):

    def setUp(self):
        self.file = 'somepath'
        self.file_path = Path('somepath')
        self.options = {'a': 1, 'b': 2}

        self.source = IOSource(self.file, self.options)
        self.source_path = IOSource(self.file_path, self.options)

    def test_attributes(self):
        self.assertEqual(self.source.file, self.file)
        self.assertEqual(self.source.options, self.options)
        self.assertEqual(self.source_path.file, self.file_path)
        self.assertEqual(self.source_path.options, self.options)

    def test_can_read(self):
        self.assertEqual(self.source.can_read(), False)
        self.assertEqual(self.source_path.can_read(), False)

    def test_can_write(self):
        self.assertEqual(self.source.can_write(), False)
        self.assertEqual(self.source_path.can_write(), False)

    def test_get_reader(self):
        with self.assertRaises(NotImplementedError):
            self.source.get_reader()
            self.source_path.get_reader()

    def test_get_writer(self):
        with self.assertRaises(NotImplementedError):
            self.source.get_writer()
            self.source_path.get_writer()


class TestHTTPSource(unittest.TestCase):
    def setUp(self):
        self.source = HTTPSource("https://example.org/data", {})
        self.response = requests.Response()
        self.response.status_code = 200
        self.response.raw = io.BytesIO()
        self.get = self.enterContext(patch("requests.get", return_value=self.response))
        # Track the file the spool creates when it rolls over to disk.
        self.tmp = self.enterContext(TemporaryFile())
        self.enterContext(patch("tempfile.TemporaryFile", return_value=self.tmp))

    def test_stream_to_seekable_file(self):
        self.response.raw = io.BytesIO(b"start" + b"x" * (1024 * 1024) + b"end")
        with self.source.get_reader() as reader:
            self.get.assert_called_once_with(self.source.file, stream=True)
            self.assertFalse(reader.writable())
            self.assertTrue(reader.peek(5).startswith(b"start"))
            reader.seek(-3, io.SEEK_END)
            self.assertEqual(reader.read(), b"end")
            reader.seek(0)
            self.assertEqual(reader.read(5), b"start")
        self.assertTrue(self.tmp.closed)

    def test_interrupted_download(self):
        def chunks(chunk_size):
            # Check that data is written incrementally before the failure.
            self.assertGreater(chunk_size, 0)
            chunk = b"x" * chunk_size
            count = (1024 * 1024) // chunk_size + 1
            for _ in range(count):
                yield chunk
            self.assertEqual(self.tmp.tell(), count * chunk_size)
            raise requests.ConnectionError("interrupted")

        self.response.iter_content = chunks
        with self.assertRaises(requests.ConnectionError):
            self.source.get_reader()
        self.assertTrue(self.tmp.closed)
        self.assertTrue(self.response.raw.closed)

    def test_http_error(self):
        self.response.status_code = 404
        with self.assertRaises(requests.HTTPError):
            self.source.get_reader()
        self.assertTrue(self.response.raw.closed)


class TestCompressor(TestIOSource):
    def setUp(self):
        super(TestCompressor, self).setUp()
        self.compressor = Compressor(self.file, self.options)

    def test_can_write(self):
        self.assertEqual(self.compressor.can_write(), True)


if __name__ == "__main__":
    unittest.main()
