# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import asyncio
import threading
from unittest import TestCase, main
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose
import pandas as pd

from skbio import config_context, get_config, set_config
from skbio.stats.ordination import pcoa, center_distance_matrix
from skbio.table._tabular import _create_table
from skbio._config import _resolve_engine
from skbio.util import numba_code


class TestOptions(TestCase):
    def setUp(self):
        self.original = get_config()
        set_config("compute_engine", "cython")
        set_config("table_output", "pandas")

    def tearDown(self):
        for option, value in self.original.items():
            set_config(option, value)

    def test_set_config_bad_option(self):
        with self.assertRaisesRegex(KeyError, "Unknown option: 'nonsense'."):
            set_config("nonsense", "asdf")

    def test_set_config_bad_value(self):
        with self.assertRaisesRegex(
            ValueError, "Unsupported value 'asdf' for 'table_output'."
        ):
            set_config("table_output", "asdf")

    def test_get_config_bad_option(self):
        with self.assertRaisesRegex(KeyError, "Unknown option: 'frontend'."):
            get_config("frontend")

    def test_engine_default_is_cython(self):
        self.assertEqual(get_config("compute_engine"), "cython")

    def test_set_engine_valid(self):
        set_config("compute_engine", "numba")
        self.assertEqual(get_config("compute_engine"), "numba")

    def test_set_engine_bad_value(self):
        with self.assertRaisesRegex(
            ValueError, "Unsupported value 'julia' for 'compute_engine'."
        ):
            set_config("compute_engine", "julia")

    def test_set_engine_fast(self):
        set_config("compute_engine", "fast")
        self.assertEqual(get_config("compute_engine"), "fast")

    def test_get_all_is_copy(self):
        set_config("compute_engine", "fast")
        options = get_config()
        self.assertEqual(options, {"compute_engine": "fast", "table_output": "pandas"})
        options["compute_engine"] = "numba"
        options["unknown"] = "value"
        self.assertEqual(get_config("compute_engine"), "fast")
        self.assertNotIn("unknown", get_config())

    def test_invalid_option_does_not_change_settings(self):
        for option in ("unknown", "engine"):
            before = get_config()
            with self.assertRaisesRegex(KeyError, "Unknown option"):
                get_config(option)
            with self.assertRaisesRegex(KeyError, "Unknown option"):
                set_config(option, "numba")
            self.assertEqual(get_config(), before)

    def test_invalid_value_does_not_change_settings(self):
        before = get_config()
        with self.assertRaises(ValueError):
            set_config("compute_engine", "invalid")
        self.assertEqual(get_config(), before)


class TestResolveEngine(TestCase):
    def setUp(self):
        self._original = get_config("compute_engine")

    def tearDown(self):
        set_config("compute_engine", self._original)

    def test_none_uses_global_default(self):
        set_config("compute_engine", "cython")
        self.assertEqual(_resolve_engine(None, ("cython", "numba")), "cython")

    def test_explicit_cython(self):
        self.assertEqual(_resolve_engine("cython", ("cython", "numba")), "cython")

    def test_unsupported_value_raises(self):
        with self.assertRaisesRegex(ValueError, "engine='julia' is not supported"):
            _resolve_engine("julia", ("cython", "numba"))

    def test_engine_not_in_supported_raises(self):
        with self.assertRaisesRegex(ValueError, "engine='numba' is not supported"):
            _resolve_engine("numba", ("cython",))

    def test_numba_requested_but_absent_raises(self):
        # Simulate Numba not being installed.
        import builtins

        real_import = builtins.__import__

        def fake_import(name, *args, **kwargs):
            if name == "numba":
                raise ImportError("no numba")
            return real_import(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=fake_import):
            with self.assertRaisesRegex(ImportError, "requires the optional numba"):
                _resolve_engine("numba", ("cython", "numba"))

    def test_fast_uses_caller_target(self):
        # A target the resolver could not have arrived at on its own shows that
        # the caller's value is what gets used, and needs no optional
        # dependency to check. The name is deliberately nonsense so that it
        # cannot be read as an engine scikit-bio might one day support.
        with self.assertRaisesRegex(
            ValueError, "engine='SantaGoesSkiing' is not supported"
        ):
            _resolve_engine("fast", ("cython", "numba"), fast="SantaGoesSkiing")
        self.assertEqual(
            _resolve_engine("fast", ("cython", "numba"), fast="cython"), "cython"
        )

    @numba_code
    def test_fast_resolves_to_numba(self):
        # The production case: every wired call site passes "numba" when numba
        # imports. Marked, since resolving to it imports numba.
        self.assertEqual(
            _resolve_engine("fast", ("cython", "numba"), fast="numba"), "numba"
        )

    def test_fast_without_target_is_default(self):
        # A function with nothing faster to offer does not pass fast=, and
        # engine="fast" then has to be a no-op rather than an error.
        set_config("compute_engine", "cython")
        self.assertEqual(_resolve_engine("fast", ("cython", "numba")), "cython")

    def test_global_fast_uses_caller_target(self):
        set_config("compute_engine", "fast")
        self.assertEqual(
            _resolve_engine(None, ("cython", "numba"), fast="cython"), "cython"
        )

    def test_global_fast_without_target(self):
        set_config("compute_engine", "fast")
        self.assertEqual(_resolve_engine(None, ("cython", "numba")), "cython")
        self.assertEqual(_resolve_engine("fast", ("cython", "numba")), "cython")

    def test_explicit_engine_overrides_global(self):
        set_config("compute_engine", "numba")
        self.assertEqual(_resolve_engine("cython", ("cython", "numba")), "cython")

    @numba_code
    def test_global_fast_selects_numba(self):
        set_config("compute_engine", "fast")
        self.assertEqual(
            _resolve_engine(None, ("cython", "numba"), fast="numba"), "numba"
        )

    @numba_code
    def test_pcoa_global_numba_bypasses_binaries(self):
        data = np.array([[0., 1., 2.], [1., 0., 1.], [2., 1., 0.]])
        set_config("compute_engine", "numba")
        module = "skbio.stats.ordination._principal_coordinate_analysis"
        with patch(module + "._skbb_pcoa_fsvd_available") as available:
            result = pcoa(data, method="fsvd", dimensions=1, seed=0)
            available.assert_not_called()
        assert_allclose(result.eigvals, [2.], atol=1e-12)

    def test_center_global_fast(self):
        data = np.array([[0., 2.], [2., 0.]])
        set_config("compute_engine", "fast")
        result = center_distance_matrix(data)
        assert_allclose(result, [[1., -1.], [-1., 1.]])
        assert_allclose(data, [[0., 2.], [2., 0.]])

    def test_fast_target_must_be_supported(self):
        with self.assertRaisesRegex(ValueError, "engine='numba' is not supported"):
            _resolve_engine("fast", ("cython",), fast="numba")


class TestConfigContext(TestCase):
    def setUp(self):
        self.original = get_config()
        set_config("compute_engine", "cython")
        set_config("table_output", "pandas")

    def tearDown(self):
        for option, value in self.original.items():
            set_config(option, value)

    def test_override_scope(self):
        with config_context(compute_engine="numba"):
            self.assertEqual(get_config("compute_engine"), "numba")
            self.assertEqual(
                get_config(), {"compute_engine": "numba", "table_output": "pandas"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

        # Multiple overrides and inheritance of non-default global values.
        with config_context(compute_engine="fast", table_output="numpy"):
            self.assertEqual(
                get_config(), {"compute_engine": "fast", "table_output": "numpy"}
            )
        set_config("table_output", "numpy")
        with config_context(compute_engine="fast"):
            self.assertEqual(
                get_config(), {"compute_engine": "fast", "table_output": "numpy"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "numpy"}
        )

    def test_nested(self):
        with config_context(compute_engine="fast", table_output="numpy"):
            with config_context(compute_engine="numba"):
                self.assertEqual(
                    get_config(), {"compute_engine": "numba", "table_output": "numpy"}
                )
            self.assertEqual(
                get_config(), {"compute_engine": "fast", "table_output": "numpy"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

    def test_exception_restores(self):
        with self.assertRaisesRegex(RuntimeError, "boom"):
            with config_context(compute_engine="numba", table_output="numpy"):
                raise RuntimeError("boom")
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

        with config_context(compute_engine="fast"):
            with self.assertRaisesRegex(RuntimeError, "inner"):
                with config_context(compute_engine="numba", table_output="numpy"):
                    raise RuntimeError("inner")
            self.assertEqual(
                get_config(), {"compute_engine": "fast", "table_output": "pandas"}
            )

        # Follow-up block starts from clean state after exceptions.
        with config_context(table_output="numpy"):
            self.assertEqual(
                get_config(), {"compute_engine": "cython", "table_output": "numpy"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

    def test_empty_noop(self):
        before = get_config()
        with config_context():
            self.assertEqual(get_config(), before)
        with config_context(compute_engine="fast"):
            with config_context():
                self.assertEqual(get_config("compute_engine"), "fast")
        self.assertEqual(get_config(), before)

    def test_invalid_atomic(self):
        for active in ({}, {"compute_engine": "fast"}):
            with config_context(**active):
                before = get_config()
                with self.assertRaisesRegex(KeyError, "Unknown option: 'nonsense'."):
                    with config_context(table_output="numpy", nonsense="value"):
                        pass
                self.assertEqual(get_config(), before)

                with self.assertRaisesRegex(
                    ValueError, "Unsupported value 'julia' for 'compute_engine'."
                ):
                    with config_context(table_output="numpy", compute_engine="julia"):
                        pass
                self.assertEqual(get_config(), before)

    def test_get_all_copy(self):
        with config_context(compute_engine="numba"):
            options = get_config()
            options["compute_engine"] = "fast"
            options["table_output"] = "numpy"
            options["unknown"] = "value"
            self.assertEqual(
                get_config(), {"compute_engine": "numba", "table_output": "pandas"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

    def test_set_config_inside(self):
        with config_context(compute_engine="numba"):
            set_config("compute_engine", "fast")
            set_config("table_output", "numpy")
            # Overridden key stays masked; unoverridden key reflects update.
            self.assertEqual(
                get_config(), {"compute_engine": "numba", "table_output": "numpy"}
            )
        self.assertEqual(
            get_config(), {"compute_engine": "fast", "table_output": "numpy"}
        )

    def test_resolve_engine(self):
        # Explicit argument > context > global.
        with config_context(compute_engine="numba"):
            self.assertEqual(_resolve_engine("cython", ("cython", "numba")), "cython")

        set_config("compute_engine", "numba")
        with config_context(compute_engine="cython"):
            self.assertEqual(_resolve_engine(None, ("cython", "numba")), "cython")

        set_config("compute_engine", "cython")
        with config_context(compute_engine="fast"):
            with self.assertRaisesRegex(
                ValueError, "engine='SantaGoesSkiing' is not supported"
            ):
                _resolve_engine(None, ("cython", "numba"), fast="SantaGoesSkiing")
            self.assertEqual(
                _resolve_engine(None, ("cython", "numba"), fast="cython"), "cython"
            )
        self.assertEqual(
            _resolve_engine(None, ("cython", "numba"), fast="SantaGoesSkiing"),
            "cython",
        )

    def test_thread_isolation(self):
        entered = threading.Barrier(3, timeout=5)
        checked = threading.Barrier(3, timeout=5)
        errors = []
        baseline = {"compute_engine": "cython", "table_output": "pandas"}

        def worker(engine, table):
            try:
                with config_context(compute_engine=engine, table_output=table):
                    entered.wait()
                    self.assertEqual(
                        get_config(), {"compute_engine": engine, "table_output": table}
                    )
                    checked.wait()
                self.assertEqual(get_config(), baseline)
            except BaseException as exc:
                errors.append(exc)
                entered.abort()
                checked.abort()

        threads = [
            threading.Thread(target=worker, args=("numba", "numpy")),
            threading.Thread(target=worker, args=("fast", "polars")),
        ]
        for t in threads:
            t.start()
        try:
            entered.wait()
            self.assertEqual(get_config(), baseline)
            checked.wait()
        finally:
            for t in threads:
                t.join(timeout=5)

        if errors:
            raise errors[0]
        self.assertEqual(get_config(), baseline)

    def test_asyncio_isolation(self):
        async def run_concurrent():
            e1, e2, done = asyncio.Event(), asyncio.Event(), asyncio.Event()

            async def worker(engine, own_ev, wait_ev, signal_done=None):
                self.assertEqual(get_config("table_output"), "numpy")
                with config_context(compute_engine=engine):
                    own_ev.set()
                    await wait_ev.wait()
                    self.assertEqual(
                        get_config(),
                        {"compute_engine": engine, "table_output": "numpy"},
                    )
                    if signal_done is not None:
                        signal_done.set()
                self.assertEqual(
                    get_config(), {"compute_engine": "cython", "table_output": "numpy"}
                )

            with config_context(table_output="numpy"):
                await asyncio.gather(
                    worker("numba", e1, e2, done),
                    worker("fast", e2, done),
                )
                self.assertEqual(
                    get_config(), {"compute_engine": "cython", "table_output": "numpy"}
                )

        asyncio.run(run_concurrent())
        self.assertEqual(
            get_config(), {"compute_engine": "cython", "table_output": "pandas"}
        )

    def test_center_explicit_arg(self):
        data = np.array([[0.0, 2.0], [2.0, 0.0]])
        with config_context(compute_engine="numba"):
            result = center_distance_matrix(data, engine="cython")
        assert_allclose(result, [[1.0, -1.0], [-1.0, 1.0]])

    @numba_code
    def test_center_dispatch(self):
        data = np.array([[0.0, 2.0], [2.0, 0.0]])
        cy_target = "skbio.stats.ordination._utils.center_distance_matrix_cy"
        with patch(cy_target) as mock_cy:
            with config_context(compute_engine="numba"):
                result = center_distance_matrix(data)
                mock_cy.assert_not_called()
                assert_allclose(result, [[1.0, -1.0], [-1.0, 1.0]])
                center_distance_matrix(data, engine="cython")
                self.assertEqual(mock_cy.call_count, 1)
            center_distance_matrix(data)
            self.assertEqual(mock_cy.call_count, 2)

    def test_table_output(self):
        data = np.array([[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]])
        self.assertIsInstance(pcoa(data).samples, pd.DataFrame)
        with config_context(table_output="numpy"):
            res = pcoa(data)
            self.assertIsInstance(res.samples, np.ndarray)
            self.assertIsInstance(res.eigvals, np.ndarray)
            self.assertIsInstance(
                _create_table([[1, 2]], backend="pandas"), pd.DataFrame
            )
        self.assertIsInstance(pcoa(data).samples, pd.DataFrame)


if __name__ == "__main__":
    main()
