r"""Configuration Options
=====================

.. currentmodule:: skbio

This module provides a configuration system that controls the global behavior of all
scikit-bio functionalities.

Functions
---------

.. autosummary::
   :toctree: generated/

   get_config
   set_config
   config_context


.. _configuration:

Available options
-----------------

The available options, their accepted values, and their defaults are listed below.

{option_catalog}

.. versionchanged:: 0.7.4
    Added option ``compute_engine``.


Tutorial
--------

Inspecting and changing global options
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Inspect all current options with :func:`get_config`, or query a single option by name.
The returned dictionary is a copy, so modifying it does not change scikit-bio's
configuration.

>>> from skbio import get_config, set_config, config_context
>>> sorted(get_config())
['compute_engine', 'table_output']
>>> get_config('table_output')
'pandas'

Use :func:`set_config` to change an option globally for the rest of the Python session.
Settings are not saved between sessions, and only functions that support a given option
are affected. For example, :func:`~skbio.stats.ordination.pcoa` returns coordinates as
a pandas ``DataFrame`` by default, but switching ``table_output`` to ``'numpy'`` makes
it return a NumPy array instead:

>>> from skbio import DistanceMatrix
>>> from skbio.stats.ordination import pcoa
>>> dm = DistanceMatrix(
...     [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]],
...     ids=['s1', 's2', 's3'],
... )
>>> type(pcoa(dm).samples).__name__
'DataFrame'

>>> set_config('table_output', 'numpy')
>>> type(pcoa(dm).samples).__name__
'ndarray'
>>> set_config('table_output', 'pandas')

Temporary overrides with a context manager
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Often you only want a different setting for part of a workflow—without changing the
global configuration for the rest of your code. Use :func:`config_context` in a
``with`` statement to temporarily override one or more options. Once the block exits
(normally or via an exception), the previous values are automatically restored:

>>> with config_context(table_output='numpy'):
...     print(type(pcoa(dm).samples).__name__)
ndarray
>>> type(pcoa(dm).samples).__name__
'DataFrame'

Context blocks can be nested, with inner blocks inheriting outer overrides and
restoring them on exit. Overrides are isolated across Python threads and
asynchronous tasks, so concurrent code can use different configurations safely
without interfering with each other.

Option priority
^^^^^^^^^^^^^^^

When an option is set in more than one place, the more specific setting takes
priority (from highest to lowest):

1. Explicit function argument (when not ``None``)
2. Temporary setting from :func:`config_context`
3. Global setting from :func:`set_config`
4. Built-in default

For instance, passing ``engine='cython'`` directly to a function always overrides
``compute_engine`` set via :func:`config_context` or :func:`set_config`:

>>> with config_context(compute_engine='fast'):
...     print(get_config('compute_engine'))
...     res = pcoa(dm, engine='cython')
fast
>>> get_config('compute_engine')
'cython'

Note that calling :func:`set_config` inside a ``with config_context(...)`` block still
updates the global setting. Any option currently overridden by the active context
remains masked until the block exits, while other options reflect the change
immediately.

"""  # noqa: D205, D415

# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Any


# The conservative engine. Also what "fast" degrades to when a function offers
# nothing faster, so it cannot depend on the current value of the option.
_DEFAULT_ENGINE = "cython"

# Default, accepted values, and description for each option.
_OPTION_DEFINITIONS = {
    "table_output": (
        "pandas",
        ("pandas", "numpy", "polars"),
        "Preferred table output format. See :ref:`table_output`.",
    ),
    "compute_engine": (
        _DEFAULT_ENGINE,
        ("cython", "numba", "fast"),
        "Default compute engine. See :ref:`compute_engines`.",
    ),
}
_SKBIO_OPTIONS = {key: spec[0] for key, spec in _OPTION_DEFINITIONS.items()}

# Active overrides for config_context (None when no context is active).
_CONTEXT_OPTIONS: ContextVar[dict[str, Any] | None] = ContextVar(
    "skbio_config_overrides", default=None
)

# Keep the documented catalog in sync with validation and defaults.
__doc__ = __doc__.replace(
    "{option_catalog}",
    "\n\n".join(
        f"**{key}** : {{{', '.join(repr(value) for value in values)}}}, "
        f"default={default!r}\n    {description}"
        for key, (default, values, description) in _OPTION_DEFINITIONS.items()
    ),
)


def _validate_option(option: str, value: Any) -> None:
    if option not in _OPTION_DEFINITIONS:
        raise KeyError(f"Unknown option: '{option}'.")
    if value not in _OPTION_DEFINITIONS[option][1]:
        raise ValueError(f"Unsupported value '{value}' for '{option}'.")


def set_config(option: str, value: Any):
    """Set a global scikit-bio configuration option.

    Parameters
    ----------
    option : str
        Option to modify. See :ref:`available options <configuration>`.
    value : Any
        New value. Explicit function arguments and active :func:`config_context`
        blocks take priority over this global setting.

    Raises
    ------
    KeyError
        If the option is unknown.
    ValueError
        If the value is unsupported for this option.

    See Also
    --------
    get_config
    config_context

    Notes
    -----
    ``set_config`` always updates the global configuration, even when called
    inside a :func:`config_context` block. If ``option`` is currently
    overridden by an active context, that temporary setting masks the new
    global value until the context exits. Other options reflect the updated
    value immediately.

    Examples
    --------
    >>> from skbio import get_config, set_config
    >>> previous = get_config('table_output')
    >>> set_config('table_output', 'numpy')
    >>> get_config('table_output')
    'numpy'
    >>> set_config('table_output', previous)

    """
    _validate_option(option, value)
    _SKBIO_OPTIONS[option] = value


def get_config(option: str | None = None) -> Any:
    """Get one or all current scikit-bio configuration values.

    Parameters
    ----------
    option : str or None, optional
        Option to inspect. See :ref:`available options <configuration>`. If None
        (default), return all current options.

        .. versionchanged:: 0.7.4
            Can be omitted to return all options.

    Returns
    -------
    Any or dict of str to Any
        Current value for ``option`` (reflecting any active
        :func:`config_context` override, otherwise the global setting), or a
        new dictionary of all current values keyed by option name. Changing
        the returned dictionary does not change configuration.

    Raises
    ------
    KeyError
        If the option is unknown.

    See Also
    --------
    set_config
    config_context

    Examples
    --------
    >>> from skbio import get_config
    >>> sorted(get_config())
    ['compute_engine', 'table_output']

    """
    overrides = _CONTEXT_OPTIONS.get()
    if option is None:
        return {**_SKBIO_OPTIONS, **overrides} if overrides else _SKBIO_OPTIONS.copy()
    if overrides and option in overrides:
        return overrides[option]
    try:
        return _SKBIO_OPTIONS[option]
    except KeyError:
        raise KeyError(f"Unknown option: '{option}'.")


@contextmanager
def config_context(**kwargs: Any) -> Iterator[None]:
    """Context manager to temporarily set configuration options in a ``with`` block.

    Use this context manager to override one or more scikit-bio options within
    a controlled block without modifying the global configuration. Previous
    values are automatically restored when the block exits, even if an
    exception is raised.

    .. versionadded:: 0.7.5

    Parameters
    ----------
    **kwargs : Any
        Configuration option names and temporary values to apply within the
        ``with`` block. See :ref:`available options <configuration>` for valid
        option names and accepted values. Calling ``config_context()`` with no
        arguments is allowed and acts as a no-op.

    Yields
    ------
    None
        Control is yielded to the ``with`` block with the requested overrides
        active in the current execution context.

    Raises
    ------
    KeyError
        If any option name is unknown.
    ValueError
        If any value is unsupported for its option.

    See Also
    --------
    get_config
    set_config

    Notes
    -----
    All option names and values are validated before any override is applied,
    so an invalid argument leaves the current configuration unchanged.

    When an option is set in more than one place, priority runs from highest
    to lowest: explicit function argument > :func:`config_context` >
    :func:`set_config` > built-in default.

    Contexts may be nested. An inner context inherits outer overrides and may
    replace any subset of options. Previous values are always restored on exit,
    including when an exception is raised inside the block.

    Overrides are stored in a :class:`contextvars.ContextVar`, so they are
    isolated across Python threads and asynchronous tasks without mutating
    global configuration. Calling :func:`set_config` inside a context still
    updates the global setting. Any option overridden by the context remains
    masked until exit. This context manager scopes scikit-bio configuration
    values only and does not configure backend runtime thread pools.

    Examples
    --------
    Override multiple options temporarily and nest an inner override:

    >>> from skbio import config_context, get_config
    >>> with config_context(compute_engine='fast', table_output='numpy'):
    ...     print(get_config('compute_engine'), get_config('table_output'))
    ...     with config_context(compute_engine='numba'):
    ...         print(get_config('compute_engine'), get_config('table_output'))
    ...     print(get_config('compute_engine'))
    fast numpy
    numba numpy
    fast
    >>> get_config('compute_engine'), get_config('table_output')
    ('cython', 'pandas')

    """
    # Validate all overrides before modifying context state so invalid input
    # never leaves a partial override installed.
    for option, value in kwargs.items():
        _validate_option(option, value)

    if not kwargs:
        yield
        return

    previous = _CONTEXT_OPTIONS.get()
    overrides = {**(previous or {}), **kwargs}
    token = _CONTEXT_OPTIONS.set(overrides)
    try:
        yield
    finally:
        _CONTEXT_OPTIONS.reset(token)


def _resolve_engine(engine, supported, fast=None):
    """Resolve the compute engine for a function call.

    Parameters
    ----------
    engine : str or None
        The engine requested by the caller. If None, the global default
        (``get_config('compute_engine')``) is used.
    supported : tuple of str
        The engines this function supports (e.g. ``('cython', 'numba')``).
    fast : str, optional
        What ``engine='fast'`` resolves to for this function. The caller
        decides, since which engine is fastest depends on the function and on
        what is installed. If not given, ``'fast'`` resolves to the
        conservative default engine, which makes it a no-op for functions that
        have nothing faster to offer.

    Returns
    -------
    str
        The resolved engine name.

    Raises
    ------
    ValueError
        If the resolved engine is not in ``supported``.
    ImportError
        If ``'numba'`` is requested but Numba is not installed.

    """
    if engine is None:
        engine = get_config("compute_engine")
    # Resolved after the global default is read, so a single branch handles
    # "fast" wherever it came from. The fallback is the conservative engine
    # rather than a re-read of the option, so a function that offers nothing
    # faster degrades instead of raising.
    if engine == "fast":
        engine = fast if fast is not None else _DEFAULT_ENGINE
    if engine not in supported:
        raise ValueError(
            f"engine='{engine}' is not supported here; choose from {supported}."
        )
    if engine == "numba":
        try:
            import numba  # noqa: F401
        except ImportError:
            raise ImportError("engine='numba' requires the optional numba dependency.")
    return engine
