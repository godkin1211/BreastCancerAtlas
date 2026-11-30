from __future__ import annotations

from contextlib import contextmanager
import warnings

from pandas.errors import Pandas4Warning


@contextmanager
def suppress_known_lifelines_deprecations():
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r".*sum will be keyword-only.*",
            category=Pandas4Warning,
            module=r"lifelines\.statistics",
        )
        warnings.filterwarnings(
            "ignore",
            message=r".*datetime\.datetime\.utcnow\(\) is deprecated.*",
            category=DeprecationWarning,
            module=r"lifelines\.fitters\.coxph_fitter",
        )
        yield
