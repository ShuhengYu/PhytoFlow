"""Process-wide Matplotlib rendering lock to prevent concurrent state corruption across workers and BioCharts."""

from __future__ import annotations

import threading

MPL_RENDER_LOCK = threading.RLock()
