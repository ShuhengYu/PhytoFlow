"""Wait for real application jobs through their executor futures."""

import pytest


@pytest.fixture
def observe_jobs(monkeypatch):
    def observe(app):
        pending = []
        pool = app.state.job_manager._executor
        submit = pool.submit

        def capture(*args, **kwargs):
            future = submit(*args, **kwargs)
            pending.append(future)
            return future

        monkeypatch.setattr(pool, "submit", capture)
        return pending

    return observe
