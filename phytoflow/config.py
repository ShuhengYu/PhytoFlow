"""Application configuration, workspace paths, and SSH profile storage."""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path
from typing import List, Optional

from pydantic import BaseModel, Field

from phytoflow import __version__


def get_bundle_root() -> Path:
    """Return root directory for static assets/plugins (supports PyInstaller frozen mode)."""
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        return Path(sys._MEIPASS)
    return Path(__file__).resolve().parent.parent


def get_app_data_dir() -> Path:
    """Return user-writable persistent directory for PhytoFlow jobs, profiles, and logs."""
    override = os.environ.get("PHYTOFLOW_DATA_DIR")
    if override:
        base = Path(override)
    elif sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local")) / "PhytoFlow"
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support" / "PhytoFlow"
    else:
        base = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "phytoflow"
    # A preview must not edit stable jobs, profiles or logs on first launch.
    if not override and re.match(r"^\d+\.\d+\.\d+(?:a|b|rc)\d+", __version__):
        # Legacy x.y.0 previews share x.y. A patch preview must not change
        # the earlier alpha's jobs or profiles when opened for the first time.
        major,minor,tail=__version__.split(".",2)
        channel = f"{major}.{minor}" if tail.startswith("0") else __version__
        base = base.with_name(base.name + "-preview-" + channel)
    base.mkdir(parents=True, exist_ok=True)
    return base


class ServerProfile(BaseModel):
    """Remote Linux SSH server profile (no root or Docker required)."""

    id: str
    name: str
    host: str
    user: str
    port: int = 22
    identity_file: Optional[str] = None
    ssh_alias: Optional[str] = None
    remote_work_root: str = "/tmp/phytoflow_jobs"
    conda_base: str = "~/miniconda3"
    rna_env: str = "phytoflow_rna"
    r_env: str = "phytoflow_r"
    gf_env: str = "phytoflow_gf"
    max_threads: int = Field(default=8, ge=1, le=64)
    load_guard_ratio: float = Field(default=0.85, ge=0.2, le=2.0)


def default_profiles() -> List[ServerProfile]:
    """New installations start empty. Existing saved profiles remain untouched."""
    return []


class ProfileStore:
    """JSON-backed persistence for remote SSH profiles."""

    def __init__(self, data_dir: Optional[Path] = None) -> None:
        self.data_dir = data_dir or get_app_data_dir()
        self.path = self.data_dir / "profiles.json"

    def list_profiles(self) -> List[ServerProfile]:
        if not self.path.exists():
            defaults = default_profiles()
            if defaults:
                self._save(defaults)
            return defaults
        raw = json.loads(self.path.read_text(encoding="utf-8"))
        return [ServerProfile.model_validate(item) for item in raw]

    def get(self, profile_id: str) -> Optional[ServerProfile]:
        for p in self.list_profiles():
            if p.id == profile_id:
                return p
        return None

    def upsert(self, profile: ServerProfile) -> ServerProfile:
        items = [p for p in self.list_profiles() if p.id != profile.id]
        items.append(profile)
        self._save(items)
        return profile

    def delete(self, profile_id: str) -> bool:
        items = self.list_profiles()
        kept = [p for p in items if p.id != profile_id]
        if len(kept) == len(items):
            return False
        self._save(kept)
        return True

    def _save(self, items: List[ServerProfile]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(
            json.dumps([p.model_dump() for p in items], indent=2, ensure_ascii=False),
            encoding="utf-8",
        )
