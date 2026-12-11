"""Plugin SDK v1 manifest discovery and validation."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional

from phytoflow.config import get_bundle_root
from phytoflow.core.models import PluginManifest


class PluginRegistry:
    """Loads declarative plugin.manifest.json descriptors from the plugins directory."""

    def __init__(self, plugins_dir: Optional[Path] = None) -> None:
        self.plugins_dir = plugins_dir or (get_bundle_root() / "plugins")
        self._manifests: Dict[str, PluginManifest] = {}
        self._paths: Dict[str, Path] = {}
        self.reload()

    def reload(self) -> None:
        self._manifests.clear()
        self._paths.clear()
        if not self.plugins_dir.exists():
            return
        for manifest_file in sorted(self.plugins_dir.glob("*/plugin.manifest.json")):
            try:
                data = json.loads(manifest_file.read_text(encoding="utf-8"))
                manifest = PluginManifest.model_validate(data)
                self._manifests[manifest.id] = manifest
                self._paths[manifest.id] = manifest_file.parent
            except Exception as exc:  # pragma: no cover - defensive logging
                print(f"[PhytoFlow] Failed to load plugin manifest {manifest_file}: {exc}")

    def list_plugins(self) -> List[PluginManifest]:
        return list(self._manifests.values())

    def get(self, plugin_id: str) -> Optional[PluginManifest]:
        return self._manifests.get(plugin_id)

    def get_plugin_dir(self, plugin_id: str) -> Optional[Path]:
        return self._paths.get(plugin_id)
