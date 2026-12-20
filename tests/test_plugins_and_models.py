"""Tests for Plugin SDK v1 manifests and data contracts."""

from __future__ import annotations

from phytoflow.core.plugins import PluginRegistry


def test_plugin_manifests_load_cleanly() -> None:
    registry = PluginRegistry()
    plugins = {p.id: p for p in registry.list_plugins()}
    assert "plant-rnaseq" in plugins
    assert "plant-gene-family" in plugins

    rnaseq = plugins["plant-rnaseq"]
    assert rnaseq.status == "ready"
    assert len(rnaseq.steps) == 6
    assert "remote_ssh" in rnaseq.supported_modes

    gf = plugins["plant-gene-family"]
    assert gf.status == "ready"
    assert any(s.id == "cis" for s in gf.steps)
