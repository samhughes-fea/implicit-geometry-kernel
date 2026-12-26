"""Environment variables are IGK_*; the old SECTION_GEOMETRY_* names warn until 0.9.18."""

import pytest

from implicit_geometry_kernel._env import env_flag, env_setting
from implicit_geometry_kernel.section.properties.backend import props_backend_from_env


def test_new_name_wins(monkeypatch):
    monkeypatch.setenv("IGK_PROPS_BACKEND", "green")
    monkeypatch.setenv("SECTION_GEOMETRY_PROPS_BACKEND", "grid")
    assert props_backend_from_env() == "green"


def test_old_name_warns(monkeypatch):
    monkeypatch.delenv("IGK_PROPS_BACKEND", raising=False)
    monkeypatch.setenv("SECTION_GEOMETRY_PROPS_BACKEND", "grid")
    with pytest.deprecated_call(match="IGK_PROPS_BACKEND"):
        assert props_backend_from_env() == "grid"


def test_default_and_flag(monkeypatch):
    for name in ("IGK_QT_DEPTH", "SECTION_GEOMETRY_QT_DEPTH", "IGK_REDISTANCE", "SECTION_GEOMETRY_REDISTANCE"):
        monkeypatch.delenv(name, raising=False)
    assert env_setting("QT_DEPTH", "7") == "7"
    assert env_flag("REDISTANCE") is False
    monkeypatch.setenv("IGK_REDISTANCE", "yes")
    assert env_flag("REDISTANCE") is True


def test_section_options_read_the_old_quadtree_names_with_a_warning(monkeypatch):
    from implicit_geometry_kernel.section.spec.options import SectionOptions

    monkeypatch.delenv("IGK_QT_DEPTH", raising=False)
    monkeypatch.setenv("SECTION_GEOMETRY_QT_DEPTH", "5")
    with pytest.warns(DeprecationWarning, match="SECTION_GEOMETRY_QT_DEPTH"):
        assert SectionOptions().qt_depth == 5
    monkeypatch.setenv("IGK_QT_DEPTH", "6")
    assert SectionOptions().qt_depth == 6
