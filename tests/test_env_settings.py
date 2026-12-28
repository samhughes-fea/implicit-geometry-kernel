"""Environment variables are IGK_*; the old SECTION_GEOMETRY_* names, deprecated in 0.9.15, are ignored since 0.9.18."""

import warnings

from implicit_geometry_kernel._env import env_flag, env_setting
from implicit_geometry_kernel.section.properties.backend import props_backend_from_env


def test_the_property_backend_reads_its_variable(monkeypatch):
    monkeypatch.setenv("IGK_PROPS_BACKEND", "green")
    assert props_backend_from_env() == "green"


def test_default_and_flag(monkeypatch):
    for name in ("IGK_QT_DEPTH", "IGK_REDISTANCE"):
        monkeypatch.delenv(name, raising=False)
    assert env_setting("QT_DEPTH", "7") == "7"
    assert env_flag("REDISTANCE") is False
    monkeypatch.setenv("IGK_REDISTANCE", "yes")
    assert env_flag("REDISTANCE") is True


def test_section_options_read_the_quadtree_names(monkeypatch):
    from implicit_geometry_kernel.section.spec.options import SectionOptions

    monkeypatch.setenv("IGK_QT_DEPTH", "6")
    assert SectionOptions().qt_depth == 6


def test_an_old_name_is_ignored_and_does_not_warn(monkeypatch):
    from implicit_geometry_kernel.provenance import environment_settings
    from implicit_geometry_kernel.section.spec.options import SectionOptions

    for name in ("IGK_PROPS_BACKEND", "IGK_QT_DEPTH"):
        monkeypatch.delenv(name, raising=False)
    depth = SectionOptions().qt_depth
    monkeypatch.setenv("SECTION_GEOMETRY_PROPS_BACKEND", "grid")
    monkeypatch.setenv("SECTION_GEOMETRY_QT_DEPTH", str(depth + 1))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert props_backend_from_env() == "hybrid"
        assert SectionOptions().qt_depth == depth
    assert not [k for k in environment_settings() if k.startswith("SECTION_GEOMETRY_")]
