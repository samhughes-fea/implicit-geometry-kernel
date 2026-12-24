"""Shared pytest hooks."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

# Tests that take 4 s or more on a laptop (``pytest --durations=60``). Pull requests
# run the full suite on one Python version and ``-m "not slow"`` on the others;
# pushes to main run everything everywhere. Update the list when timings move.
SLOW = {
    "tests/canonical/test_span_position.py::test_on_a_straight_axis_e1_is_the_projected_tangent",
    "tests/canonical/test_span_position.py::test_on_a_bent_axis_e1_is_the_projected_tangent",
    "tests/test_quadratic_fold_warning.py::test_a_pinched_flatback_warns_with_the_margin_and_strict_refuses",
    "tests/test_quadratic_fold_warning.py::test_the_medial_trailing_edge_meshes_curved_without_a_warning",
    "tests/test_gmsh_partitions.py::test_gmsh_meshes_the_same_partitions",
    "tests/test_gmsh_partitions.py::test_gmsh_per_bay_keeps_the_native_stations",
    "tests/test_quadratic_shell_mesh.py::test_curved_skin_area_converges_faster_than_linear",
    "tests/section/test_section_tolerance.py::test_first_order_covariance_meets_monte_carlo_on_common_samples",
    "tests/mesh/test_node_tolerance.py::test_first_order_model_matches_monte_carlo_on_the_same_draws",
    "tests/mesh/test_shell_sizing_contract.py::test_the_sizing_contract_fails_only_where_recorded",
    "tests/mesh/test_shell_line_identity.py::test_boundaries_micrometres_from_a_web_foot_share_its_nodes",
    "tests/mesh/test_shell_event_rows.py::test_every_event_of_the_four_web_layout_is_a_row",
    "tests/mesh/test_shell_event_rows.py::test_a_web_end_beside_a_rib_shares_the_ribs_row_and_the_web_reaches_it",
    "tests/section/test_plot_section_with_quadtree.py::test_plot_section_with_quadtree_two_axes_and_rectangles",
    "tests/test_mapped_strip_quads.py::test_parametric_blade_quads_match_python_loops",
    "tests/test_mesh_health.py::test_write_mesh_tables_emits_failures_and_health_counts",
    "tests/test_mesh_invariants.py::test_fuzz_generic_blades_pass_the_gate",
    "tests/test_reference_transition.py::test_iea10_cap_loft_key_stable_along_span",
    "tests/test_reference_transition.py::test_iea10_loft_keepset_matches_intercept",
    "tests/test_reference_transition.py::test_iea22_te_corners_do_not_chatter",
    "tests/test_reference_transition.py::test_windio_span_metrics",
    "tests/test_shell_mesh.py::test_a_dropped_web_ends_on_its_station_and_the_tip_uses_the_webs_that_remain",
    "tests/test_shell_mesh.py::test_elements_are_quads_and_triangles",
    "tests/test_shell_mesh.py::test_elements_carry_their_partition_data",
    "tests/test_shell_mesh.py::test_leading_edge_and_span_refinement",
    "tests/test_shell_mesh.py::test_nrel_te_cap_seam_shares_endpoints_on_probe_stations",
    "tests/test_shell_mesh.py::test_sized_quads_have_no_slivers",
    "tests/test_shell_mesh.py::test_the_default_edge_is_five_percent_of_chord_and_every_face_uses_the_sheet",
    "tests/test_shell_mesh.py::test_vtk_keeps_triangles",
    "tests/test_shell_topology.py::test_09_le_loft_tracks_web_indices",
    "tests/test_shell_topology.py::test_09_pa_4d_pressure_skin_covers_web_events",
    "tests/test_shell_topology.py::test_09_pa_4d_web3_onset_and_drop_are_skin_ruled",
    "tests/test_shell_topology.py::test_09_pa_loft_keeps_surviving_web_index",
    "tests/test_shell_topology.py::test_09_te_chatter_and_tip_span",
    "tests/test_shell_topology.py::test_09_te_wrap_held_without_flicker",
    "tests/test_shell_topology.py::test_catalogue_2df_te_trace_is_smooth",
    "tests/test_trailing_edge_mesh.py::test_medial_blades_pass_the_gate",
    "tests/test_trailing_edge_mesh.py::test_fuzz_medial_regimes_pass_the_gate",
    "tests/test_trailing_edge_mesh.py::test_shell_mesh_takes_medial_blades_to_the_partition_mesher",
    "tests/reproducibility/test_numba_cache.py::test_cached_and_fresh_compiles_give_identical_numbers",
    "tests/test_parallel_cuts.py::test_workers_give_the_same_mesh",
}


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--shard", default=None, metavar="K/N",
        help="run only the K-th of N shards of the collected tests (1 <= K <= N); "
             "CI splits the coverage run over parallel jobs with it",
    )


def _shard(value: str) -> tuple[int, int]:
    try:
        k, n = (int(part) for part in value.split("/"))
    except ValueError:
        raise pytest.UsageError(f"--shard takes K/N, e.g. 1/2, not {value!r}") from None
    if not 1 <= k <= n:
        raise pytest.UsageError(f"--shard {value}: K must lie between 1 and N")
    return k, n


SHARD_WEIGHTS = Path(__file__).with_name("shard_weights.json")
"""Seconds per test file (``scripts/shard_weights.py``); they only balance the shards."""


def _shard_files(paths: set[str], n: int) -> list[set[str]]:
    # Whole files, so a module's fixtures are built in one shard only; longest first,
    # each to the shard with the least time so far. Every worker and job agrees,
    # since the result depends on the file names and the committed weights alone.
    weights = json.loads(SHARD_WEIGHTS.read_text(encoding="utf-8"))
    loads, shards = [0.0] * n, [set() for _ in range(n)]
    for path in sorted(paths, key=lambda p: (-float(weights.get(p, 1.0)), p)):
        i = loads.index(min(loads))
        loads[i] += float(weights.get(path, 1.0))
        shards[i].add(path)
    return shards


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    value = config.getoption("--shard")
    if value:
        k, n = _shard(value)
        mine = _shard_files({item.nodeid.split("::")[0] for item in items}, n)[k - 1]
        keep = [item for item in items if item.nodeid.split("::")[0] in mine]
        dropped = [item for item in items if item.nodeid.split("::")[0] not in mine]
        if dropped:
            config.hook.pytest_deselected(items=dropped)
        items[:] = keep
    # Tests that need the private blade data carry a skipif whose
    # reason names it. Mark them ``private_data`` so ``pytest -m private_data`` selects them.
    for item in items:
        if item.nodeid.split("[")[0] in SLOW:
            item.add_marker(pytest.mark.slow)
        for mark in item.iter_markers("skipif"):
            if "private blade data" in str(mark.kwargs.get("reason", "")):
                item.add_marker(pytest.mark.private_data)
                break
