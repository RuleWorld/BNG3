"""Observable-column identity contracts for parity comparators."""

from __future__ import annotations

import numpy as np
import pytest

from tests.validation.compare import (
    COLUMNS_EXACT,
    COLUMNS_INTERSECT,
    TIMES_EXACT,
    TIMES_INTERSECT,
    check_sbml,
    compare_stochastic,
    compare_trajectories,
)

TIME = np.array([0.0, 1.0, 2.0])
REFERENCE = np.column_stack([TIME, [10.0, 12.0, 14.0], [0.0, 1.0, 2.0]])
REFERENCE_COLUMNS = ["time", "Ototal", "RD_Ba"]


def test_exact_rejects_a_missing_required_observable():
    test = REFERENCE[:, :2]

    diff = compare_trajectories(
        REFERENCE,
        REFERENCE_COLUMNS,
        test,
        ["time", "Ototal"],
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_EXACT,
    )

    assert not diff.ok
    assert "RD_Ba" in diff.note


def test_exact_rejects_a_phantom_observable():
    test = np.column_stack([REFERENCE, [5.0, 5.0, 5.0]])

    diff = compare_trajectories(
        REFERENCE,
        REFERENCE_COLUMNS,
        test,
        [*REFERENCE_COLUMNS, "Ophantom"],
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_EXACT,
    )

    assert not diff.ok
    assert "Ophantom" in diff.note


def test_exact_aligns_reordered_observables_by_name():
    reordered = REFERENCE[:, [0, 2, 1]]

    diff = compare_trajectories(
        REFERENCE,
        REFERENCE_COLUMNS,
        reordered,
        ["time", "RD_Ba", "Ototal"],
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_EXACT,
    )

    assert diff.ok
    assert diff.max_rel_err == 0.0


@pytest.mark.parametrize(
    ("data", "columns", "other_data", "other_columns"),
    [
        (
            np.column_stack([TIME, [10.0, 12.0, 14.0], [11.0, 13.0, 15.0]]),
            ["time", "Ototal", "Ototal"],
            REFERENCE,
            REFERENCE_COLUMNS,
        ),
        (
            REFERENCE,
            REFERENCE_COLUMNS,
            np.column_stack([TIME, [10.0, 12.0, 14.0], [11.0, 13.0, 15.0]]),
            ["time", "Ototal", "Ototal"],
        ),
    ],
)
def test_exact_rejects_duplicate_observable_columns(
    data, columns, other_data, other_columns
):
    diff = compare_trajectories(
        data,
        columns,
        other_data,
        other_columns,
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_EXACT,
    )

    assert not diff.ok
    assert "duplicate" in diff.note.lower()


def test_numeric_trajectory_comparison_can_explicitly_intersect_columns():
    diff = compare_trajectories(
        REFERENCE,
        REFERENCE_COLUMNS,
        REFERENCE[:, :2],
        ["time", "Ototal"],
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_INTERSECT,
    )

    assert diff.ok
    assert diff.max_rel_err == 0.0


def test_default_column_policy_intersects_when_an_observable_is_missing():
    """Omitting ``columns`` retains the comparator's numeric-intersection default."""
    diff = compare_trajectories(
        REFERENCE,
        REFERENCE_COLUMNS,
        REFERENCE[:, :2],
        ["time", "Ototal"],
        rtol=0.0,
        atol=0.0,
    )

    assert diff.ok
    assert diff.max_rel_err == 0.0


def test_exact_rejects_two_time_only_trajectories_as_unshared():
    time_only = TIME[:, np.newaxis]

    diff = compare_trajectories(
        time_only,
        ["time"],
        time_only,
        ["time"],
        rtol=0.0,
        atol=0.0,
        columns=COLUMNS_EXACT,
    )

    assert not diff.ok
    assert diff.note == "no shared observable columns"


def test_stochastic_comparison_rejects_missing_or_phantom_observables():
    missing = (REFERENCE[:, :2], ["time", "Ototal"])
    phantom = (
        np.column_stack([REFERENCE, [5.0, 5.0, 5.0]]),
        [*REFERENCE_COLUMNS, "Ophantom"],
    )
    reference_runs = [(REFERENCE, REFERENCE_COLUMNS)] * 2

    missing_diff = compare_stochastic(
        reference_runs, [missing, missing], columns=COLUMNS_EXACT
    )
    phantom_diff = compare_stochastic(
        reference_runs, [phantom, phantom], columns=COLUMNS_EXACT
    )

    assert not missing_diff.ok
    assert "RD_Ba" in missing_diff.note
    assert not phantom_diff.ok
    assert "Ophantom" in phantom_diff.note


def test_stochastic_comparison_aligns_reordered_columns_by_name():
    reordered = (REFERENCE[:, [0, 2, 1]], ["time", "RD_Ba", "Ototal"])

    diff = compare_stochastic(
        [(REFERENCE, REFERENCE_COLUMNS)] * 2,
        [reordered, reordered],
        columns=COLUMNS_EXACT,
    )

    assert diff.ok
    assert diff.n_violations == 0


def test_stochastic_comparison_rejects_duplicate_columns():
    duplicate = (
        np.column_stack([TIME, [10.0, 12.0, 14.0], [11.0, 13.0, 15.0]]),
        ["time", "Ototal", "Ototal"],
    )

    diff = compare_stochastic(
        [(REFERENCE, REFERENCE_COLUMNS)] * 2,
        [duplicate, duplicate],
        columns=COLUMNS_EXACT,
    )

    assert not diff.ok
    assert "duplicate" in diff.note.lower()


def test_unknown_column_policy_fails_closed():
    with pytest.raises(ValueError, match="unknown column mode"):
        compare_trajectories(
            REFERENCE,
            REFERENCE_COLUMNS,
            REFERENCE,
            REFERENCE_COLUMNS,
            columns="intersection-ish",
        )

    with pytest.raises(ValueError, match="unknown column mode"):
        compare_stochastic(
            [(REFERENCE, REFERENCE_COLUMNS)] * 2,
            [(REFERENCE, REFERENCE_COLUMNS)] * 2,
            columns="intersection-ish",
        )


def test_distinct_capitalized_time_observable_is_checked_and_reorderable():
    """A valid BNGL observable named ``Time`` must not be discarded as the clock."""
    cols = ["time", "Time", "B"]
    first = np.array([[0.0, 4.0, 0.0], [1.0, 4.0, 1.0], [2.0, 4.0, 2.0]])
    mutated = first.copy()
    mutated[:, 1] = 400.0

    for mode in (COLUMNS_INTERSECT, COLUMNS_EXACT):
        traj_diff = compare_trajectories(
            first, cols, mutated, cols, columns=mode, times=TIMES_EXACT
        )
        assert not traj_diff.ok
        assert traj_diff.max_rel_col == "Time"

        ens_diff = compare_stochastic(
            [(first, cols)] * 2,
            [(mutated, cols)] * 2,
            columns=mode,
            times=TIMES_EXACT,
        )
        assert not ens_diff.ok
        assert ens_diff.worst_col == "Time"
        assert ens_diff.n_points_checked == 6

    # Unchanged controls with reordered columns (including moving the clock) pass.
    for order in ([0, 2, 1], [2, 1, 0]):
        reordered_data = first[:, order]
        reordered_cols = [cols[i] for i in order]
        assert compare_trajectories(
            first,
            cols,
            reordered_data,
            reordered_cols,
            columns=COLUMNS_EXACT,
            times=TIMES_EXACT,
        ).ok
        assert compare_stochastic(
            [(first, cols)] * 2,
            [(reordered_data, reordered_cols)] * 2,
            columns=COLUMNS_EXACT,
            times=TIMES_EXACT,
        ).ok


@pytest.mark.parametrize(
    ("times_base", "offset", "expected_ok"),
    [
        ([1000.0, 2000.0], -1e-7, True),
        ([1000.0, 2000.0], +1e-7, True),
        ([1000.0, 2000.0], -5e-6, False),
        ([1000.0, 2000.0], +5e-6, False),
        ([0.0, 1.0], -5e-10, True),
        ([0.0, 1.0], +5e-10, True),
        ([0.0, 1.0], -5e-9, False),
        ([0.0, 1.0], +5e-9, False),
    ],
)
def test_time_alignment_is_symmetric_inside_and_outside_tolerance(
    times_base, offset, expected_ok
):
    cols = ["time", "B"]
    first = np.column_stack([times_base, [2.0, 3.0]])
    second = first.copy()
    second[:, 0] += offset

    traj_diff = compare_trajectories(
        first, cols, second, cols, columns=COLUMNS_EXACT, times=TIMES_EXACT
    )
    ens_diff = compare_stochastic(
        [(first, cols)] * 2,
        [(second, cols)] * 2,
        columns=COLUMNS_EXACT,
        times=TIMES_EXACT,
    )
    assert traj_diff.ok is expected_ok
    assert ens_diff.ok is expected_ok


def test_exact_times_rejects_truncated_prefix_while_intersect_reports_partial_coverage():
    cols = ["time", "B"]
    ref = np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]])
    truncated = ref[:2].copy()

    traj_exact = compare_trajectories(
        ref, cols, truncated, cols, columns=COLUMNS_EXACT, times=TIMES_EXACT
    )
    assert not traj_exact.ok
    assert "time grids differ" in traj_exact.note
    assert traj_exact.n_shared_times == 2
    assert traj_exact.n_ref_times == 3
    assert traj_exact.n_test_times == 2

    ens_exact = compare_stochastic(
        [(ref, cols)] * 2,
        [(truncated, cols)] * 2,
        columns=COLUMNS_EXACT,
        times=TIMES_EXACT,
    )
    assert not ens_exact.ok
    assert "time grids differ" in ens_exact.note
    assert ens_exact.n_shared_times == 2

    traj_partial = compare_trajectories(
        ref, cols, truncated, cols, columns=COLUMNS_EXACT, times=TIMES_INTERSECT
    )
    assert traj_partial.ok
    assert "partial time grid: 2/3 ref, 2/2 test" in traj_partial.note
    assert traj_partial.n_shared_times == 2

    ens_partial = compare_stochastic(
        [(ref, cols)] * 2,
        [(truncated, cols)] * 2,
        columns=COLUMNS_EXACT,
        times=TIMES_INTERSECT,
    )
    assert ens_partial.ok
    assert "partial time grid: 2/3 ref, 2/2 test" in ens_partial.note
    assert ens_partial.n_shared_times == 2


def test_unknown_time_policy_fails_closed():
    with pytest.raises(ValueError, match="unknown time mode"):
        compare_trajectories(
            REFERENCE,
            REFERENCE_COLUMNS,
            REFERENCE,
            REFERENCE_COLUMNS,
            times="prefix",
        )

    with pytest.raises(ValueError, match="unknown time mode"):
        compare_stochastic(
            [(REFERENCE, REFERENCE_COLUMNS)] * 2,
            [(REFERENCE, REFERENCE_COLUMNS)] * 2,
            times="prefix",
        )


def test_check_sbml_runs_consistency_and_distinguishes_unavailable_validator(
    tmp_path, monkeypatch
):
    libsbml = pytest.importorskip("libsbml")

    valid_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="valid_control">
    <listOfCompartments>
      <compartment id="v" spatialDimensions="3" size="3" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="X" compartment="v" initialAmount="6"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="Y" compartment="v" initialAmount="0"
               hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r" reversible="false">
        <listOfReactants>
          <speciesReference species="X" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="Y" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k</ci><ci>X</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
    valid_path = tmp_path / "valid.xml"
    valid_path.write_text(valid_xml, encoding="utf-8")

    ok, msg = check_sbml(valid_path)
    assert ok is True, msg

    # Mutate X's compartment reference to a nonexistent compartment (error 20601).
    doc = libsbml.readSBML(str(valid_path))
    doc.getModel().getSpecies("X").setCompartment("absent")
    invalid_path = tmp_path / "invalid.xml"
    libsbml.writeSBMLToFile(doc, str(invalid_path))

    bad_ok, bad_msg = check_sbml(invalid_path)
    assert bad_ok is False
    assert "20601" in bad_msg, bad_msg

    # When libsbml is absent, do not report True for semantic SBML validation.
    import builtins

    real_import = builtins.__import__

    def _block_libsbml(name, *args, **kwargs):
        if name == "libsbml":
            raise ImportError("simulated missing libsbml")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_libsbml)
    unavail_ok, unavail_msg = check_sbml(valid_path)
    assert unavail_ok is None
    assert "unavailable" in unavail_msg.lower()

    broken_path = tmp_path / "broken.xml"
    broken_path.write_text("<sbml><unclosed>", encoding="utf-8")
    broken_ok, _ = check_sbml(broken_path)
    assert broken_ok is False
