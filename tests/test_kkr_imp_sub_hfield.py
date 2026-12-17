#!/usr/bin/env python
"""kkr_imp_sub_wc's seeding field phase (kkr/jukkr#152): the field runs its full length on KKRimp builds that remove it
after each iteration, and stops after the probe on builds that keep it (no database needed)."""

import io
from types import SimpleNamespace
from aiida_kkr.workflows.kkr_imp_sub import kkr_imp_sub_wc

REMOVED = ' atom           1 spin           1 shifted back by  -2.0000000000000000E-002\n'


def _stub(stdout='', mag_init=True, hfield=(0.1, 30)):
    """Stand-in for a kkr_imp_sub_wc instance whose last KKRimp calculation printed stdout."""
    retrieved = SimpleNamespace(open=lambda name: io.StringIO(stdout))
    stub = SimpleNamespace(
        ctx=SimpleNamespace(
            mag_init=mag_init,
            hfield=list(hfield),
            hfield_done=0,
            hfield_last_chunk=0,
            hfield_removed=None,
            kkrimp_step_success=True,
            warnings=[],
            last_calc=SimpleNamespace(outputs=SimpleNamespace(retrieved=retrieved)),
        ),
        report=lambda message: None,
    )
    for name in ('_hfield_next_chunk', '_hfield_after_calc', '_kkrimp_removed_field'):
        setattr(stub, name, getattr(kkr_imp_sub_wc, name).__get__(stub))
    stub._HFIELD_PROBE_ITERATIONS = kkr_imp_sub_wc._HFIELD_PROBE_ITERATIONS
    return stub


def _run_field_phase(stub):
    """The field iterations of each calculation, as update_kkrimp_params and inspect_kkrimp set them."""
    chunks = []
    for _ in range(5):
        chunk = stub._hfield_next_chunk()
        stub.ctx.hfield_last_chunk = chunk
        chunks.append(chunk)
        stub._hfield_after_calc()
    return chunks


def test_fixed_build_runs_the_whole_field():
    """A build that removes the field: a 5-iteration probe, then the other 25, then no field."""
    stub = _stub(stdout=REMOVED)
    assert _run_field_phase(stub) == [5, 25, 0, 0, 0]
    assert stub.ctx.hfield_done == 30
    assert stub.ctx.hfield_removed is True
    assert not stub.ctx.warnings


def test_old_build_stops_after_the_probe():
    """A build that keeps the field (no 'shifted back by'): only the 5-iteration probe, like the old default."""
    stub = _stub(stdout=' Iteration Number  1\n')
    assert _run_field_phase(stub) == [5, 0, 0, 0, 0]
    assert stub.ctx.hfield_done == 5
    assert stub.ctx.hfield_removed is False
    assert len(stub.ctx.warnings) == 1


def test_short_field_is_one_calculation():
    """A field no longer than the probe runs in one calculation."""
    stub = _stub(stdout=REMOVED, hfield=(0.02, 3))
    assert _run_field_phase(stub) == [3, 0, 0, 0, 0]


def test_no_field_without_mag_init():
    assert _run_field_phase(_stub(stdout=REMOVED, mag_init=False)) == [0, 0, 0, 0, 0]


def test_failed_calculation_is_not_counted():
    """A field calculation that failed does not count its iterations."""
    stub = _stub(stdout=REMOVED)
    stub.ctx.hfield_last_chunk = stub._hfield_next_chunk()
    stub.ctx.kkrimp_step_success = False
    stub._hfield_after_calc()
    assert stub.ctx.hfield_done == 0
    assert stub.ctx.hfield_removed is None


def test_field_calculation_is_on_track():
    """convergence_on_track does not judge a field calculation by its residual."""
    stub = _stub()
    stub.ctx.hfield_last_chunk = 5
    assert kkr_imp_sub_wc.convergence_on_track(stub) is True


def test_default_hfield():
    assert kkr_imp_sub_wc._wf_default['hfield'] == [0.1, 30]


def _cap_stub(cap, steps):
    stub = SimpleNamespace(ctx=SimpleNamespace(max_simple_mixing_steps=cap, simple_mixing_steps=steps))
    stub._simple_mixing_cap_reached = kkr_imp_sub_wc._simple_mixing_cap_reached.__get__(stub)
    return stub


def test_simple_mixing_cap():
    """max_simple_mixing_steps: 100 by default, None switches it off; reached once that many simple-mixing iterations ran"""
    assert kkr_imp_sub_wc._wf_default['max_simple_mixing_steps'] == 100
    assert not _cap_stub(None, 10**6)._simple_mixing_cap_reached()
    assert not _cap_stub(200, 199)._simple_mixing_cap_reached()
    assert _cap_stub(200, 200)._simple_mixing_cap_reached()


def test_simple_mixing_steps_left():
    """A simple-mixing calculation after the field is cut to the iterations the cap leaves (Fe in K ran 200 with cap 100)."""
    for cap, steps, left in ((None, 0, None), (100, 0, 100), (100, 60, 40), (100, 100, 1), (100, 250, 1)):
        stub = _cap_stub(cap, steps)
        stub._simple_mixing_steps_left = kkr_imp_sub_wc._simple_mixing_steps_left.__get__(stub)
        assert stub._simple_mixing_steps_left() == left
