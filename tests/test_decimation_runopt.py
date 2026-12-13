#!/usr/bin/env python
"""A RUNOPT in the decimation workflow's calc_parameters is added to its deci-out / DECIMATE flags, not swapped in."""

from types import SimpleNamespace

import pytest
from masci_tools.io.kkr_params import kkrparams

from aiida_kkr.workflows._decimation import _overwrite_params


def _overwrite(d):
    return SimpleNamespace(get_dict=lambda: d)


@pytest.mark.parametrize('own, skip', [('deci-out', 'DECIMATE'), ('DECIMATE', 'deci-out')])
def test_runopt_is_merged(own, skip):
    params = kkrparams(RUNOPT=[own], RCLUSTZ=1.5)
    _overwrite_params(params, _overwrite({'RUNOPT': ['LMDOS', own, skip], 'RCLUSTZ': 2.0}), skip_runopt=skip)
    assert params.get_value('RUNOPT') == [own, 'LMDOS']
    assert params.get_value('RCLUSTZ') == 2.0


def test_no_overwrite_keeps_params():
    params = kkrparams(RUNOPT=['DECIMATE'])
    _overwrite_params(params, None, skip_runopt='deci-out')
    assert params.get_value('RUNOPT') == ['DECIMATE']


@pytest.mark.parametrize('user', ['LMDOS', ['LMDOS'], ['lmdos   ', 'LMDOS', 'Decimate']])
def test_runopt_string_case_padding_duplicates(user):
    params = kkrparams(RUNOPT=['DECIMATE'])
    _overwrite_params(params, _overwrite({'RUNOPT': user}), skip_runopt='deci-out')
    assert [opt.lower() for opt in params.get_value('RUNOPT')] == ['decimate', 'lmdos']
