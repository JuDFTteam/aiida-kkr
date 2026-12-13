#!/usr/bin/env python
"""kkr_imp_wc takes ALATBASIS from the host GF write-out when this daemon's Ang->Bohr constant differs.

KKRimp stops if a potential's ALAT differs from the GF write-out's by more than 1e-11. masci-tools
picks ANG_BOHR_KKR per process (MASCI_TOOLS_USE_OLD_CONSTANTS: old / interim / new, about 4e-10
apart), so an auxiliary Voronoi run that recomputes alat from the structure under another constant
than the stored GF write-out produced an impurity potential KKRimp refused.
"""

import re
from types import SimpleNamespace

import pytest

from aiida_kkr.workflows.kkr_imp import get_alat_override

CONST = {'old': 1.8897261254578281, 'interim': 1.8897261249935897, 'new': 1.8897261246257702}
ALAT_GF_OLD = 4.82381975000676  # ALATBASIS of a GF write-out run under the 'old' constant (fcc Cu)


@pytest.fixture
def cu_fcc(aiida_profile):
    from aiida.orm import StructureData
    structure = StructureData(cell=[[1.805, 1.805, 0.0], [1.805, 0.0, 1.805], [0.0, 1.805, 1.805]])
    structure.append_atom(position=[0, 0, 0], symbols='Cu')
    return structure


def _use_constant(monkeypatch, name):
    import masci_tools.util.constants
    monkeypatch.setattr(masci_tools.util.constants, 'ANG_BOHR_KKR', CONST[name])


def _gf_calc(inputcard):
    """stand-in for a KkrCalculation node; inputcard=None means the file is not in the repository"""

    def get_object_content(name):
        if inputcard is None:
            raise FileNotFoundError(name)
        return inputcard

    return SimpleNamespace(base=SimpleNamespace(repository=SimpleNamespace(get_object_content=get_object_content)))


def _card_values(path):
    txt = path.read_text()
    values = {key: re.search(rf'^{key}=\s*(\S+)', txt, re.MULTILINE).group(1) for key in ('ALATBASIS', 'RMAX', 'GMAX')}
    values['BRAVAIS'] = txt.split('BRAVAIS\n')[1].split('\n')[0].split()
    return values


@pytest.mark.parametrize('constant', ['interim', 'new'])
def test_get_alat_override_when_constants_differ(monkeypatch, cu_fcc, constant):
    _use_constant(monkeypatch, constant)
    assert get_alat_override(_gf_calc(f'ALATBASIS=      {ALAT_GF_OLD}\n'), cu_fcc) == ALAT_GF_OLD


def test_get_alat_override_none_when_constants_agree(monkeypatch, cu_fcc):
    """the write-out's 12-decimal rounding alone must not trigger an override (keeps inputs and caching unchanged)"""
    _use_constant(monkeypatch, 'old')
    assert get_alat_override(_gf_calc('ALATBASIS=        4.823819750007\n'), cu_fcc) is None


def test_get_alat_override_none_without_inputcard(cu_fcc):
    assert get_alat_override(_gf_calc(None), cu_fcc) is None


@pytest.mark.parametrize('constant', ['old', 'interim', 'new'])
def test_alat_override_writes_alatbasis_only(monkeypatch, cu_fcc, tmp_path, constant):
    """ALATBASIS takes the override; BRAVAIS, RMAX and GMAX are the same as without it under any constant"""
    from aiida.orm import Dict
    from aiida_kkr.tools.common_workfunctions import generate_inputcard_from_structure

    _use_constant(monkeypatch, constant)
    params = {'LMAX': 2, 'NSPIN': 1, 'RMAX': 7.0, 'GMAX': 65.0, 'RCLUSTZ': 2.3}
    generate_inputcard_from_structure(Dict(params), cu_fcc, str(tmp_path / 'plain'), isvoronoi=True)
    generate_inputcard_from_structure(
        Dict({
            **params, 'alat_override': ALAT_GF_OLD
        }), cu_fcc, str(tmp_path / 'override'), isvoronoi=True
    )
    plain, override = _card_values(tmp_path / 'plain'), _card_values(tmp_path / 'override')

    assert override['ALATBASIS'] == '4.823819750007'
    assert {
        k: v for k, v in override.items() if k != 'ALATBASIS'
    } == {
        k: v for k, v in plain.items() if k != 'ALATBASIS'
    }
    assert override['BRAVAIS'] == ['0.707106781187', '0.707106781187', '0.000000000000']


def test_update_params_keeps_alat_override(aiida_profile):
    """kkr_startpot_wc rebuilds its parameters with update_params, which drops keys kkrparams does not know"""
    from aiida.orm import Dict
    from aiida_kkr.tools.common_workfunctions import update_params

    node = update_params(Dict({'LMAX': 2, 'alat_override': ALAT_GF_OLD}), RMAX=8.0)
    assert node['alat_override'] == ALAT_GF_OLD
    assert update_params(Dict({'LMAX': 2}), alat_override=ALAT_GF_OLD)['alat_override'] == ALAT_GF_OLD
    assert 'alat_override' not in update_params(Dict({'LMAX': 2}), RMAX=8.0).get_dict()


def _flex_self(host_inputcard, extra_params=None, has_parent=True):
    """stand-in for a kkr_flex_wc instance whose remote_data comes from a host KkrCalculation"""
    from aiida.common import AttributeDict
    from aiida.orm import Dict

    host = _gf_calc(host_inputcard)
    host.pk = 1
    first = SimpleNamespace(node=host) if has_parent else None
    remote = SimpleNamespace(
        base=SimpleNamespace(links=SimpleNamespace(get_incoming=lambda **_: SimpleNamespace(first=lambda: first)))
    )
    return SimpleNamespace(
        inputs=AttributeDict({'remote_data': remote}),
        ctx=AttributeDict({
            'input_params_KKR':
            Dict({
                'LMAX': 2,
                'NSPIN': 1,
                'RMAX': 7.0,
                'GMAX': 65.0,
                'RCLUSTZ': 2.3,
                **(extra_params or {})
            })
        }),
        report=print,
        exit_codes=SimpleNamespace(),
    )


@pytest.mark.parametrize('constant, expected', [('old', None), ('interim', ALAT_GF_OLD), ('new', ALAT_GF_OLD)])
def test_flex_takes_alat_of_host(monkeypatch, cu_fcc, constant, expected):
    """a fresh GF write-out keeps the host run's ALATBASIS, which the host potentials carry, under any constant"""
    from aiida_kkr.workflows import gf_writeout

    _use_constant(monkeypatch, constant)
    monkeypatch.setattr(gf_writeout, 'find_parent_structure', lambda _: cu_fcc)
    fake_self = _flex_self(f'ALATBASIS=      {ALAT_GF_OLD}\n')
    gf_writeout.kkr_flex_wc.set_params_flex(fake_self)
    alat_override = fake_self.ctx.flex_kkrparams.get_dict().get('alat_override')
    # update_params stores the value rounded to 13 digits, far inside KKRimp's tolerance of 1e-11
    assert alat_override == (None if expected is None else pytest.approx(expected, abs=1e-12))


def _flex_alat_override(fake_self):
    from aiida_kkr.workflows import gf_writeout
    gf_writeout.kkr_flex_wc.set_params_flex(fake_self)
    return fake_self.ctx.flex_kkrparams.get_dict().get('alat_override')


def test_flex_no_override_with_use_input_alat(monkeypatch, cu_fcc):
    from aiida_kkr.workflows import gf_writeout

    _use_constant(monkeypatch, 'new')
    monkeypatch.setattr(gf_writeout, 'find_parent_structure', lambda _: cu_fcc)
    fake_self = _flex_self(f'ALATBASIS=      {ALAT_GF_OLD}\n', extra_params={'use_input_alat': True})
    assert _flex_alat_override(fake_self) is None


def test_flex_no_override_for_other_lattice_constant(monkeypatch, cu_fcc):
    """a host ALATBASIS beyond constant round-off (relative 1e-9) is a different lattice, not overwritten"""
    from aiida_kkr.workflows import gf_writeout

    _use_constant(monkeypatch, 'new')
    monkeypatch.setattr(gf_writeout, 'find_parent_structure', lambda _: cu_fcc)
    assert _flex_alat_override(_flex_self(f'ALATBASIS=      {ALAT_GF_OLD * 1.01}\n')) is None


def test_flex_no_override_without_parent_calc(monkeypatch, cu_fcc):
    from aiida_kkr.workflows import gf_writeout

    _use_constant(monkeypatch, 'new')
    monkeypatch.setattr(gf_writeout, 'find_parent_structure', lambda _: cu_fcc)
    assert _flex_alat_override(_flex_self(f'ALATBASIS=      {ALAT_GF_OLD}\n', has_parent=False)) is None


def test_flex_no_override_when_structure_not_found(monkeypatch, aiida_profile):
    from aiida_kkr.workflows import gf_writeout

    def no_structure(_):
        raise ValueError('structure not found')

    _use_constant(monkeypatch, 'new')
    monkeypatch.setattr(gf_writeout, 'find_parent_structure', no_structure)
    reports = []
    fake_self = _flex_self(f'ALATBASIS=      {ALAT_GF_OLD}\n')
    fake_self.report = reports.append
    assert _flex_alat_override(fake_self) is None
    assert any('host structure not found' in line for line in reports)
