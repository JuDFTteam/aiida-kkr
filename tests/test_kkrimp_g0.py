#!/usr/bin/env python
"""Tests for aiida_kkr.tools.kkrimp_g0: the store, the lookup calcfunction, the layout guard and the file writer."""

import io
import struct
from types import SimpleNamespace

import numpy as np
import pytest
from aiida.common.exceptions import InputValidationError
from aiida.orm import ArrayData, Bool, FolderData, Int
from masci_tools.io import kkrimp_g0 as g0

from aiida_kkr.calculations.kkrimp import KkrimpCalculation, _validate_g0
from aiida_kkr.parsers.kkrimp import KkrimpParser
from aiida_kkr.tools import kkrimp_g0

N_MESH, K_NS = 12, 7  # 12 radial points, non-spherical channels from index 7 on


def _orthonormal(rng, rows, cols):
    q, _ = np.linalg.qr(rng.normal(size=(rows, cols)))
    return q[:, :cols]


def _basis():
    """Three sites (impurity and two first-shell sites), two spins, LMAX 2, two radial functions per block."""
    rng = np.random.default_rng(1)
    roles = ['imp', 'sh1', 'sh1']
    blocks = [('imp', 0), ('sh1', 0), ('sh1', 1)]
    angular = {('imp', 0): np.ones((1, 1)), ('sh1', 0): np.full((2, 1), 2**-0.5), ('sh1', 1): _orthonormal(rng, 6, 2)}
    radial = {
        (role, c, l): _orthonormal(rng, N_MESH if l == 0 else N_MESH - K_NS, 2) for c in (0, 1) for role, l in blocks
    }
    return g0.G0Basis(
        roles=roles,
        weights=[rng.uniform(0.5, 2.0, N_MESH) for _ in roles],
        k_ns=[K_NS] * 3,
        r_max=[2.0, 2.5, 2.5],
        radial=radial,
        angular=angular,
        blocks=blocks,
        nspin=2,
        lmax=2
    )


def _response(n, shift):
    """A symmetric positive definite matrix, or with ``shift`` < 0 one with negative eigenvalues."""
    rng = np.random.default_rng(n + int(10 * abs(shift)))
    a = rng.normal(size=(n, n))
    return a @ a.T / n + shift * np.eye(n)


def _potential(irws, irns, n_blocks):
    block = [
        '  Cu  POTENTIAL             exc: Vosko,Wilk,Nusair', '  0.0  1.0  6.8', '  29.0', '  2.6  0.7  0.0',
        f'  {irws}', '  0.025  1.0e-4', '  2  1', '  0  -1.0', '  1  -0.5', f'  {irws}  {irns}  25  1', '  1.0  2.0'
    ]
    return [line + '\n' for line in block * n_blocks]


def _atominfo(lmax):
    head = [
        '# serial: test\n', '#NATOM   NTOTATOM\n', f'  {len(lmax)}  {len(lmax)}\n', '#positions|Z|virt|remove|LMAX\n'
    ]
    return head + [f'  0.0  0.0  0.0  29.00  0  0  {l}\n' for l in lmax]


@pytest.fixture(name='store')
def fixture_store(aiida_profile):
    """A copper basis and four measured responses: Cr, Mn (magnetic), Co (not magnetic), Zn (out of range of Fe)."""
    basis = kkrimp_g0.store_basis(_basis(), 'Cu', 'sha-basis')
    n = _basis().n_columns((g0.CHARGE,))
    for z, magnetic in ((24, True), (25, True), (27, False), (30, False)):
        kkrimp_g0.store_response(
            _response(2 * n if magnetic else n, 1.0), z=z, magnetic=magnetic, basis=basis, source_checksum=f'sha-{z}'
        )
    return basis


def test_store_is_get_or_create(store):
    assert kkrimp_g0.store_basis(_basis(), 'Cu', 'sha-basis').pk == store.pk
    assert kkrimp_g0.select_basis('Cu').pk == store.pk
    assert kkrimp_g0.select_basis('Ag') is None
    again = kkrimp_g0.store_response(np.eye(2), z=24, magnetic=True, basis=store, source_checksum='sha-24')
    assert again.base.attributes.get('z') == 24  # the stored node, not the new matrix
    with pytest.raises(ValueError, match='needs'):
        kkrimp_g0.store_response(np.eye(3), z=26, magnetic=False, basis=store, source_checksum='sha-26')


def test_select_lookup_responses(store):
    assert sorted(kkrimp_g0.select_lookup_responses('Cu', 26)) == ['z24', 'z25', 'z27']
    assert sorted(kkrimp_g0.select_lookup_responses('Cu', 25)) == ['z24', 'z27']  # Z itself is never a neighbour
    assert not kkrimp_g0.select_lookup_responses('Ag', 26)


def test_lookup_calcfunction(store):
    responses = kkrimp_g0.select_lookup_responses('Cu', 26)
    result = kkrimp_g0.lookup_g0_response(Int(26), Bool(True), store, **responses)
    info = result['info'].get_dict()
    assert info['used'] and info['neighbours'] == [[25, 0.5], [27, 0.5]] and info['min_real_eigenvalue'] > 0
    n = _basis().n_columns((g0.CHARGE,))
    # magnetisation and cross blocks from Mn, the only magnetic neighbour; the charge block from both
    assert result['response'].get_array('response').shape == (2 * n, 2 * n)
    assert result['response'].base.attributes.get('channels') == [0, 1]
    assert result['response'].base.links.get_incoming().first().node.pk == result['info'].creator.pk


def test_lookup_calcfunction_flags(store):
    result = kkrimp_g0.lookup_g0_response(Int(60), Bool(False), store)
    assert 'response' not in result and not result['info']['used'] and 'no measured species' in result['info']['reason']
    n = _basis().n_columns((g0.CHARGE,))
    bad = kkrimp_g0.store_response(_response(n, -5.0), z=29, magnetic=False, basis=store, source_checksum='sha-29')
    result = kkrimp_g0.lookup_g0_response(Int(28), Bool(False), store, z29=bad)
    assert 'response' not in result and 'eigenvalue' in result['info']['reason']


def test_layout_problems():
    basis = _basis()
    pot = _potential(N_MESH, N_MESH - K_NS, 6)
    assert not kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 2, 2]), nspin=2, ins=1)
    assert any('NSPIN' in p for p in kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 2, 2]), nspin=1, ins=1))
    assert any('LMAX differs' in p for p in kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 3, 2]), 2, 1))
    assert any('sites' in p for p in kkrimp_g0.layout_problems(basis, pot[:22], _atominfo([2, 2]), 2, 1))
    pot_ns = _potential(N_MESH, N_MESH - K_NS + 1, 6)
    assert any('non-spherical' in p for p in kkrimp_g0.layout_problems(basis, pot_ns, _atominfo([2, 2, 2]), 2, 1))


def test_write_g0file(tmp_path, aiida_profile):
    basis = _basis()
    n = basis.n_columns((g0.CHARGE,))
    node = kkrimp_g0.ArrayData()
    node.set_array('response', _response(n, 1.0))
    node.base.attributes.set('channels', [0])
    path = tmp_path / kkrimp_g0.G0_FILENAME
    with open(path, 'wb') as handle:
        kkrimp_g0.write_g0file(handle, basis, node, 0.01, None)
    d, e = g0.read_g0file(path)
    d_ref, e_ref = g0.g0_vectors(basis, _response(n, 1.0), 0.01, kkrimp_g0.FCM_DEFAULT, channels=[0])
    assert d.shape == (n, basis.imap)
    np.testing.assert_array_equal(d, d_ref)
    np.testing.assert_array_equal(e, e_ref)


def test_validate_g0():
    assert _validate_g0({}, None) is None
    assert _validate_g0({'basis': 1, 'response': 2}, None) is None
    assert 'both' in _validate_g0({'basis': 1}, None)


def test_lookup_refuses_another_basis(aiida_profile):
    """a response measured on another basis of the same host is refused (the function body, no daemon needed)"""
    # a host name of its own, so that select_basis('Cu') stays unique for the other tests
    basis, other = (kkrimp_g0.store_basis(_basis(), 'Cu-two-bases', f'sha-basis-{i}') for i in (1, 2))
    n = _basis().n_columns((g0.CHARGE,))
    resp = kkrimp_g0.store_response(_response(n, 1.0), z=28, magnetic=False, basis=other, source_checksum='sha-28-two')
    assert kkrimp_g0.responses_on_other_basis(basis, {'z28': resp}) == ['z28']
    assert not kkrimp_g0.responses_on_other_basis(other, {'z28': resp})
    assert kkrimp_g0.responses_on_other_basis(basis, {'z1': ArrayData()}) == ['z1']  # no basis_uuid
    with pytest.raises(ValueError, match='another basis'):
        kkrimp_g0.lookup_g0_response.__wrapped__(Int(29), Bool(False), basis, z28=resp)


def test_lookup_flags_nonfinite_response(store):
    n = _basis().n_columns((g0.CHARGE,))
    nan = kkrimp_g0.store_response(
        np.full((n, n), np.nan), z=29, magnetic=False, basis=store, source_checksum='sha-29-nan'
    )
    result = kkrimp_g0.lookup_g0_response.__wrapped__(Int(28), Bool(False), store, z29=nan)
    info = result['info'].get_dict()
    assert 'response' not in result and not info['used'] and 'non-finite' in info['reason']
    assert 'min_real_eigenvalue' not in info


def test_layout_problems_defaults_nspin_ins():
    """NSPIN and INS missing from the parameters take KKRimp's defaults, 2 and 1"""
    basis = _basis()
    pot = _potential(N_MESH, N_MESH - K_NS, 6)
    assert not kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 2, 2]), nspin=None, ins=None)
    assert kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 2, 2]), None,
                                     0) == kkrimp_g0.layout_problems(basis, pot, _atominfo([2, 2, 2]), 2, 0)


def test_write_g0file_needs_mixfac():
    from masci_tools.io.kkr_params import kkrparams
    with pytest.raises(InputValidationError, match='MIXFAC'):
        KkrimpCalculation._write_g0file(None, None, kkrparams(params_type='kkrimp'))


@pytest.mark.parametrize('error', [struct.error('unpack requires a buffer'), EOFError('truncated')])
def test_parse_g0proj_unreadable_is_a_warning(aiida_profile, monkeypatch, error):

    def _raise(handle):
        raise error

    monkeypatch.setattr(g0, 'read_g0proj', _raise)
    folder = FolderData()
    folder.base.repository.put_object_from_filelike(io.BytesIO(b'\x01\x00'), kkrimp_g0.G0PROJ_FILENAME)
    fake = SimpleNamespace(out=lambda *args: pytest.fail('no output for an unreadable file'))
    out_dict = {}
    KkrimpParser._parse_g0proj(fake, folder, [kkrimp_g0.G0PROJ_FILENAME], out_dict)
    assert 'not readable' in out_dict['parser_warnings'][0]
