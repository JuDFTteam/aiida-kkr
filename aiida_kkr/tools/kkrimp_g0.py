# -*- coding: utf-8 -*-
r"""
KKRimp's starting inverse Jacobian (``G0FILE``) in AiiDA.

KKRimp can start its mixer from a low-rank inverse Jacobian read from the file named by ``G0FILE``
(:mod:`masci_tools.io.kkrimp_g0` holds the format and the operator's construction). Here live the AiiDA pieces around it:

- the store: one compact basis per host (:func:`store_basis`) and one measured response matrix per impurity
  (:func:`store_response`), as ``ArrayData`` nodes in the groups ``kkrimp_g0/basis`` and ``kkrimp_g0/responses``;
- the selection of a host's basis and of an impurity's measured neighbours in :math:`Z` from that store
  (:func:`select_basis`, :func:`select_lookup_responses`);
- the lookup, a calcfunction (:func:`lookup_g0_response`), so that the neighbours used are part of the provenance;
- the layout guard and the writer that ``KkrimpCalculation`` runs on the files of its sandbox
  (:func:`layout_problems`, :func:`write_g0file`).
"""

import numpy as np
from aiida.engine import calcfunction
from aiida.orm import ArrayData, Dict, Group, QueryBuilder
from masci_tools.io.common_functions import search_string
from masci_tools.io.kkr_params import kkrparams

__copyright__ = (u'Copyright (c), 2026, Forschungszentrum Jülich GmbH, '
                 'IAS-1/PGI-1, Germany. All rights reserved.')
__license__ = 'MIT license, see LICENSE.txt file'
__version__ = '0.1.2'

G0_FILENAME = 'g0.bin'
G0PROJ_FILENAME = 'out_g0proj'
BASIS_GROUP = 'kkrimp_g0/basis'
RESPONSE_GROUP = 'kkrimp_g0/responses'
# the metric in which the bases are orthonormal: the weight of KKRimp's `mixstr` rms
METRIC = 'kkrimp_mixstr_rms'
# KKRimp's default of FCM (type_config.f90), used when the config sets none
FCM_DEFAULT = 2.0


def _g0():
    """masci-tools' ``kkrimp_g0``, imported on first use: released masci-tools versions do not have it yet, and the
    KKRimp plugins import this module whether or not a run uses the operator."""
    from masci_tools.io import kkrimp_g0  # pylint: disable=import-outside-toplevel
    return kkrimp_g0


# --------------------------------------------------------------------------------------------- nodes


def basis_to_node(basis, **attributes):
    """An unstored ``ArrayData`` holding a :class:`masci_tools.io.kkrimp_g0.G0Basis`; ``attributes`` are added."""
    arrays, layout = basis.to_arrays()
    node = ArrayData()
    for name, value in arrays.items():
        node.set_array(name, np.asarray(value))
    node.base.attributes.set('g0_basis', layout)
    node.base.attributes.set('metric', METRIC)
    for key, value in attributes.items():
        node.base.attributes.set(key, value)
    return node


def basis_from_node(node):
    """The :class:`masci_tools.io.kkrimp_g0.G0Basis` held by an ``ArrayData`` from :func:`basis_to_node`."""
    arrays = {name: node.get_array(name) for name in node.get_arraynames()}
    return _g0().G0Basis.from_arrays(arrays, node.base.attributes.get('g0_basis'))


def _n_charge(basis_node):
    layout = basis_node.base.attributes.get('g0_basis')
    return layout['n_columns'] // len(layout['channels'])


# --------------------------------------------------------------------------------------------- the store
def _group_nodes(label, filters):
    qb = QueryBuilder()
    qb.append(Group, filters={'label': label}, tag='group')
    qb.append(ArrayData, with_group='group', filters={f'attributes.{k}': v for k, v in filters.items()})
    return [node for node, in qb.all()]


def _store_in_group(node, label):
    node.store()
    Group.collection.get_or_create(label)[0].add_nodes(node)
    return node


def store_basis(basis, host, source_checksum, **attributes):
    """Store a host's compact basis in the group ``kkrimp_g0/basis``, once per ``(host, source_checksum)``.

    :param basis: :class:`masci_tools.io.kkrimp_g0.G0Basis`
    :param host: the host's name, e.g. ``'Cu'``; :func:`select_basis` finds the basis by it
    :param source_checksum: a checksum of the files the basis was built from; a second call with the same host and
        checksum returns the node stored by the first
    :returns: the stored ``ArrayData``
    """
    found = _group_nodes(BASIS_GROUP, {'host': host, 'source_checksum': source_checksum})
    if found:
        return found[0]
    return _store_in_group(basis_to_node(basis, host=host, source_checksum=source_checksum, **attributes), BASIS_GROUP)


def store_response(response, *, z, magnetic, basis, source_checksum, valid=True, **attributes):
    """Store one impurity's measured response matrix in the group ``kkrimp_g0/responses``, once per
    ``(host, source_checksum)``.

    :param response: the response matrix :math:`E` on the basis vectors, charge vectors first; shape
        ``(n_charge, n_charge)`` for a non-magnetic and ``(2 n_charge, 2 n_charge)`` for a magnetic impurity
    :param z: the impurity's atomic number
    :param magnetic: whether the impurity's converged state is magnetic (its field class)
    :param basis: the host's basis node (from :func:`store_basis`); the response takes its host from it
    :param source_checksum: a checksum of the files the response was read from
    :param valid: false when the measurement failed one of its checks; :func:`lookup_g0_response` then skips it
    :param attributes: further provenance, e.g. the probe size, the binary, the write-out's pk
    :returns: the stored ``ArrayData``
    """
    host = basis.base.attributes.get('host')
    found = _group_nodes(RESPONSE_GROUP, {'host': host, 'source_checksum': source_checksum})
    if found:
        return found[0]
    response = np.asarray(response, float)
    n = _n_charge(basis) * (2 if magnetic else 1)
    if response.shape != (n, n):
        raise ValueError(f'response of shape {response.shape}, the basis of {host} needs ({n}, {n})')
    node = ArrayData()
    node.set_array('response', response)
    for key, value in dict(
        attributes,
        z=int(z),
        magnetic=bool(magnetic),
        valid=bool(valid),
        host=host,
        basis_uuid=basis.uuid,
        source_checksum=source_checksum,
        metric=METRIC
    ).items():
        node.base.attributes.set(key, value)
    return _store_in_group(node, RESPONSE_GROUP)


def select_basis(host):
    """The host's basis node from the group ``kkrimp_g0/basis``, or ``None``."""
    found = _group_nodes(BASIS_GROUP, {'host': host})
    if len(found) > 1:
        raise ValueError(f'{len(found)} bases stored for host {host}')
    return found[0] if found else None


def select_lookup_responses(host, z, max_distance=2):
    """The stored responses of the host's species within ``max_distance`` of ``z`` (``z`` itself excluded), as
    ``{'z<Z>': node}``, the form :func:`lookup_g0_response` takes them in."""
    found = _group_nodes(
        RESPONSE_GROUP, {
            'host': host,
            'z': {
                'and': [{
                    '>=': int(z) - max_distance
                }, {
                    '<=': int(z) + max_distance
                }]
            }
        }
    )
    out = {}
    for node in found:
        zn = node.base.attributes.get('z')
        if zn == int(z):
            continue
        if f'z{zn}' in out:
            raise ValueError(f'two responses stored for Z={zn} in host {host}')
        out[f'z{zn}'] = node
    return out


# --------------------------------------------------------------------------------------------- the lookup
@calcfunction
def lookup_g0_response(z, magnetic, basis, **responses):
    """The response matrix for impurity ``z``, interpolated in :math:`Z` from the measured ``responses``
    (:func:`masci_tools.io.kkrimp_g0.lookup_response`), and whether it may be used.

    :param z: ``Int``, the impurity's atomic number
    :param magnetic: ``Bool``, whether the impurity's run is magnetic
    :param basis: the host's basis node
    :param responses: the measured neighbours' response nodes, e.g. from :func:`select_lookup_responses`
    :returns: ``info`` (``Dict``: ``used``, the neighbours and their weights, the smallest real part of an
        eigenvalue, the ``reason`` when not used) and, when usable, ``response`` (``ArrayData`` with the matrix and the
        ``channels`` it is given on)
    """
    host = basis.base.attributes.get('host')
    for label, node in responses.items():
        if node.base.attributes.get('host') != host:
            raise ValueError(f"response {label} is of host {node.base.attributes.get('host')}, the basis of {host}")
    other_basis = responses_on_other_basis(basis, responses)
    if other_basis:
        raise ValueError(f'responses {other_basis} were measured on another basis than {basis.uuid}')
    measured = [{
        'z': node.base.attributes.get('z'),
        'response': node.get_array('response'),
        'magnetic': node.base.attributes.get('magnetic'),
        'valid': node.base.attributes.get('valid', True)
    } for node in responses.values()]
    response, channels, info = _g0().lookup_response(z.value, measured, magnetic.value, _n_charge(basis))
    info['neighbours'] = [[zn, wt] for zn, wt in info['neighbours']]
    if response is not None and not np.isfinite(response).all():
        # the eigenvalue check cannot take it, and a NaN cannot be stored in the info Dict
        info['reason'] = 'the response has non-finite entries'
        response = None
    if response is not None:
        min_eig = _g0().check_response(response)
        info['min_real_eigenvalue'] = min_eig if np.isfinite(min_eig) else None
        if not np.isfinite(min_eig) or min_eig <= 0:
            info['reason'] = f'an eigenvalue with real part {min_eig:.3g}'
            response = None
    info['used'] = response is not None
    info['metric'] = METRIC
    out = {'info': Dict(info)}
    if response is not None:
        node = ArrayData()
        node.set_array('response', response)
        node.base.attributes.set('channels', list(channels))
        node.base.attributes.set('z', z.value)
        out['response'] = node
    return out


def responses_on_other_basis(basis, responses):
    """The labels of the ``responses`` not measured on ``basis``, sorted; a response without a ``basis_uuid`` counts
    as measured on another basis, since nothing ties it to this one."""
    return sorted(
        label for label, node in responses.items() if node.base.attributes.get('basis_uuid', None) != basis.uuid
    )


# --------------------------------------------------------------------------------------------- the file
def _atominfo_sites(atominfo_lines):
    """``(natom, lmax per site)`` from a ``kkrflex_atominfo`` file's lines."""
    itmp = search_string('NATOM', atominfo_lines)
    if itmp < 0:
        raise ValueError('no NATOM in kkrflex_atominfo')
    natom = int(atominfo_lines[itmp + 1].split()[0])
    rows = atominfo_lines[itmp + 3:itmp + 3 + natom]
    return natom, [int(row.split()[6]) for row in rows]


def layout_problems(basis, potential_lines, atominfo_lines, nspin, ins):
    """What makes a ``G0FILE`` built from ``basis`` unfit for a KKRimp run (an empty list when nothing does).

    :param basis: :class:`masci_tools.io.kkrimp_g0.G0Basis`
    :param potential_lines: the lines of the run's input potential
    :param atominfo_lines: the lines of the run's ``kkrflex_atominfo``
    :param nspin: the run's ``NSPIN``; ``None`` (not in ``config.cfg``) is KKRimp's default, 2
    :param ins: the run's ``INS``; ``None`` (not in ``config.cfg``) is KKRimp's default, 1
    """
    # KKRimp's defaults (type_config.f90) are those of kkrparams
    defaults = kkrparams.get_KKRcalc_parameter_defaults(silent=True)[0]
    nspin = defaults['NSPIN'] if nspin is None else nspin
    ins = defaults['INS'] if ins is None else ins
    natom, lmax = _atominfo_sites(atominfo_lines)
    mesh_sizes, ns_sizes = _g0().read_potential_layout(potential_lines, int(nspin))
    problems = []
    if len(set(lmax)) > 1:
        problems.append(f'LMAX differs between the sites: {lmax}')
    return problems + _g0(
    ).check_layout(basis, n_sites=natom, nspin=nspin, mesh_sizes=mesh_sizes, ns_sizes=ns_sizes, lmax=lmax[0], ins=ins)


def write_g0file(handle, basis, response_node, mixfac, fcm):
    """Write the ``G0FILE`` of one calculation (its ``MIXFAC`` and ``FCM``) to a binary file handle."""
    # ponytail: holds about three (n_vectors, imap) float arrays at once, 0.65 GB for a magnetic copper cluster
    d, e = _g0().g0_vectors(
        basis,
        response_node.get_array('response'),
        mixfac,
        FCM_DEFAULT if fcm is None else fcm,
        channels=response_node.base.attributes.get('channels')
    )
    _g0().write_g0file(handle, d, e)
