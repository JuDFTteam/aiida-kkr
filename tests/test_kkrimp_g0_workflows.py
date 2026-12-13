#!/usr/bin/env python
"""The starting inverse Jacobian (G0FILE) in KkrimpCalculation and the impurity workflows.

KkrimpCalculation in dry-run mode on a stored KKRimp run's inputs (Cu host, `export_kkrimp_full`): the file in the
sandbox, the key in `config.cfg`, the clean-up and the retrieval, the refusals. The workflow's decision to attach the
operator or run without it, on the same stored nodes with a stand-in for the workflow instance.

The stored run is non-magnetic (NSPIN=1), and the operator supports NSPIN=2 only. The tests that need a fitting operator
therefore start from the stored potential with each site's spin block doubled and set NSPIN=2 (the dry run never runs
KKRimp); the stored potential as it is serves as the run that the guard refuses.
"""

import io
import struct
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from aiida.common import AttributeDict
from aiida.engine import run_get_node
from aiida.orm import ArrayData, Bool, Dict, SinglefileData, load_node
from masci_tools.io import kkrimp_g0 as g0

from aiida_kkr.calculations.kkrimp import KkrimpCalculation
from aiida_kkr.tools import kkrimp_g0
from aiida_kkr.workflows.kkr_imp import kkr_imp_wc
from aiida_kkr.workflows.kkr_imp_sub import kkr_imp_sub_wc, _validate_g0

from .conftest import import_with_migration
from .dbsetup import queuename

FILES = Path(__file__).parent / 'files'
KKRIMP_UUID = '81a7c87a-bddb-4ea0-9ce6-31b725ea02e2'  # a finished KKRimp run, Cu host


@pytest.fixture(name='kkrimp_run')
def fixture_kkrimp_run(aiida_profile):
    import_with_migration(str(FILES / 'export_kkrimp_full.tar.gz'))
    return load_node(KKRIMP_UUID)


def _nspin2_potential(calc):
    """The stored run's NSPIN=1 input potential with each site's block written twice, as an NSPIN=2 potential."""
    with calc.inputs.impurity_potential.open() as file:
        lines = file.readlines()
    starts = [i for i, line in enumerate(lines) if 'exc:' in line] + [len(lines)]
    doubled = [line for i, j in zip(starts, starts[1:]) for line in lines[i:j] * 2]
    return SinglefileData(io.BytesIO(''.join(doubled).encode()), filename='potential').store()


def _run_layout(calc):
    """``(natom, lmax, mesh_sizes, ns_sizes)`` of the stored run's input potential and host write-out."""
    gf_calc = calc.inputs.host_Greenfunction_folder.base.links.get_incoming(link_label_filter='remote_folder'
                                                                            ).first().node
    with gf_calc.outputs.retrieved.base.repository.open(KkrimpCalculation._KKRFLEX_ATOMINFO) as file:
        natom, lmax = kkrimp_g0._atominfo_sites(file.readlines())
    with calc.inputs.impurity_potential.open() as file:
        lines = file.readlines()
    assert sum('exc:' in line for line in lines) == natom  # NSPIN=1: one block per site
    mesh_sizes, ns_sizes = g0.read_potential_layout(lines, 1)
    return natom, lmax[0], mesh_sizes, ns_sizes


def _basis_node(calc, lmax_shift=0):
    """A charge-only NSPIN=2 basis of two radial functions on the impurity site that fits the stored run's sites and
    meshes, with the potential of :func:`_nspin2_potential` (or, with ``lmax_shift``, does not)."""
    natom, lmax, mesh_sizes, ns_sizes = _run_layout(calc)
    rng = np.random.default_rng(0)
    q, _ = np.linalg.qr(rng.normal(size=(mesh_sizes[0], 2)))
    basis = g0.G0Basis(
        roles=['imp'] + ['sh'] * (natom - 1),
        weights=[rng.uniform(0.5, 2.0, n) for n in mesh_sizes],
        k_ns=[n - k for n, k in zip(mesh_sizes, ns_sizes)],
        r_max=[2.5] * natom,
        radial={('imp', 0, 0): q},
        angular={('imp', 0): np.ones((1, 1))},
        blocks=[('imp', 0)],
        channels=(g0.CHARGE,),
        nspin=2,
        lmax=lmax + lmax_shift
    )
    # a host name of its own, so that the store tests' Cu basis stays the only one of Cu
    return kkrimp_g0.store_basis(basis, 'Cu-dry-run', f'test-basis-nspin2-{lmax_shift}')


def _response_node():
    node = ArrayData()
    node.set_array('response', np.diag([0.5, 0.8]))
    node.base.attributes.set('channels', [g0.CHARGE])
    return node.store()


def _builder(calc, code, parameters, **extra):
    builder = KkrimpCalculation.get_builder()
    builder.code = code
    builder.host_Greenfunction_folder = calc.inputs.host_Greenfunction_folder
    builder.metadata.options = {'resources': {'num_machines': 1, 'tot_num_mpiprocs': 1}, 'queue_name': queuename}
    builder.parameters = Dict(parameters)
    builder.metadata.dry_run = True
    for key, value in extra.items():
        builder[key] = value
    return builder


PARAMS = {'SCFSTEPS': 1, 'IMIX': 0, 'MIXFAC': 0.05}
PARAMS_NSPIN2 = dict(PARAMS, NSPIN=2)


def test_dry_run_writes_g0file(kkrimp_run, kkrimp_local_code):
    basis_node = _basis_node(kkrimp_run)
    builder = _builder(
        kkrimp_run,
        kkrimp_local_code,
        PARAMS_NSPIN2,
        impurity_potential=_nspin2_potential(kkrimp_run),
        g0={
            'basis': basis_node,
            'response': _response_node()
        }
    )
    _, node = run_get_node(builder)
    folder = Path(node.dry_run_info['folder'])
    config = (folder / KkrimpCalculation._CONFIG).read_text()
    assert f'G0FILE= {kkrimp_g0.G0_FILENAME}' in config
    _, imap, nvec = struct.unpack('<3i', (folder / kkrimp_g0.G0_FILENAME).read_bytes()[:12])
    assert (imap, nvec) == (kkrimp_g0.basis_from_node(basis_node).imap, 2)
    d, _ = g0.read_g0file(folder / kkrimp_g0.G0_FILENAME)
    d_ref, _ = g0.g0_vectors(kkrimp_g0.basis_from_node(basis_node), np.diag([0.5, 0.8]), 0.05, 2.0, channels=[0])
    np.testing.assert_array_equal(d, d_ref)
    assert f'rm -f {kkrimp_g0.G0_FILENAME}' in (folder / '_aiidasubmit.sh').read_text()
    assert kkrimp_g0.G0PROJ_FILENAME in node.get_retrieve_list()
    assert kkrimp_g0.G0_FILENAME not in node.base.repository.list_object_names()


def test_dry_run_without_g0_is_unchanged(kkrimp_run, kkrimp_local_code):
    builder = _builder(kkrimp_run, kkrimp_local_code, PARAMS, impurity_potential=kkrimp_run.inputs.impurity_potential)
    _, node = run_get_node(builder)
    folder = Path(node.dry_run_info['folder'])
    assert 'G0FILE' not in (folder / KkrimpCalculation._CONFIG).read_text()
    assert not (folder / kkrimp_g0.G0_FILENAME).exists()
    assert kkrimp_g0.G0PROJ_FILENAME not in node.get_retrieve_list()
    assert 'rm -f' not in (folder / '_aiidasubmit.sh').read_text()


def test_dry_run_restart_writes_g0file(kkrimp_run, kkrimp_local_code, monkeypatch):
    """a restart from a previous KKRimp run checks the parent's output potential and writes the file; the parent is
    NSPIN=1, so the layout check is replaced by one that records the potential it is given"""
    seen = {}

    def _layout_problems(basis, potential_lines, atominfo_lines, nspin, ins):  # pylint: disable=unused-argument
        seen['potential'] = potential_lines
        return []

    monkeypatch.setattr(kkrimp_g0, 'layout_problems', _layout_problems)
    builder = _builder(
        kkrimp_run,
        kkrimp_local_code,
        PARAMS_NSPIN2,
        parent_calc_folder=kkrimp_run.outputs.remote_folder,
        g0={
            'basis': _basis_node(kkrimp_run),
            'response': _response_node()
        }
    )
    _, node = run_get_node(builder)
    folder = Path(node.dry_run_info['folder'])
    assert (folder / kkrimp_g0.G0_FILENAME).exists()
    # the check saw the sandbox's potential, taken from the parent: one NSPIN=1 block per site
    with open(folder / KkrimpCalculation._POTENTIAL, encoding='utf-8') as file:
        assert seen['potential'] == file.readlines()
    assert sum('exc:' in line for line in seen['potential']) == _run_layout(kkrimp_run)[0]


def test_dry_run_refuses(kkrimp_run, kkrimp_local_code):
    pot = kkrimp_run.inputs.impurity_potential
    builder = _builder(
        kkrimp_run,
        kkrimp_local_code,
        PARAMS_NSPIN2,
        impurity_potential=_nspin2_potential(kkrimp_run),
        g0={
            'basis': _basis_node(kkrimp_run, lmax_shift=1),
            'response': _response_node()
        }
    )
    with pytest.raises(Exception, match='does not fit'):
        run_get_node(builder)
    # the stored run as it is: NSPIN=1, which the operator does not support
    builder = _builder(
        kkrimp_run,
        kkrimp_local_code,
        PARAMS,
        impurity_potential=pot,
        g0={
            'basis': _basis_node(kkrimp_run),
            'response': _response_node()
        }
    )
    with pytest.raises(Exception, match='does not fit.*NSPIN: run 1, basis 2'):
        run_get_node(builder)
    builder = _builder(kkrimp_run, kkrimp_local_code, dict(PARAMS, G0FILE='g0.bin'), impurity_potential=pot)
    with pytest.raises(Exception, match='G0FILE is set by the calculation'):
        run_get_node(builder)


def _sub_self(calc, basis_node, response):
    """stand-in for a kkr_imp_sub_wc instance after its lookup"""
    fake = SimpleNamespace(
        inputs=AttributeDict({'g0': AttributeDict({
            'basis': basis_node,
            'magnetic': Bool(False)
        })}),
        ctx=AttributeDict({
            'g0_response': response,
            'g0_info': {
                'used': True
            },
            'g0_layout_checked': False
        }),
        report=print,
    )
    fake._g0_layout_problems = lambda inputs: kkr_imp_sub_wc._g0_layout_problems(fake, inputs)
    return fake


def _calc_inputs(calc, nspin2=True):
    """the inputs of the first KkrimpCalculation: the NSPIN=2 potential and parameters, or the stored NSPIN=1 ones"""
    return {
        'host_Greenfunction_folder': calc.inputs.host_Greenfunction_folder,
        'impurity_potential': _nspin2_potential(calc) if nspin2 else calc.inputs.impurity_potential,
        'parameters': Dict(PARAMS_NSPIN2 if nspin2 else PARAMS)
    }


def test_workflow_attaches_g0_when_it_fits(kkrimp_run):
    response = _response_node()
    fake = _sub_self(kkrimp_run, _basis_node(kkrimp_run), response)
    inputs = _calc_inputs(kkrimp_run)
    kkr_imp_sub_wc._attach_g0(fake, inputs)
    assert inputs['g0']['response'].pk == response.pk and fake.ctx.g0_info['used']
    second = _calc_inputs(kkrimp_run)
    kkr_imp_sub_wc._attach_g0(fake, second)  # the restarts get it too, without a second check
    assert 'g0' in second


def test_workflow_runs_plain_when_the_basis_does_not_fit(kkrimp_run):
    fake = _sub_self(kkrimp_run, _basis_node(kkrimp_run, lmax_shift=1), _response_node())
    inputs = _calc_inputs(kkrimp_run)
    kkr_imp_sub_wc._attach_g0(fake, inputs)
    assert 'g0' not in inputs and not fake.ctx.g0_info['used'] and fake.ctx.g0_response is None
    assert any('LMAX' in p for p in fake.ctx.g0_info['layout_problems'])


def test_workflow_runs_plain_on_nspin1(kkrimp_run):
    """the stored run as it is (NSPIN=1): the operator supports NSPIN=2 only, so the workflow runs without it"""
    fake = _sub_self(kkrimp_run, _basis_node(kkrimp_run), _response_node())
    inputs = _calc_inputs(kkrimp_run, nspin2=False)
    kkr_imp_sub_wc._attach_g0(fake, inputs)
    assert 'g0' not in inputs and not fake.ctx.g0_info['used'] and fake.ctx.g0_response is None
    assert fake.ctx.g0_info['reason'] == 'the basis does not fit the run'
    assert 'NSPIN: run 1, basis 2' in fake.ctx.g0_info['layout_problems']


def _lookup_self(basis_node, responses, zimp, **extra_inputs):
    fake = SimpleNamespace(
        inputs=AttributeDict(
            dict({
                'g0': AttributeDict({
                    'basis': basis_node,
                    'magnetic': Bool(False),
                    'responses': responses
                }),
                'impurity_info': Dict({'Zimp': zimp})
            }, **extra_inputs)
        ),
        ctx=AttributeDict({
            'g0_response': None,
            'g0_info': None
        }),
        report=print,
    )
    fake._g0_zimp = lambda: kkr_imp_sub_wc._g0_zimp(fake)
    return fake


def test_workflow_lookup_and_its_flags(kkrimp_run):
    basis_node = _basis_node(kkrimp_run)
    n = 2
    responses = {
        f'z{z}':
        kkrimp_g0.store_response(
            np.eye(n) * (1 + z / 100), z=z, magnetic=False, basis=basis_node, source_checksum=f'test-wf-{z}'
        ) for z in (28, 30)
    }
    fake = _lookup_self(basis_node, responses, 29)
    kkr_imp_sub_wc.lookup_g0(fake)
    assert fake.ctx.g0_info['used'] and fake.ctx.g0_info['neighbours'] == [[28, 0.5], [30, 0.5]]
    np.testing.assert_allclose(fake.ctx.g0_response.get_array('response'), np.eye(n) * 1.29)
    for zimp, extra, reason in (([29, 30], {}, 'not a single impurity'),
                                (29, {
                                    'kkrimp_remote': kkrimp_run.outputs.remote_folder
                                }, 'kkrimp_remote')):
        fake = _lookup_self(basis_node, responses, zimp, **extra)
        kkr_imp_sub_wc.lookup_g0(fake)
        assert not fake.ctx.g0_info['used'] and reason in fake.ctx.g0_info['reason'] and fake.ctx.g0_response is None


def test_g0_ports():
    assert 'g0' in kkr_imp_wc.spec().inputs['scf']
    assert 'g0_info' in kkr_imp_wc.spec().outputs and 'g0_info' in kkr_imp_sub_wc.spec().outputs
    assert _validate_g0({}, None) is None
    assert 'required' in _validate_g0({'basis': 1}, None)
    assert _validate_g0({'basis': 1, 'magnetic': 2}, None) is None


def _bare_lookup_self(basis_node, responses, **inputs):
    """stand-in for a kkr_imp_sub_wc instance with only the given inputs besides `g0`"""
    fake = _lookup_self(basis_node, responses, 29)
    del fake.inputs['impurity_info']
    fake.inputs.update(inputs)
    return fake


def test_workflow_lookup_flags_without_calling_it(aiida_profile):
    """the cases flagged before the lookup: no impurity_info found, a kkrimp_remote start, another basis"""
    basis_node = ArrayData()
    basis_node.base.attributes.set('host', 'Cu-flags')
    on_basis, on_other = ArrayData(), ArrayData()
    for node, uuid in ((on_basis, basis_node.uuid), (on_other, 'another-uuid')):
        node.base.attributes.set_many({'host': 'Cu-flags', 'basis_uuid': uuid})
    for fake, reason in (
        (_bare_lookup_self(basis_node, {}), 'no impurity_info found'),
        (_bare_lookup_self(basis_node, {}, kkrimp_remote=object()), 'kkrimp_remote'),
        (_lookup_self(basis_node, {
            'z28': on_basis,
            'z30': on_other
        }, 29), "['z30'] were measured on another basis"),
    ):
        kkr_imp_sub_wc.lookup_g0(fake)
        assert not fake.ctx.g0_info['used'] and reason in fake.ctx.g0_info['reason'] and fake.ctx.g0_response is None


@pytest.mark.parametrize(('host', 'kkrimp', 'expected'), [
    ({}, {}, (None, None)),
    ({
        'NSPIN': 1,
        'KSHAPE': 0
    }, {}, (1, 0)),
    ({
        'NSPIN': 1,
        'INS': 1
    }, {
        'NSPIN': 2
    }, (2, 1)),
])
def test_workflow_layout_settings(monkeypatch, host, kkrimp, expected):
    """NSPIN and INS for the layout check: host parameters, then the KKRimp ones; INS from KSHAPE when only that is
    given; unset values go to layout_problems as None, which takes KKRimp's defaults"""
    seen = {}
    monkeypatch.setattr(kkrimp_g0, 'basis_from_node', lambda node: None)
    monkeypatch.setattr(kkrimp_g0, 'layout_problems', lambda b, p, a, nspin, ins: seen.update(v=(nspin, ins)) or [])
    gf_calc = SimpleNamespace(
        inputs=SimpleNamespace(parameters=SimpleNamespace(get_dict=lambda: host)),
        outputs=SimpleNamespace(
            retrieved=SimpleNamespace(base=SimpleNamespace(repository=SimpleNamespace(open=lambda name: _Open())))
        )
    )
    folder = SimpleNamespace(
        base=SimpleNamespace(
            links=SimpleNamespace(
                get_incoming=lambda **kwargs: SimpleNamespace(first=lambda: SimpleNamespace(node=gf_calc))
            )
        )
    )
    inputs = {
        'host_Greenfunction_folder': folder,
        'impurity_potential': SimpleNamespace(open=_Open),
        'parameters': SimpleNamespace(get_dict=lambda: kkrimp)
    }
    fake = SimpleNamespace(inputs=AttributeDict({'g0': AttributeDict({'basis': None})}))
    assert kkr_imp_sub_wc._g0_layout_problems(fake, inputs) == []
    assert seen['v'] == expected


class _Open:
    """a file context that reads as empty"""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def readlines(self):
        return []
