#!/usr/bin/env python

import pytest
from ..dbsetup import *
from aiida.engine import run_get_node
from ..conftest import voronoi_local_code, kkrhost_local_code, test_dir, data_dir, import_with_migration


@pytest.mark.parametrize(
    'folder, expected', [
        ('kkr_run_slab_nosoc', [[1., 0.], [0.5, 0.707107]]),
        ('parser_3Dsymmetries', [[1., 0.], [0., 1.], [0., 0.]]),
    ]
)
def test_symmetry_parser(aiida_profile, folder, expected):
    """Read the in-plane components of the normalised lattice vectors for film and bulk calculations."""
    from types import SimpleNamespace
    from aiida.orm import FolderData
    from aiida_kkr.tools.tools_STM_scan import symmetry_parser

    retrieved = FolderData()
    retrieved.base.repository.put_object_from_file(test_dir / 'files' / 'kkr' / folder / 'output.0.txt', 'output.0.txt')
    host_calc = SimpleNamespace(outputs=SimpleNamespace(retrieved=retrieved))

    vectors, _ = symmetry_parser(host_calc)
    assert vectors == expected


@pytest.fixture
def stm_builder(aiida_profile_clean, voronoi_local_code, kkrhost_local_code, kkrimp_local_code):
    """Prepare the STM workflow for a single impurity in bulk Cu."""
    from aiida.orm import Code, load_node, Dict, StructureData, load_group
    from masci_tools.io.kkr_params import kkrparams
    from aiida_kkr.workflows import kkr_STM_wc
    from numpy import array

    options = {
        'queue_name': queuename,
        'resources': {
            'num_machines': 1
        },
        'max_wallclock_seconds': 5 * 60,
        'withmpi': False,
        'custom_scheduler_commands': ''
    }
    options = Dict(options)

    # import parent calculation (converged host system)
    group_pk = import_with_migration('data_dir/kkrimp_full_wc.aiida')
    kkr_imp_scf = [n for n in load_group(group_pk).nodes if n.label == 'kkrimp_scf full Cu host_in_host'][0]

    # create process builder to set parameters
    builder = kkr_STM_wc.get_builder()
    builder.metadata.label = 'stm test'
    builder.kkrimp = kkrimp_local_code
    builder.voronoi = voronoi_local_code
    builder.kkr = kkrhost_local_code
    builder.options = options

    builder.host_remote = kkr_imp_scf.inputs.remote_data_host
    builder.imp_info = kkr_imp_scf.inputs.impurity_info
    builder.imp_potential_node = kkr_imp_scf.outputs.converged_potential

    builder.tip_position = Dict({'ilayer': 0, 'nx': 2, 'ny': 2})

    builder.wf_parameters = Dict({
        'jij_run': False,
        'lmdos': True,
        'retrieve_kkrflex': True,
        'dos_params': {
            'nepts': 7,
            'tempr': 200.0,
            'emin': -1.0,
            'emax': 1.0,
            'kmesh': [5, 5, 5]
        }
    })

    return builder


def test_stm_scan(stm_builder):
    """The automatic scan adds four sites to the Cu cluster and a host potential for each of them."""
    from aiida.engine.utils import instantiate_process
    from aiida.manage import get_manager
    from numpy.testing import assert_array_equal

    host_calc = stm_builder.host_remote.creator
    process = instantiate_process(get_manager().get_runner(), stm_builder)
    try:
        positions = process.get_scanning_positions(host_calc)
        assert_array_equal(positions, [[-2, 3], [-2, 1], [-2, 0], [-1, 3], [-1, 0]])
        info, potential = process.impurity_cluster_evaluation()
    finally:
        process.close()

    # The last position is already in the original 13-site cluster.
    assert len(info['imp_cls']) == 17
    host_potential = host_calc.outputs.retrieved.get_object_content('out_potential')
    assert potential.get_content().endswith(4 * host_potential)


@pytest.mark.xfail(
    strict=False, reason='The STM archive predates the current scan and contains only the original 13-site cluster.'
)
@pytest.mark.timeout(900, method='thread')
def test_stm_wc(stm_builder, enable_archive_cache, ndarrays_regression):
    """STM workflow test for a simple Cu host in host impurity adding a minimal scanning region."""
    builder = stm_builder
    with enable_archive_cache(data_dir / 'stm.aiida'):
        out, node = run_get_node(builder)
    print(out)
    print(list(node.called))

    # check outcome
    assert 'STM_dos_data_lmdos' in out

    # check dos data
    check_dict = {
        'x': out['STM_dos_data_lmdos'].get_x()[1],
        'y': out['STM_dos_data_lmdos'].get_y()[5][1],
    }
    print(check_dict)
    ndarrays_regression.check(check_dict)

    # print('x', out['STM_dos_data_lmdos'].get_x()[1])
    # print('y', out['STM_dos_data_lmdos'].get_y()[5][1])
