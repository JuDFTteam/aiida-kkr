"""Reading legacy KKRimp results from the AiiDA repository."""
import io
import tarfile
from contextlib import contextmanager
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from aiida.common.folders import SandboxFolder
from aiida.orm import Bool, Dict, Float, FolderData, Int

from aiida_kkr.calculations.kkrimp import KkrimpCalculation
from aiida_kkr.workflows.kkr_imp_dos import kkr_imp_dos_wc, parse_impdosfiles
from aiida_kkr.workflows.kkr_imp_sub import extract_imp_pot_sfd


@pytest.fixture(autouse=True)
def pathless_archive(monkeypatch, aiida_profile):
    """Packed repositories can yield streams without a filesystem name."""
    repository = type(FolderData().base.repository)
    original_open = repository.open

    @contextmanager
    def open_stream(self, path, mode='r'):
        if path == KkrimpCalculation._FILENAME_TAR:
            with original_open(self, path, 'rb') as source:
                yield io.BytesIO(source.read())
        else:
            with original_open(self, path, mode) as source:
                yield source

    monkeypatch.setattr(repository, 'open', open_stream)


def archived_folder(files):
    """Store a small legacy archive as the sole retrieved object."""
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode='w:gz') as archive:
        for name, content in files.items():
            member = tarfile.TarInfo(name)
            member.size = len(content)
            archive.addfile(member, io.BytesIO(content))
    buffer.seek(0)
    folder = FolderData()
    folder.base.repository.put_object_from_filelike(buffer, KkrimpCalculation._FILENAME_TAR)
    return folder.store()


def test_archived_potential(aiida_profile):
    """Return the potential without modifying the stored retrieved folder."""
    retrieved = archived_folder({KkrimpCalculation._OUT_POTENTIAL: b'potential data\n'})
    result = extract_imp_pot_sfd(retrieved)
    assert result.get_content() == 'potential data\n'
    assert retrieved.base.repository.list_object_names() == [KkrimpCalculation._FILENAME_TAR]


@pytest.mark.parametrize('present', [True, False])
def test_archived_ldaupot(aiida_profile, present):
    """An optional LDA+U restart file is copied only when present."""
    filename = KkrimpCalculation._LDAUPOT
    retrieved = archived_folder({filename: b'restart\n'} if present else {})
    with SandboxFolder() as folder:
        assert KkrimpCalculation.get_ldaupot_from_retrieved(retrieved, folder) is present
        if present:
            with folder.open(filename + '_old') as handle:
                assert handle.read() == 'restart\n'


def test_archived_dos(aiida_profile):
    """Pass only the DOS files to the repository-based parser."""
    data = b'0.0 1.0 0.0\n1.0 2.0 0.0\n'
    files = {'out_ldos.atom=01_spin1.dat': data, 'out_ldos.interpol.atom=01_spin1.dat': data}
    retrieved = archived_folder({**files, 'unrelated': b'other'})
    calculation = SimpleNamespace(outputs=SimpleNamespace(retrieved=retrieved))

    def read_dos(folder, last_calc):
        assert last_calc is calculation
        assert set(folder.base.repository.list_object_names()) == set(files)
        return True, parse_impdosfiles(folder, Int(1), Int(1), Float(0.), Bool(False))

    workflow = SimpleNamespace(extract_dos_data_from_folder=read_dos)
    success, output = kkr_imp_dos_wc.extract_dos_data(workflow, calculation)
    assert success
    assert set(output) == {'dos_data', 'dos_data_interpol'}


def test_archived_restart_potential(aiida_profile):
    """Read the parent potential when preparing the next calculation."""
    retrieved = archived_folder({KkrimpCalculation._OUT_POTENTIAL: b'parent data\n'})
    parent = MagicMock()
    links = parent.base.links.get_incoming.return_value.first.return_value.node.base.links
    links.get_outgoing.return_value.get_node_by_label.return_value = retrieved
    shape = FolderData()
    shape.base.repository.put_object_from_filelike(io.BytesIO(b'header\n'), KkrimpCalculation._SHAPEFUN)

    calculation = MagicMock(wraps=KkrimpCalculation)
    calculation._OUT_POTENTIAL = KkrimpCalculation._OUT_POTENTIAL
    calculation._POTENTIAL = KkrimpCalculation._POTENTIAL
    calculation._FILENAME_TAR = KkrimpCalculation._FILENAME_TAR
    calculation.report = MagicMock()

    with SandboxFolder() as folder:
        KkrimpCalculation._get_pot_and_shape(
            calculation, Dict(dict={'imp_cls': []}), shape, [], None, parent, folder, None
        )
        with folder.open(KkrimpCalculation._POTENTIAL) as handle:
            assert handle.read() == 'parent data\n'
