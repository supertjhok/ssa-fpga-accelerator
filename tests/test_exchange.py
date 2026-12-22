from pathlib import Path
from zipfile import ZipFile

import pytest

from ssafpga import Model, Preferences
from ssafpga.exchange import export_omex, load_omex

ROOT = Path(__file__).resolve().parents[1]
DECAY = ROOT / "stage1/tests/models/decay.net"


@pytest.mark.parametrize("source", [DECAY, ROOT / "stage1/tests/models/chain15.net",
                                    ROOT / "stage0/models/vilar_oscillator.net"])
def test_exchange_roundtrip(tmp_path, source):
    model = Model.load(source)
    path = export_omex(source, tmp_path / "task.omex", T=0.3, steps=3)
    task = load_omex(path)
    assert task.model.path == path.resolve()
    assert task.model.species == model.species
    assert task.model.x0 == model.x0
    assert task.model.reactions == model.reactions
    assert task.T == 0.3 and task.times == pytest.approx([0, 0.1, 0.2, 0.3])


def test_exchange_run(tmp_path, monkeypatch):
    from ssafpga import supervise
    task = load_omex(export_omex(DECAY, tmp_path / "decay.omex", T=1, steps=4))
    prefs = Preferences(n=10)
    from unittest.mock import Mock
    call = Mock()
    call.return_value.provenance = {}
    monkeypatch.setattr(supervise, "run", call)
    result = task.run(prefs, seed=31, allow_board=False)
    call.assert_called_once_with(task.model, 1, prefs, times=(0, 0.25, 0.5, 0.75, 1), seed=31, allow_board=False)
    assert result.provenance["time_unit"] == "s"
    with pytest.raises(ValueError, match="exact SSA"):
        task.run(Preferences(n=10, accuracy=0.1))
    with pytest.raises(ValueError, match="all species"):
        task.run(Preferences(n=10, outputs=("other",)))


@pytest.mark.parametrize("T, steps", [(0, 1), (float("inf"), 1), (float("nan"), 1), (1, 0),
                                     (1, 1.1), (1, 100001), (5e-324, 2)])
def test_bad_schedule(tmp_path, T, steps):
    with pytest.raises(ValueError):
        export_omex(DECAY, tmp_path / "bad.omex", T=T, steps=steps)


def test_reject_lossy_model(tmp_path):
    with pytest.raises(ValueError, match="plain"):
        export_omex(Model.load(DECAY).with_growth(0.01), tmp_path / "growth.omex", T=1)


def test_repeated_reactants_and_unordered_products(tmp_path):
    source = tmp_path / "01-example.net"
    source.write_text("""begin parameters
1 k 0.1
end parameters
begin species
1 A() 10
2 B() 1
3 C() 0
end species
begin reactions
1 1,1 2,1 k
2 2,1 3 k
end reactions
""")
    m = Model.load(source)
    task = load_omex(export_omex(m, tmp_path / "example.omex", T=1))
    assert task.model.reactions == m.reactions
    assert task.model.reactions[0].c == 0.2


@pytest.fixture
def members(tmp_path):
    with ZipFile(export_omex(DECAY, tmp_path / "archive.omex", T=1)) as z:
        return {name: z.read(name) for name in z.namelist()}


@pytest.mark.parametrize("name, old, new", [
    ("manifest.xml", b'master="true"', b'master="false"'),
    ("experiment.sedml", b'model.xml', b'https://example.org/model.xml'),
    ("experiment.sedml", b'KISAO:0000029', b'KISAO:0000019'),
    ("experiment.sedml", b'outputStartTime="0"', b'outputStartTime="1"'),
    ("experiment.sedml", b'outputEndTime="1.0"', b'outputEndTime="nan"'),
    ("experiment.sedml", b'level3/version2/core', b'level3/version2/other'),
    ("experiment.sedml", b"[@id='S0']", b"[@id='S1']"),
    ("model.xml", b"<sbml ", b'<!DOCTYPE sbml SYSTEM "file:///private"><sbml '),
    ("model.xml", b"<sbml ", b'\0<sbml '),
    ("model.xml", b'initialAmount="8"', b'initialAmount="8.3"'),
    ("model.xml", b'<times/>', b'<power/>'),
])
def test_reject_unsupported_xml(tmp_path, members, name, old, new):
    assert old in members[name]
    members[name] = members[name].replace(old, new)
    path = tmp_path / "other.omex"
    with ZipFile(path, "w") as z:
        for member, data in members.items():
            z.writestr(member, data)
    with pytest.raises(ValueError):
        load_omex(path)


def test_archive_limits(tmp_path, members):
    path = tmp_path / "unsafe.omex"
    for name, payload in (("../escaped", b"text"), ("model.xml", b"x" * (4 * 1024**2 + 1))):
        with ZipFile(path, "w") as z:
            for member, data in {**members, name: payload}.items():
                z.writestr(member, data)
        with pytest.raises(ValueError):
            load_omex(path)
    assert not (tmp_path.parent / "escaped").exists()
    with ZipFile(path, "w") as z:
        for member, data in members.items():
            z.writestr(member, data)
        with pytest.warns(UserWarning, match="Duplicate"):
            z.writestr("model.xml", b"")
    with pytest.raises(ValueError):
        load_omex(path)


def test_copasi_round_trip(tmp_path):
    pytest.importorskip("COPASI")
    from study.w8_exchange import round_trip
    a, b, rows = round_trip(DECAY, tmp_path)
    assert a.model.reactions == b.model.reactions
    assert rows.shape == (6, 2)
