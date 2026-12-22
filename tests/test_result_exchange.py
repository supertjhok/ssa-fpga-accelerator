import csv
import json
from pathlib import Path

import numpy as np
import pytest

from ssafpga import Model, Preferences, StopRule, cli, load_result, run, supervise

ROOT = Path(__file__).resolve().parents[1]
DECAY = ROOT / "stage1/tests/models/decay.net"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(supervise, "LOG", tmp_path / "log.jsonl")


@pytest.mark.parametrize("suffix", [".csv", ".h5"])
def test_portable_result(tmp_path, suffix):
    if suffix == ".h5":
        pytest.importorskip("h5py")
    src = tmp_path / "transfer.net"
    src.write_text(DECAY.read_text().replace("A() 8", "A() 8\n    2 B() 0").replace("1 1 0 g", "1 1 2 g"))
    m = Model.load(src)
    prefs = Preferences(n=64, threads=1, metering="off", stopping=StopRule(.1),
                        outputs=(m.species[1], m.species[0]))
    r = run(m, 1., prefs, seed=12, times=(0., .5, 1.), verbose=False)
    path = r.save(tmp_path / ("result" + suffix))
    restored = load_result(path)
    assert restored.report() == r.report()
    assert restored.provenance["seed"] == 12
    assert restored.profile["stopping"]["status"] == "unresolved"
    assert json.dumps(restored.to_json(), default=float) == json.dumps(r.to_json(), default=float)
    if suffix == ".csv":
        with path.open(encoding="utf-8", newline="") as f:
            next(f)
            rows = list(csv.DictReader(f))
        assert [row["unit"] for row in rows[:4]] == ["count", "count^2", "1", "1"]
        assert len(rows) == 3 * 2 * 4
        path.write_bytes(path.read_bytes().splitlines(keepends=True)[0] + b"broken\n")
        with pytest.raises(ValueError, match="header"):
            load_result(path)


def test_cli_csv(tmp_path):
    path = tmp_path / "result.csv"
    assert cli.main(["supervise", str(DECAY), "1", "--stop-atol", ".3", "-n", "4096",
                     "--threads", "2", "--times", ".3", "1", "--order", "2", "--metering", "off",
                     "--csv", str(path)]) == 0
    r = load_result(path)
    assert r.profile["stopping"]["status"] == "reached"
    assert r.at(1.)["stats"]["mean"][0] == pytest.approx(8 / np.e, abs=.3)


def test_cli_fit(tmp_path, capsys):
    path = tmp_path / "measurement.csv"
    path.write_text("time,A\n.5,4.85225\n1,2.94304\n")
    assert cli.main(["fit", str(DECAY), str(path), "--parameters", "g", "--bounds", ".1", "2",
                     "-n", "128", "--seed", "21"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["success"] and abs(result["parameters"]["g"] - 1) < .2
    assert result["evaluations"] > 1
