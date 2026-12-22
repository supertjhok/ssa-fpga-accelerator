"""Run from the repository root with python -m study.w8_exchange (requires python-copasi)."""
from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import COPASI as copasi
import numpy as np

from ssafpga import Model, Preferences, load_result
from ssafpga.exchange import Experiment, export_omex, load_omex

ROOT = Path(__file__).resolve().parents[1]
MODELS = ("stage1/tests/models/decay.net", "stage1/tests/models/chain15.net",
          "stage0/models/vilar_oscillator.net")
SEED = 23


def round_trip(source, directory):
    """Check the actual COPASI report and reload its SBML before returning the two experiments."""
    original = Model.load(source)
    archive = export_omex(original, directory / "experiment.omex", T=0.125, steps=5)
    experiment = load_omex(archive)
    assert experiment.model.species == original.species
    assert experiment.model.reactions == original.reactions
    assert experiment.model.x0 == original.x0
    dm = copasi.CRootContainer.addDatamodel()
    try:
        if not dm.openCombineArchive(str(archive)):
            raise RuntimeError(copasi.CCopasiMessage.getAllMessageText())
        task = dm.getTask("Time-Course")
        assert task.isScheduled()
        assert task.getMethod().getSubType() == copasi.CTaskEnum.Method_directMethod
        assert task.getProblem().getStepNumber() == len(experiment.times) - 1
        assert task.getProblem().getDuration() == experiment.T
        assert [m.getObjectName() for m in dm.getModel().getMetabolites()] == original.species
        report = directory / "report.txt"
        task.getReport().setTarget(str(report))
        task.getMethod().getParameter("Use Random Seed").setBoolValue(True)
        task.getMethod().getParameter("Random Seed").setUIntValue(SEED)
        if not task.processWithOutputFlags(True, task.OUTPUT):
            raise RuntimeError(copasi.CCopasiMessage.getAllMessageText())
        task.restore()
        rows = np.array([[float(v) for v in line.rstrip(", ").split(",")]
                         for line in report.read_text().splitlines() if line.strip()])
        assert rows.shape == (len(experiment.times), len(original.species) + 1)
        np.testing.assert_allclose(rows[:, 0], experiment.times)
        np.testing.assert_array_equal(rows[0, 1:], original.network.x0)
        assert np.all(rows[:, 1:] >= 0) and np.all(rows[:, 1:] == np.floor(rows[:, 1:]))
        out = directory / "copasi.xml"
        out.write_text(dm.exportSBMLToString(None, 3, 2), encoding="utf-8")
    finally:
        copasi.CRootContainer.removeDatamodel(dm)
    returned = Model.load(out).network
    assert returned.species == [f"S{i}" for i in range(len(original.species))]
    returned.species = original.species
    restored = Model(returned, out)
    assert restored.x0 == original.x0 and restored.reactions == original.reactions
    return experiment, Experiment(restored, experiment.times), rows


def main():
    prefs = Preferences(n=128, devices=("cpu",), threads=1, order=2, metering="off", pilot_s=0.05)
    results = {}
    for source in MODELS:
        with TemporaryDirectory() as tmp:
            experiment, restored, rows = round_trip(ROOT / source, Path(tmp))
            a, b = [e.run(prefs, seed=SEED, force="rssa_cpu", verbose=False, allow_board=False)
                    for e in (experiment, restored)]
            assert tuple(a.times) == tuple(b.times) == experiment.times
            assert a.species == b.species == experiment.model.species
            for name in ("mean", "var"):
                np.testing.assert_allclose(a.stats[name], b.stats[name], atol=1e-12, rtol=1e-12)
            for suffix in (".csv", ".h5"):
                replay = load_result(a.save(Path(tmp) / ("ensemble" + suffix)))
                assert replay.times == a.times and replay.species == a.species
                assert replay.provenance == a.provenance
                for name in a.stats:
                    np.testing.assert_array_equal(replay.stats[name], a.stats[name])
                    np.testing.assert_array_equal(replay.se[name], a.se[name])
            results[source] = dict(species=len(a.species), reactions=experiment.model.n_reactions,
                                   copasi_report_shape=list(rows.shape), copasi_final_counts=rows[-1, 1:].tolist(),
                                   mean_var_max_abs_difference=max(
                                       float(np.max(np.abs(np.subtract(a.stats[k], b.stats[k]))))
                                       for k in ("mean", "var")))
    summary = dict(copasi=copasi.CVersion.VERSION.getVersion(), copasi_method="direct",
                   supervisor_engine="rssa_cpu", trajectories=prefs.n, seed=SEED, results_verified=["CSV", "HDF5"],
                   times=experiment.times, models=results)
    output = json.dumps(summary, indent=2, allow_nan=False)
    (ROOT / "study/results/w8_exchange.json").write_text(output + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()
