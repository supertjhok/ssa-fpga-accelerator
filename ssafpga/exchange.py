"""COMBINE archive exchange for one stochastic, uniform time course (docs/exchange.md)."""
from __future__ import annotations

from dataclasses import dataclass, replace
from io import BytesIO
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZIP_DEFLATED, ZIP_STORED, ZipFile
import zlib

from .model import Model

_COMBINE = "http://identifiers.org/combine.specifications/"
_SED = "http://sed-ml.org/sed-ml/level1/version3"
_SBML = "http://www.sbml.org/sbml/level3/version2/core"
_MATH = "http://www.w3.org/1998/Math/MathML"
_FILES = {"manifest.xml", "model.xml", "experiment.sedml"}
_LIMIT = 4 * 1024 * 1024


@dataclass(frozen=True)
class Experiment:
    """An executable model and observation times in seconds, including time zero."""
    model: Model
    times: tuple[float, ...]

    @property
    def T(self):
        return self.times[-1]

    def run(self, prefs=None, *, seed=1, **options):
        """Execute the report using the supervisor's exact SSA plans."""
        from . import supervise
        if prefs is not None and (prefs.accuracy != 0 or prefs.outputs is not None):
            raise ValueError("the archive requires exact SSA and reports all species")
        if options.get("lattice") is not None:
            raise ValueError("a lattice would change the archived model")
        result = supervise.run(self.model, self.T, prefs, times=self.times, seed=seed, **options)
        result.provenance.update(time_unit="s", experiment="uniform SSA time course")
        return result


def _grid(T, steps, n_species):
    if not math.isfinite(T) or T <= 0:
        raise ValueError("T must be finite and positive")
    if type(steps) is not int or not 1 <= steps <= 100_000 or (steps + 1) * n_species > 1_000_000:
        raise ValueError("expected 1 to 100000 steps with at most 1000000 report values")
    times = tuple(T * (i / steps) for i in range(steps + 1))
    if any(x >= y for x, y in zip(times, times[1:])):
        raise ValueError("time grid is below floating point resolution")
    return times


def _serialize(element):
    return ET.tostring(element, encoding="utf-8", xml_declaration=True)


def _manifest():
    root = ET.Element("omexManifest", xmlns=_COMBINE + "omex-manifest")
    ET.SubElement(root, "content", location=".", format=_COMBINE + "omex")
    ET.SubElement(root, "content", location="./manifest.xml", format=_COMBINE + "omex-manifest")
    ET.SubElement(root, "content", location="./model.xml", format=_COMBINE + "sbml")
    ET.SubElement(root, "content", location="./experiment.sedml", format=_COMBINE + "sed-ml", master="true")
    return _serialize(root)


def _sedml(species, T, steps):
    sub = ET.SubElement
    root = ET.Element("sedML", {"xmlns": _SED, "xmlns:sbml": _SBML, "level": "1", "version": "3"})
    sub(sub(root, "listOfModels"), "model", id="model", language="urn:sedml:language:sbml", source="model.xml")
    sim = sub(sub(root, "listOfSimulations"), "uniformTimeCourse", id="sim", initialTime="0",
              outputStartTime="0", outputEndTime=str(T), numberOfPoints=str(steps))
    sub(sim, "algorithm", kisaoID="KISAO:0000029")
    sub(sub(root, "listOfTasks"), "task", id="task", modelReference="model", simulationReference="sim")
    generators = sub(root, "listOfDataGenerators")
    datasets = sub(sub(sub(root, "listOfOutputs"), "report", id="report"), "listOfDataSets")
    for i, name in enumerate(["Time", *species]):
        generator = sub(generators, "dataGenerator", id=f"g{i}", name=name)
        var = sub(sub(generator, "listOfVariables"), "variable", id=f"v{i}", taskReference="task")
        if i == 0:
            var.set("symbol", "urn:sedml:symbol:time")
        else:
            var.set("target", f"/sbml:sbml/sbml:model/sbml:listOfSpecies/sbml:species[@id='S{i-1}']")
        sub(sub(generator, "math", xmlns=_MATH), "ci").text = f"v{i}"
        sub(datasets, "dataSet", id=f"d{i}", label=name, dataReference=f"g{i}")
    return _serialize(root)


def _check_model(model):
    if not model.plain or model.unsupported or model.ir.observables or model.max_order > 2:
        raise ValueError("expected a plain mass-action model of order at most two without extra observables")
    net = model.network
    if (not net.reactions or not net.species or len(set(net.species)) != len(net.species)
            or any(not s or s == "Time" for s in net.species)):
        raise ValueError("expected reactions and unique species names other than Time")
    if any(not 0 <= n <= 999_999_999_999_999 or n != int(n) for n in net.x0):
        raise ValueError("initial counts must be nonnegative, exactly representable integers")
    if any(not math.isfinite(r.c) or r.c <= 0 for r in net.reactions):
        raise ValueError("expected positive, finite rate constants")
    return net


def _sbml(net):
    from sbml_export import export
    # libSBML needs a valid SId. The importer can reorder the factors of
    # a product, so use a stable species order for the profile comparison.
    name = re.sub(r"[^A-Za-z0-9_]", "_", net.name) or "model"
    if name[0].isdigit():
        name = "_" + name
    reactions = [replace(r, reactants=dict(sorted(r.reactants.items())),
                         products=dict(sorted(r.products.items()))) for r in net.reactions]
    return export(replace(net, name=name, reactions=reactions)).encode("utf-8")


def export_omex(model: Model | str | Path, path: str | Path, *, T: float, steps: int = 10) -> Path:
    """Export a plain model, one direct SSA task and an all-species report to a COMBINE archive."""
    if not isinstance(model, Model):
        model = Model.load(model)
    net = _check_model(model)
    times = _grid(float(T), steps, len(net.species))
    files = {"manifest.xml": _manifest(), "experiment.sedml": _sedml(net.species, times[-1], steps),
             "model.xml": _sbml(net)}
    if any(len(data) > _LIMIT for data in files.values()):
        raise ValueError("archive XML member exceeds 4 MiB")
    path = Path(path)
    if model.path is not None and path.resolve() == model.path.resolve():
        raise ValueError("refusing to overwrite the source model")
    with ZipFile(path, "w", compression=ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    return path


def _read(path):
    # Never extract a member or resolve a URI supplied by an archive.
    if path.stat().st_size > 4 * _LIMIT:
        raise ValueError("archive exceeds 16 MiB")
    try:
        with ZipFile(path) as archive:
            members = archive.infolist()
            if len(members) != len(_FILES) or {m.orig_filename for m in members} != _FILES:
                raise ValueError("expected precisely manifest.xml, model.xml and experiment.sedml")
            for m in members:
                if m.file_size > _LIMIT or m.flag_bits & 1 or m.compress_type not in (ZIP_DEFLATED, ZIP_STORED):
                    raise ValueError("oversized, encrypted or unsupported archive member")
            return {m.filename: archive.read(m) for m in members}
    except (BadZipFile, zlib.error, EOFError) as exc:
        raise ValueError("invalid COMBINE archive") from exc


def _parse(data):
    # Accept UTF-8 only. Reject entity declarations before either XML parser sees them.
    text = data.decode("utf-8")
    encoding = re.match(r"""^\ufeff?<\?xml\s+[^?]*encoding\s*=\s*["']([^"']+)""", text, re.I)
    if "\0" in text or "<!" in text or (encoding and encoding[1].lower() != "utf-8"):
        raise ValueError("unsupported XML declaration, DTD or entity")
    try:
        parser = ET.iterparse(BytesIO(data), events=("start", "end", "start-ns"))
        depth, namespaces = 0, []
        for event, elem in parser:
            if event == "start-ns":
                if elem[0] == "sbml":
                    namespaces.append(elem[1])
            else:
                depth += 1 if event == "start" else -1
                if depth > 32:
                    raise ValueError("excessive XML depth")
        if parser.root.tag == f"{{{_SED}}}sedML" and namespaces != [_SBML]:
            raise ValueError("invalid SED-ML SBML XPath namespace")
        return parser.root
    except (ET.ParseError, LookupError) as exc:
        raise ValueError("invalid archive XML") from exc


def _structure(element):
    return (element.tag, element.attrib, (element.text or "").strip(), (element.tail or "").strip(),
            [_structure(child) for child in element])


def _require_profile(tree, expected, what):
    if _structure(tree) != _structure(_parse(expected)):
        raise ValueError(f"unsupported {what} outside the single-task SSA exchange profile")


def load_omex(path: str | Path) -> Experiment:
    """Read this package's restricted profile. Never run embedded code or resolve external files."""
    path = Path(path)
    files = _read(path)
    _require_profile(_parse(files["manifest.xml"]), _manifest(), "manifest")
    sbml = _parse(files["model.xml"])
    names = [s.get("name") for s in sbml.findall("./{*}model/{*}listOfSpecies/{*}species")]
    if not names or not all(names) or len(set(names)) != len(names) or "Time" in names:
        raise ValueError("expected unique, nonempty SBML species names other than Time")
    sed = _parse(files["experiment.sedml"])
    sim = sed.find("./{*}listOfSimulations/{*}uniformTimeCourse")
    if sim is None:
        raise ValueError("missing uniformTimeCourse")
    steps = int(sim.get("numberOfPoints", ""))
    times = _grid(float(sim.get("outputEndTime", "")), steps, len(names))
    _require_profile(sed, _sedml(names, times[-1], steps), "SED-ML")
    # Limit the input to the symbolic importer before checking the full
    # profile by re-export. In particular, no functions, powers or rules.
    allowed = {f"{{{_SBML}}}{tag}" for tag in (
        "sbml model listOfCompartments compartment listOfSpecies species listOfParameters parameter "
        "listOfReactions reaction listOfReactants listOfProducts speciesReference kineticLaw").split()}
    allowed.update(f"{{{_MATH}}}{tag}" for tag in "math apply times divide minus ci cn".split())
    if any(element.tag not in allowed for element in sbml.iter()):
        raise ValueError("unsupported SBML element")
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "model.xml"
        source.write_bytes(files["model.xml"])
        net = _check_model(Model.load(source))
    net.species = names
    _require_profile(sbml, _sbml(net), "SBML")
    return Experiment(Model(net, path.resolve()), times)
