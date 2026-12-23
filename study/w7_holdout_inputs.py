"""Fetch pinned model sources and expand them with BioNetGen 2.9.7."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study.w7_holdout import CASES

BASE = "https://raw.githubusercontent.com/RuleWorld/"
FC = BASE + "bionetgen/391732d6a2195b7b8a3ae2a343dae6eb4e639ef4/bng2/Models2/FceriModels/"
HUB = BASE + "RuleHub/c9860e94da93a3577e1b076f34e72a58616846dd/Published/"
SOURCES = {
    "fceri_ji": (FC+"fceri_ji.bngl", "f4a43ee961a003aaccfa2099ac5e2cd082e74d7444d556d3f3b09ca7397e3c2b"),
    "fceri_lyn_745": (FC+"fceri_lyn_745.bngl", "32b2029002817d68828a454526c7b80f61b7c699bc3612741d7e0a3a375202a8"),
    "fceri_fyn_archive": (FC+"fceri_fyn.net", CASES["fceri_fyn_archive"][1]),
    "fceri_fyn_lig": (FC+"fceri_fyn_lig.bngl", "750dd2d9929f4b7c70feca3f5a4be0e711992d7a41f43c8e5992f9b579260870"),
    "gen_Barua2009": (HUB+"Barua2009/1000364.s006.txt.bngl",
                      "ec831c025ba00867530fd25c1ad5964880171199d664be4e1dba63f026975ae6"),
    "gen_JakSimple": (HUB+"Barua2009/1000364.s005.txt.bngl",
                      "ba54cbaa7c87204a5d4189c8378ae1556789235103ec8b67d01dee2be96f83e6"),
    "gen_Barua2013": (HUB+"Barua2013/1003217.s007.txt.bngl",
                      "ee2f66df5c433d2a547303b5263be70d5660eeb279034895e884d5b78716a7fa"),
}


def prepare(directory, name, perl, bng):
    if name == "fceri_trimer":
        from study.w7_activity_board import EXTRA
        url = FC+"fceri_trimer.bngl"
        digest = "3a89ac8ec3ee9f9aba4c5d3cb36addf11e7554647292de1b3127454133bde50a"
        expected = EXTRA[name][1]
    else:
        url, digest = SOURCES[name]
        expected = CASES[name][1]
    with urlopen(url, timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"source changed at {url}")
    target = directory/(name+".net")
    if url.endswith(".net"):
        target.write_bytes(data)
    else:
        if name.startswith("gen_"):
            # Stop at network generation. Restore the required observable
            # type for the legacy Macrocomplex output in the Jak file.
            lines = data.decode().splitlines()
            end = next(i for i, line in enumerate(lines) if line.startswith("generate_network"))
            data = "".join(re.sub(r"^Macrocomplex\s+", "Molecules Macrocomplex ", line)+"\r\n"
                           for line in lines[:end+1]).encode()
        source = target.with_suffix(".bngl")
        source.write_bytes(data)
        with target.with_suffix(".log").open("wb") as log:
            subprocess.run([perl, bng, source.name], cwd=directory, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
    if hashlib.sha256(target.read_bytes()).hexdigest() != expected:
        raise ValueError(f"unexpected expansion for {name}")
    print("verified", target, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path("stage3/build/mixed"))
    parser.add_argument("--perl", default="perl")
    parser.add_argument("--bng", default="bionetgen/bng-win/BNG2.pl",
                        help="BNG2.pl path relative to the output directory or absolute")
    parser.add_argument("names", nargs="*", help="default: published holdouts; request fceri_trimer separately")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for key in args.names or SOURCES:
        prepare(args.directory, key, args.perl, args.bng)
