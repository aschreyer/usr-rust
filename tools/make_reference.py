"""Write the reference fixtures that the Rust tests compare against.

Run with the Python package's own environment, from the root of this repository:

    uv run --project ~/Development/usr python tools/make_reference.py

It reads the SD files in ``tests/data``, embeds three seeded conformers of aspirin
(``tests/data/aspirin-3conf.sdf``), and writes, in ``tests/data/reference``:

- ``{usr,usrcat}{,-h}.csv``: the moments of ``drugs-3d.sdf``, without and with
  explicit hydrogen atoms, as ``usr generate`` and ``usrcat generate`` write them;
- ``aspirin-{usr,usrcat}{,-h}.csv``: the same for ``aspirin-3conf.sdf``;
- ``chembl-{usr,usrcat}.csv``: the same for ``chembl26-oral-approved.sdf``;
- ``hits-*.csv``: every drug screened against every drug, as ``search`` writes it,
  for USR and for USRCAT with three weight settings.

The first line of each CSV is a comment naming the versions that made it; the Rust
tests skip it. The Python package's own tests check these functions against RDKit's
``GetUSRCAT`` and ``GetUSRScore``, so the fixtures are an independent oracle for the
port. Regenerate them only on purpose: they are data, compared with a tolerance.
"""

import io as stdio
import platform
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import rdDistGeom

import usr
from usr import io
from usr.moments import MomentTable, get_usr_moment_table, get_usrcat_moment_table
from usr.search import screen


ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
REFERENCE = DATA / "reference"

WEIGHT_SETTINGS: dict[str, Sequence[float] | None] = {
    "usrcat": None,
    "usrcat-weighted": [1.0, 0.25, 0.0, 2.0, 0.5],
    "usrcat-readme": [1.0, 0.25, 0.25, 1.0, 1.0],
}
"""The USRCAT hit fixtures, by name, and the weights each screens with."""


def make_comment() -> str:
    """Return the comment line that names the versions behind a fixture."""
    return (
        f"# made by tools/make_reference.py with rd-usr {usr.__version__}, "
        f"RDKit {rdBase.rdkitVersion}, Python {platform.python_version()}\n"
    )


def write_fixture(name: str, write: Callable[[stdio.StringIO], None]) -> None:
    """Write the CSV that ``write`` produces to ``REFERENCE / name``, after a comment."""
    stream = stdio.StringIO()
    write(stream)
    (REFERENCE / name).write_text(make_comment() + stream.getvalue(), encoding="utf-8")
    print(f"wrote {name}", file=sys.stderr)


def write_aspirin_conformers(path: Path) -> None:
    """Embed three seeded conformers of aspirin and write one SD record for each."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O"))
    mol.SetProp("_Name", "aspirin")
    rdDistGeom.EmbedMultipleConfs(mol, numConfs=3, randomSeed=42)
    with Chem.SDWriter(str(path)) as writer:
        for conformer in mol.GetConformers():
            writer.write(mol, confId=conformer.GetId())


def build_table(path: Path, descriptor: str, explicit_h: bool) -> MomentTable:
    """Return the moments of an SD file, as the ``generate`` commands compute them."""
    mols = io.read_molecules(path, remove_hs=not explicit_h)
    if descriptor == "usr":
        return get_usr_moment_table(mols, explicit_h=explicit_h)
    return get_usrcat_moment_table(mols, explicit_h=explicit_h)


def main() -> None:
    """Write every fixture."""
    REFERENCE.mkdir(exist_ok=True)
    aspirin = DATA / "aspirin-3conf.sdf"
    write_aspirin_conformers(aspirin)
    print(f"wrote {aspirin.name}", file=sys.stderr)

    sources = {"": DATA / "drugs-3d.sdf", "aspirin-": aspirin}
    for prefix, path in sources.items():
        for descriptor in ("usr", "usrcat"):
            for explicit_h, suffix in ((False, ""), (True, "-h")):
                table = build_table(path, descriptor, explicit_h)
                write_fixture(
                    f"{prefix}{descriptor}{suffix}.csv",
                    lambda stream, table=table: io.write_moment_table(table, stream),
                )

    chembl = DATA / "chembl26-oral-approved.sdf"
    for descriptor in ("usr", "usrcat"):
        table = build_table(chembl, descriptor, explicit_h=False)
        write_fixture(
            f"chembl-{descriptor}.csv",
            lambda stream, table=table: io.write_moment_table(table, stream),
        )

    drugs = DATA / "drugs-3d.sdf"
    usr_table = build_table(drugs, "usr", explicit_h=False)
    write_fixture(
        "hits-usr.csv",
        lambda stream: io.write_hits(screen(usr_table, usr_table), stream),
    )
    usrcat_table = build_table(drugs, "usrcat", explicit_h=False)
    for name, weights in WEIGHT_SETTINGS.items():
        write_fixture(
            f"hits-{name}.csv",
            lambda stream, weights=weights: io.write_hits(
                screen(usrcat_table, usrcat_table, weights=weights), stream
            ),
        )


if __name__ == "__main__":
    main()
