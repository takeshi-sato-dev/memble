"""list_lipids.py: the names of an itp file and what they stand for."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_names_are_listed_with_their_description(tmp_path):
    (tmp_path / "martini_v3.0.0_phospholipids_PI_v2.itp").write_text(
        ";;;;;; Martini lipid topology for C16:0/18:1 PIP2(3,4) (POP2), generated using:\n"
        "[ moleculetype ]\n; name\n POP2 1\n"
        ";;;;;; Martini lipid topology for C16:0/18:1 PIP2(4,5) (POP6), generated using:\n"
        "[ moleculetype ]\n POP6 1\n[ moleculetype ]\n INO 1\n")
    (tmp_path / "martini_v3.0.0_plasmalogens_PE_v2.itp").write_text(
        ";;;;;; Martini lipid topology for C16:0/18:1 LE (POLE), generated using:\n"
        "[ moleculetype ]\n POLE 1\n")
    r = lambda *w: subprocess.run([sys.executable, str(ROOT / "list_lipids.py"), "--dir",
                                   str(tmp_path), *w], capture_output=True, text=True).stdout
    assert [l.split()[0] for l in r("4,5").splitlines()] == ["POP6"]
    assert len(r().splitlines()) == 3                       # INO is not a lipid
    assert "C16:0/18:1 PE" in r("plasmalogen") and "POLE" in r("plasmalogen")
