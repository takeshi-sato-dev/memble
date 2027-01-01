"""clean_pdb.py: what is kept of a file from the Protein Data Bank."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def atom(i, name, res, ch, num, het=False, alt=" ", occ=1.0, el="C"):
    return "%-6s%5d %-4s%s%3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n" % (
        "HETATM" if het else "ATOM", i, (" " + name) if len(name) < 4 else name,
        alt, res, ch, num, i, i, i, occ, 10.0, el)


def residue(i, res, ch, num, **k):
    return "".join(atom(i + j, n, res, ch, num, **k) for j, n in enumerate(("N", "CA", "C", "O")))


def run(tmp_path, text, *args):
    a, b = tmp_path / "in.pdb", tmp_path / "out.pdb"
    a.write_text(text)
    r = subprocess.run([sys.executable, str(ROOT / "clean_pdb.py"), "--in", str(a),
                        "--out", str(b), *args], capture_output=True, text=True)
    return r, (b.read_text() if b.exists() else "")


def test_a_clean_file_is_copied_unchanged(tmp_path):
    t = "REMARK keep me\n" + residue(1, "ALA", "A", 1) + residue(5, "GLY", "A", 2) + "END\n"
    r, out = run(tmp_path, t)
    assert r.returncode == 0 and out == t and r.stdout == ""


def test_ligand_water_and_ion_are_removed_and_named(tmp_path):
    t = (residue(1, "ALA", "A", 1) + atom(5, "C1", "RET", "A", 900, het=True)
         + atom(6, "O", "HOH", "A", 901, het=True) + atom(7, "ZN", "ZN", "A", 902, het=True))
    r, out = run(tmp_path, t)
    assert r.returncode == 0
    assert all(x in r.stdout for x in ("RET", "HOH", "ZN"))
    assert "RET" not in out and "HOH" not in out and out.count("ALA") == 4


def test_several_chains_need_a_choice(tmp_path):
    t = residue(1, "ALA", "A", 1) + residue(5, "GLY", "B", 1)
    r, _ = run(tmp_path, t)
    assert r.returncode == 3 and "A, B" in r.stdout
    r, out = run(tmp_path, t, "--chain", "B")
    assert r.returncode == 0 and "GLY" in out and "ALA" not in out
    r, _ = run(tmp_path, t, "--chain", "C")
    assert r.returncode == 4
    r, out = run(tmp_path, t, "--keep-all-chains")
    assert r.returncode == 0 and out == t


def test_first_model_and_best_position_and_mse(tmp_path):
    t = ("MODEL        1\n" + residue(1, "ALA", "A", 1)
         + atom(5, "CA", "SER", "A", 2, alt="A", occ=0.3) + atom(6, "CA", "SER", "A", 2, alt="B", occ=0.7)
         + residue(7, "MSE", "A", 3, het=True) + atom(11, "SE", "MSE", "A", 3, het=True, el="SE")
         + "ENDMDL\nMODEL        2\n" + residue(1, "ALA", "A", 1) + "ENDMDL\n")
    r, out = run(tmp_path, t)
    assert r.returncode == 0
    assert out.count("ALA") == 4
    ser = [l for l in out.splitlines() if "SER" in l]
    assert len(ser) == 1 and ser[0][16] == " " and float(ser[0][30:38]) == 6.0
    met = [l for l in out.splitlines() if "MET" in l]
    assert len(met) == 5 and all(l.startswith("ATOM") for l in met)
    assert met[-1][12:16].strip() == "SD" and float(met[-1][30:38]) == 11.0
    assert "MSE" not in out


def test_a_gap_in_the_chain_is_reported(tmp_path):
    r, _ = run(tmp_path, residue(1, "ALA", "A", 1) + residue(5, "GLY", "A", 8))
    assert r.returncode == 0 and "A2-7" in r.stdout
