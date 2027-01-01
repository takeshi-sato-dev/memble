#!/usr/bin/env python3
"""
Streamlit GUI for the Martini 3 membrane-protein system builder.

This front end is Martini 3 only. It collects the same parameters the
command-line pipeline accepts, builds the command, runs it, and shows the
leaflet area check and a structure preview. The backend tools (COBY,
martinize2, GROMACS, DSSP) must be installed; the GUI builds and runs the
command, it does not replace those tools.

Run:  streamlit run app.py
"""

import os
import sys
import subprocess
import tempfile
from pathlib import Path

# solve_target.py and the other helpers sit beside this file. Streamlit runs
# from wherever the user started it, so put that directory on the path here
# rather than relying on the working directory.
sys.path.insert(0, str(Path(__file__).resolve().parent))

# ----------------------------------------------------------------------
# Pure helpers (no Streamlit) so they can be unit tested.
# ----------------------------------------------------------------------
def build_lipid_spec(rows):
    """rows: list of dicts {name, ratio, head}. -> 'NAME:ratio[:head] ...'."""
    toks = []
    for r in rows:
        name = (r.get("name") or "").strip()
        if not name:
            continue
        ratio = str(r.get("ratio") or 1).strip()
        head = (r.get("head") or "").strip()
        tok = "%s:%s" % (name, ratio)
        if head and head.lower() != "auto":
            tok += ":" + head
        toks.append(tok)
    return " ".join(toks)


def build_partner_spec(partners):
    """partners: list of dicts. -> COBY-free PARTNER string with '|' keys, ';' entries."""
    entries = []
    for p in partners:
        pdb = (p.get("pdb") or "").strip()
        if not pdb:
            continue
        kv = ["pdb=%s" % pdb, "offset=%s" % p.get("offset", 3)]
        if p.get("x") not in (None, ""):
            kv.append("x=%s" % p["x"])
        if p.get("y") not in (None, ""):
            kv.append("y=%s" % p["y"])
        if p.get("below"):
            kv.append("below=1")
        rot = p.get("rotate", "random")
        kv.append("rotate=%s" % rot)
        if rot == "euler":
            kv.append("euler=%s" % (p.get("euler") or "0,0,0"))
        entries.append("|".join(kv))
    return ";".join(entries)


def build_env(form, helpers_dir):
    """Assemble the environment dict for the build command."""
    env = dict(os.environ)
    env["PY"] = sys.executable
    env["MARTINIZE2"] = str(Path(sys.executable).parent / "martinize2")
    env["M3_DIR"] = form["m3_dir"]
    env["GMX"] = form["gmx"]
    # DSSP 4.x is rejected by vermouth; 'mdtraj' uses mdtraj's internal DSSP
    env["DSSP"] = form.get("dssp") or "mdtraj"
    env["SS_MODE"] = form.get("ss_mode") or "dssp"
    if form.get("multi_tm"):
        env["MULTI_TM"] = "1"
        if form.get("multi_tm_minlen"):
            env["MULTI_TM_MINLEN"] = str(form["multi_tm_minlen"])
    if form.get("nterm_side") and form["nterm_side"] != "auto":
        env["NTERM_SIDE"] = form["nterm_side"]
    if form.get("elastic"):
        env["ELASTIC"] = "1"
    if form.get("chain"):
        env["CHAIN"] = form["chain"]
    if form.get("ss_override"):
        env["SS_OVERRIDE"] = form["ss_override"]
    if form.get("z_shift"):
        env["Z_SHIFT"] = str(form["z_shift"])
    if form.get("prebuilt_multi"):
        env["PREBUILT_MULTI"] = "1"
        env["RES_KEEP"] = form["res_keep"]
        if form.get("tm_core"):
            env["TM_CORE"] = form["tm_core"]
    env["HELPER_REP"] = str(Path(helpers_dir) / "replicate_and_fix_top.py")
    env["HELPER_POS"] = str(Path(helpers_dir) / "inject_posres.py")
    env["HELPER_ORI"] = str(Path(helpers_dir) / "orient_tm.py")
    env["HELPER_SSDSSP"] = str(Path(helpers_dir) / "ss_from_dssp.py")
    env["HELPER_AREA"] = str(Path(helpers_dir) / "leaflet_area_check.py")
    env["HELPER_PART"] = str(Path(helpers_dir) / "place_partner.py")
    env["HELPER_PRE"] = str(Path(helpers_dir) / "prebuild_orient.py")
    env["HELPER_ITP2STRUCT"] = str(Path(helpers_dir) / "itp_to_struct.py")
    env["HELPER_DECLASH"] = str(Path(helpers_dir) / "declash_gro.py")
    env["HELPER_ADDWATER"] = str(Path(helpers_dir) / "add_water.py")
    env["HELPER_PARTPULL"] = str(Path(helpers_dir) / "add_partner_pull.py")
    env["HELPER_FIXVS"] = str(Path(helpers_dir) / "fix_vsites.py")
    env["HELPER_WHOLE"] = str(Path(helpers_dir) / "make_protein_whole.py")
    env["HELPER_ZSHIFT"] = str(Path(helpers_dir) / "shift_protein_z.py")
    env["HELPER_FIXRESID"] = str(Path(helpers_dir) / "fix_protein_resid.py")
    env["HELPER_MINDIST"] = str(Path(helpers_dir) / "check_min_distance.py")
    env["HELPER_GENSS"] = str(Path(helpers_dir) / "gen_ss.py")
    env["HELPER_CLEAN"] = str(Path(helpers_dir) / "clean_pdb.py")
    if form.get("asym"):
        env["UPPER"] = form["upper"]
        env["LOWER"] = form["lower"]
    else:
        env["LIPIDS"] = form["lipids"]
    # protein count comes from the PDB itself in prebuilt-multi mode
    if not form.get("prebuilt_multi"):
        env["N_COPY"] = str(form["n_copy"])
    env["WATER_NM"] = str(form["water_nm"])
    env["MEMB_THICK_NM"] = str(form["memb_thick_nm"])
    env["TEMP"] = str(form["temp"])
    env["SALT_M"] = str(form["salt_m"])
    if form.get("coby_apl"):
        env["COBY_APL"] = str(form["coby_apl"])
    if form.get("box_x"):
        env["BOX_X"] = str(form["box_x"])
    if form.get("box_y"):
        env["BOX_Y"] = str(form["box_y"])
    if form.get("tm_range"):
        env["TM_RANGE"] = form["tm_range"]
    # post-COBY peripheral protein (atomistic PDB -> martinize -> place)
    if form.get("partner_pdb"):
        env["PARTNER_PDB"] = form["partner_pdb"]
        env["PARTNER_SIDE"] = form.get("partner_side", "upper")
        env["PARTNER_GAP"] = str(form.get("partner_gap", 1.5))
        env["PARTNER_WATER"] = str(form.get("partner_water", 3.0))
    if form.get("n_rep") and int(form["n_rep"]) > 1:
        env["N_REP"] = str(form["n_rep"])
    return env


def build_command(form, helpers_dir):
    """Choose the single build or the ensemble driver."""
    ensemble = form.get("n_rep") and int(form["n_rep"]) > 1
    script = "build_ensemble.sh" if ensemble else "memble.sh"
    return ["bash", str(Path(helpers_dir) / script), form["pep_aa"]]


# ----------------------------------------------------------------------
# Streamlit UI
# ----------------------------------------------------------------------

# ----------------------------------------------------------------------
# Pure helpers for the two protocols (no Streamlit, so they are unit tested).
# The command line and the GUI do the same things, and these are the things.
# ----------------------------------------------------------------------
def protocol_a_commands(work, xtc, repo, prod_ns=200):
    """Protocol A. Run, count what settled, build again at those two numbers."""
    return [
        "cd %s" % work,
        "# 1. run %d ns from the built system" % prod_ns,
        "bash run_md.sh prod",
        "# 2. count the sterol of each leaflet, frame by frame",
        "python3 %s/leaflet_relax.py --gro system.gro --xtc %s \\" % (repo, xtc),
        "    --last-fraction 0.4 --json settled.json",
        "# 3. build again with the two numbers that run settled to",
        "bash %s/run_settled.sh %s" % (repo, work),
    ]


def protocol_b_commands(out_dir, repo, deltas="-20 -12 -6 0 6 12",
                        prod_ns=250, box_x=12, box_y=12):
    """Protocol B. Measure the curve, then read it backwards at a target."""
    return [
        "# 1. build and run one system per point, %s nm box" % box_x,
        "OUT=%s BOX_X=%s BOX_Y=%s DELTAS=\"%s\" PROD_NS=%d \\"
        % (out_dir, box_x, box_y, deltas, prod_ns),
        "    bash %s/run_curve.sh" % repo,
        "# 2. print the points",
        "python3 %s/curve_report.py %s/curve" % (repo, out_dir),
        "# 3. read the curve backwards at the sterol share the study needs",
        "python3 %s/solve_target.py %s/curve --target 64" % (repo, out_dir),
    ]


def curve_points(directory, prefix="relax_d", last_fraction=0.4):
    """The measured points of a response curve, one row per delta."""
    import solve_target
    return solve_target.read_points(directory, prefix, last_fraction)


def curve_solution(points, target, total_pl=0, degree=2):
    """Read a measured curve backwards. Returns what the GUI has to show,
    including the refusal when the target lies outside the measured range."""
    import numpy as np
    import solve_target
    if len(points) < 2:
        return {"ok": False, "reason": "fewer than two points"}
    c, rms, worst = solve_target.fit(points, degree)
    xs = [p["imbalance"] for p in points]
    ys = [p["share"] for p in points]
    lo, hi = min(xs), max(xs)
    f, _ = solve_target.invert(c, target, lo, hi)
    res = {"coefficients": [float(v) for v in c], "rms": rms, "worst": worst,
           "imbalance_range": (lo, hi), "share_range": (min(ys), max(ys))}
    if f is None:
        res.update({"ok": False,
                    "reason": "the curve does not reach %.2f%%; it covers "
                              "%.2f%% to %.2f%%" % (target, min(ys), max(ys))})
        return res
    total = total_pl or (points[0]["pl_upper"] + points[0]["pl_lower"])
    # the pair a build can hold, chosen by the function the command line uses
    up, down, built = solve_target.buildable(f, total)
    res.update({"ok": True, "imbalance": built, "total_pl": total,
                "pl_upper": up, "pl_lower": down})
    sd = [p["sd"] for p in points if p["sd"] is not None]
    slope = float(np.polyval(np.polyder(c), f))
    if sd and abs(slope) > 1e-6:
        df = float(np.mean(sd)) / abs(slope)
        res["imbalance_uncertainty"] = df
        res["molecules_uncertainty"] = int(round(df / 100.0 * total))
    return res


def settled_rows(json_path):
    """What a finished run did with the composition it was built with."""
    import json
    rec = json.load(open(json_path))
    rows = []
    for name, m in sorted(rec.get("between_leaflets", {}).items()):
        rows.append({"species": name, "built": m.get("built"),
                     "first frame": m.get("first_frame"),
                     "settled": round(float(m["settled"]), 1),
                     "moved": round(float(m["moved"]), 1),
                     "baseline": m.get("baseline", "")})
    return rows


def build_page():
    """Tab 1. Assemble a system and write the run files."""
    import streamlit as st

    st.caption("Give a protein structure and the lipids of each leaflet. memble "
               "builds the Martini 3 system, measures it, and writes the files "
               "that GROMACS needs to equilibrate and run it.")

    here = Path(__file__).resolve().parent

    with st.sidebar:
        st.header("Environment")
        _got = here / "M3-Lipid-Parameters" / "ITPs"
        m3_dir = st.text_input("Martini 3 lipidome directory (M3_DIR)",
                               str(_got) if _got.is_dir() else "",
                               help="bash get_lipidome.sh downloads the lipid "
                                    "parameters, and this field then finds them.")
        gmx = st.text_input("GROMACS 2023 binary (GMX)", "gmx")
        out_dir = st.text_input("Output directory (where the built system is "
                                "saved)", str(Path(__file__).resolve().parent))
        dssp = st.text_input("DSSP (path, or 'mdtraj' to use mdtraj's DSSP)",
                             "mdtraj")
        st.caption("martinize2 needs DSSP 2.2.1 or 3.x; 4.x is not compatible. "
                   "Give a 3.x binary path, 'mdtraj', or use SS_MODE=tm (no DSSP).")
        ss_override = st.text_input("Secondary structure override (SS_OVERRIDE): "
                                    "H for all-helix, blank to use DSSP", "")
        ss_mode = st.selectbox(
            "Secondary structure source (SS_MODE)",
            ["dssp", "tm"],
            help="dssp: DSSP assigns secondary structure (use for GPCRs and other "
                 "multi-helix proteins). tm: the TM range is set to helix and "
                 "everything else to coil, so the juxtamembrane stays flexible "
                 "(single-pass TM and TM-JM peptides). SS_MODE=tm needs the TM "
                 "range or TM-core ranges set below, and uses no DSSP.")
        multi_tm = st.toggle(
            "Multi-pass TM bundle (e.g. 7-TM GPCR)",
            help="Orient on the helix bundle instead of one principal axis. "
                 "Detects every membrane-length helix from DSSP and sets the "
                 "membrane normal to the mean helix axis. Use for GPCRs and "
                 "other multi-pass receptors. Single-pass TM peptides leave "
                 "this off.")
        multi_tm_minlen = ""
        if multi_tm:
            multi_tm_minlen = st.text_input(
                "Minimum helix length counted as a TM helix (residues)", "12")
        elastic = st.toggle(
            "Elastic network (ELASTIC)", value=bool(multi_tm),
            help="Springs between nearby backbone beads hold the fold of the "
                 "protein. A protein with several TM helices usually needs them. "
                 "Leave this off for a single helix whose ends should move "
                 "freely.")
        nterm_side = st.selectbox(
            "N-terminus side (membrane orientation)",
            ["auto", "up", "down"],
            help="The orientation axis sign is arbitrary, so a multi-pass "
                 "receptor can come out inverted. Set up to put the N-terminus "
                 "on the upper leaflet, down for the lower leaflet. For a GPCR "
                 "the N-terminus is extracellular, so up places the "
                 "extracellular side on the upper leaflet. auto leaves the sign "
                 "as computed, and a build whose two leaflets differ then "
                 "stops and asks for the side.")
        st.caption("Backend tools required: COBY, martinize2, GROMACS, DSSP.")

    workdir = Path(out_dir).expanduser() if out_dir.strip() \
        else Path(tempfile.gettempdir()) / "memble-gui_work"
    workdir.mkdir(parents=True, exist_ok=True)

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Protein")
        pep = st.file_uploader("All-atom protein PDB", type=["pdb"])
        chain = st.text_input("Chain to build (CHAIN), for a file that holds "
                              "several", "").strip()
        tm_range = st.text_input("TM range override (resSeq, e.g. 65:88)", "")
        # the form takes the value alone; tolerate a pasted "TM_RANGE=65:88"
        tm_range = tm_range.strip().split("=")[-1].strip()
        prebuilt_multi = st.toggle("Use multi-chain assembly as-is "
                                   "(PREBUILT_MULTI; no replication)")
        if prebuilt_multi:
            res_keep = st.text_input("Residue ranges to keep per chain "
                                     "(RES_KEEP, e.g. A:54-103;B:54-103;"
                                     "C:54-103;D:54-103)", "")
            tm_core = st.text_input("TM-core ranges per chain for z-orient "
                                    "(TM_CORE, e.g. A:65-88;B:65-88;C:65-88;"
                                    "D:65-88)", "")
        else:
            res_keep = tm_core = ""

        st.subheader("Composition")
        with st.expander("Look up the name of a lipid"):
            words = st.text_input("Words, for example  PIP2   or   16:0/18:1 PE", "")
            if words.strip() and m3_dir and Path(m3_dir).is_dir():
                import list_lipids
                hits = [dict(name=n, chains=d, kind=k)
                        for n, d, k, b in list_lipids.lipids(m3_dir)
                        if all(w.lower() in (" ".join((n, d, k, b))).lower()
                               for w in words.split())]
                st.dataframe(hits, hide_index=True)
        asym = st.toggle("Asymmetric leaflets")
        if not asym:
            lip = st.text_area("Lipids  name:ratio[:head] (space separated)",
                               "CHOL:1 DLPC:1 PSM:1")
            upper = lower = ""
        else:
            upper = st.text_area("Upper leaflet", "CHOL:1 DLPC:1 PSM:1")
            lower = st.text_area("Lower leaflet", "CHOL:1 DLPC:1 DOPS:1")
            lip = ""

    with col2:
        st.subheader("Geometry and conditions")
        if prebuilt_multi:
            st.caption("Protein count is taken from the multi-chain PDB "
                       "(no N_COPY needed).")
            n_copy = 1
        else:
            n_copy = st.number_input("Protein copies (N_COPY)", 1, 64, 4)
        box_x = st.number_input("Box X nm (0 = auto)", 0.0, 200.0, 0.0)
        box_y = st.number_input("Box Y nm (0 = auto)", 0.0, 200.0, 0.0)
        water_nm = st.number_input("Water per side nm (WATER_NM): the box height is the z span of the protein plus twice this", 1.0, 20.0, 1.5)
        memb_thick = st.number_input("Bilayer thickness nm (MEMB_THICK_NM)",
                                     2.0, 8.0, 4.0)
        z_shift = st.number_input("Protein z shift nm (Z_SHIFT): fine tune how "
                                  "deep the protein sits; 0 keeps the TM core at "
                                  "the midplane", -2.0, 2.0, 0.0, 0.1)
        temp = st.number_input("Temperature K (TEMP)", 250, 400, 310)
        salt = st.number_input("NaCl molarity (SALT_M)", 0.0, 1.0, 0.15)
        coby_apl = st.number_input("Area per lipid nm^2 (COBY packing; raise if "
                                   "lipids overlap)", 0.60, 0.85, 0.70, 0.01)

    st.subheader("Peripheral protein (optional)")
    st.caption("Atomistic PDB is coarse-grained and placed AFTER the membrane "
               "is built, on the leaflet you choose, a set gap away. It is "
               "frozen during equilibration and, in production, kept from "
               "wrapping to the other (asymmetric) leaflet by a one-sided "
               "flat-bottom restraint while remaining free to associate.")
    pf = st.file_uploader("Peripheral protein PDB (all-atom)", type=["pdb"],
                          key="partner_pdb")
    partner_pdb = ""
    partner_side = "upper"
    partner_gap = 1.5
    partner_water = 3.0
    if pf is not None:
        ppath = workdir / "partner_aa.pdb"
        ppath.write_bytes(pf.getbuffer())
        partner_pdb = str(ppath)
        partner_side = st.radio("Which leaflet to associate with",
                                ["upper", "lower"], horizontal=True)
        partner_gap = st.number_input("Initial gap: leaflet head to partner "
                                      "edge (nm)", 0.5, 6.0, 1.5, 0.1)
        partner_water = st.number_input("Bulk water beyond partner (nm)",
                                        1.0, 10.0, 3.0, 0.5)

    n_rep = st.number_input("Replicates (N_REP, >1 = orientation-randomized "
                            "ensemble)", 1, 200, 1)

    if st.button("Build system", type="primary"):
        if pep is None or not m3_dir:
            st.error("Upload a protein PDB and set the Martini 3 directory.")
            return
        if prebuilt_multi and not res_keep.strip():
            st.error("PREBUILT_MULTI needs RES_KEEP (residue ranges per chain).")
            return
        pep_path = workdir / "protein_aa.pdb"
        pep_path.write_bytes(pep.getbuffer())

        form = dict(
            pep_aa=str(pep_path), m3_dir=m3_dir, gmx=gmx, dssp=dssp,
            ss_override=ss_override, ss_mode=ss_mode, z_shift=z_shift,
            multi_tm=multi_tm, multi_tm_minlen=multi_tm_minlen,
            nterm_side=nterm_side, chain=chain, elastic=elastic,
            prebuilt_multi=prebuilt_multi, res_keep=res_keep, tm_core=tm_core,
            asym=asym, lipids=lip, upper=upper, lower=lower,
            n_copy=int(n_copy), box_x=(box_x or None), box_y=(box_y or None),
            water_nm=water_nm, memb_thick_nm=memb_thick, temp=int(temp),
            salt_m=salt, tm_range=tm_range, coby_apl=coby_apl,
            partner_pdb=partner_pdb, partner_side=partner_side,
            partner_gap=partner_gap, partner_water=partner_water,
            n_rep=int(n_rep),
        )
        env = build_env(form, here)
        env["PYTHONUNBUFFERED"] = "1"   # stream helper output live to the GUI
        cmd = build_command(form, here)

        st.code(" ".join("%s=%s" % (k, env[k]) for k in
                ("M3_DIR", "GMX", "LIPIDS", "UPPER", "LOWER", "PARTNER", "N_REP")
                if k in env) + "\n" + " ".join(cmd), language="bash")

        import time
        t0 = time.time()
        log = st.empty()
        status = st.empty()
        buf = []
        proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, bufsize=1,
                                cwd=workdir)
        for line in proc.stdout:
            buf.append(line.rstrip())
            log.code("\n".join(buf[-40:]))
            status.caption("building... %.0f s elapsed" % (time.time() - t0))
        rc = proc.wait()
        status.caption("finished in %.0f s" % (time.time() - t0))
        gro = next(workdir.glob("**/system.gro"), None)
        outloc = gro.parent if gro is not None else workdir
        report = outloc / "memble_report.txt"
        if rc == 0:
            st.success("Build complete. System saved in: %s" % outloc)
            st.code(
                "cd %s\n"
                "vmd -e view.vmd                 # bonded view: system.psf + trajectory\n"
                "#   chain P = the proteins, protein = all protein, chain M = membrane\n"
                "NT=8 bash run.sh                # the whole simulation, on 8 cores\n"
                "cat memble_report.txt           # the nine properties, as measured"
                % outloc, language="bash")
        else:
            st.error("Build stopped (exit %d). Every check that failed is named "
                     "in the report below and in the log, and each one carries "
                     "what to do about the failure. run.sh was not written, so "
                     "nothing runs by accident." % rc)
        # The report is what memble measured on the system it wrote. It is shown
        # for a build that passed and for one that stopped, because a build that
        # stopped is the one whose report the user needs.
        if report.is_file():
            with st.expander("memble_report.txt", expanded=(rc != 0)):
                st.code(report.read_text(), language="text")

        if gro is not None:
            _preview(st, gro)


def _preview(st, gro):
    """3D preview of the built coarse-grained system. The structure is wrapped
    into the box per molecule and centered on the membrane, so a correct system
    shows as a continuous bilayer rather than one split across the periodic box.
    Beads are drawn as spheres because a plain structure carries no bonds, and
    water and ions are hidden. For a full bonded view, open view.vmd in VMD."""
    try:
        import py3Dmol
        import streamlit.components.v1 as components
    except Exception as e:
        st.info("3D preview unavailable (%s). Open view.vmd in VMD." % e)
        return
    try:
        pdb, natoms = _gro_to_wrapped_pdb(gro)
    except Exception as e:
        st.info("3D preview skipped (%s). Open view.vmd in VMD." % e)
        return
    if natoms == 0:
        st.info("nothing to preview. Open view.vmd in VMD.")
        return
    view = py3Dmol.view(width=700, height=500)
    view.addModel(pdb, "pdb")
    view.setStyle({"chain": "P"}, {"sphere": {"radius": 1.6, "color": "orange"}})
    view.setStyle({"chain": "U"}, {"sphere": {"radius": 1.1, "color": "lightblue"}})
    view.setStyle({"chain": "L"}, {"sphere": {"radius": 1.1, "color": "palegreen"}})
    view.rotate(-90, "x")            # the bilayer seen from the side
    view.zoomTo()
    components.html(view._make_html(), height=520)
    st.caption("orange: protein   light blue: outer leaflet   green: inner "
               "leaflet   (water and ions hidden). Wrapped for display; for a "
               "bonded view open view.vmd in VMD.")


_AA3 = {"GLY", "ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "SER",
        "THR", "CYS", "TYR", "ASN", "GLN", "ASP", "GLU", "LYS", "ARG", "HIS",
        "HSD", "HSE", "HSP", "HID", "HIE", "HIP"}
_SKIP = {"W", "WF", "WAT", "SOL", "ION", "NA", "CL", "NA+", "CL-", "K", "CA",
         "MG", "POT", "SOD", "CLA"}


def _gro_to_wrapped_pdb(gro):
    """Read a gro file, wrap each residue into the box by its centroid, center
    the membrane in z, drop water and ions, and return a PDB string plus the
    atom count. Protein gets chain P, outer leaflet U, inner leaflet L."""
    import numpy as np
    lines = gro.read_text().splitlines()
    n = int(lines[1])
    body = lines[2:2 + n]
    box = [float(v) for v in lines[2 + n].split()[:3]]
    bx, by, bz = box[0], box[1], box[2]
    recs = []
    for ln in body:
        resid = ln[0:5].strip()
        resn = ln[5:10].strip().upper()
        name = ln[10:15].strip()
        x = float(ln[20:28]); y = float(ln[28:36]); z = float(ln[36:44])
        recs.append([resid, resn, name, x, y, z])
    from collections import OrderedDict
    groups = OrderedDict()
    for i, r in enumerate(recs):
        groups.setdefault((r[0], r[1]), []).append(i)
    # membrane midplane from lipid z, by circular mean so a bilayer that
    # straddles the periodic boundary is located correctly (a plain mean of z
    # would point at the gap between the leaflets, not at the membrane).
    lip_z = []
    for (resid, resn), idx in groups.items():
        if resn in _AA3 or resn in _SKIP:
            continue
        for i in idx:
            lip_z.append(recs[i][5])
    if lip_z and bz > 0:
        ang = 2.0 * np.pi * np.array(lip_z) / bz
        m = np.arctan2(np.mean(np.sin(ang)), np.mean(np.cos(ang)))
        if m < 0:
            m += 2.0 * np.pi
        midz = m / (2.0 * np.pi) * bz
    else:
        midz = bz / 2.0
    shift_z = bz / 2.0 - midz
    for (resid, resn), idx in groups.items():
        for i in idx:
            recs[i][5] += shift_z
        cx = np.mean([recs[i][3] for i in idx])
        cy = np.mean([recs[i][4] for i in idx])
        cz = np.mean([recs[i][5] for i in idx])
        sx = -np.floor(cx / bx) * bx if bx > 0 else 0.0
        sy = -np.floor(cy / by) * by if by > 0 else 0.0
        sz = -np.floor(cz / bz) * bz if bz > 0 else 0.0
        for i in idx:
            recs[i][3] += sx; recs[i][4] += sy; recs[i][5] += sz
    out = []
    serial = 1
    for (resid, resn), idx in groups.items():
        if resn in _SKIP:
            continue
        if resn in _AA3:
            chain = "P"
        else:
            cz = np.mean([recs[i][5] for i in idx])
            chain = "U" if cz >= bz / 2.0 else "L"
        try:
            rid = int(resid) % 10000
        except ValueError:
            rid = 1
        for i in idx:
            name = recs[i][2]; x = recs[i][3]; y = recs[i][4]; z = recs[i][5]
            out.append("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00" %
                       (serial % 100000, name[:4], resn[:3], chain, rid,
                        x * 10.0, y * 10.0, z * 10.0))
            serial += 1
    out.append("END")
    return "\n".join(out), serial - 1


def curve_page():
    """Tab 3. The response curve, and the target read off it."""
    import streamlit as st

    st.caption("The run does not keep the number of sterol molecules a build "
               "assigns. What it keeps is set by how many phospholipid "
               "molecules each leaflet holds. This page measures that relation "
               "and reads it backwards at the value a study requires.")
    here = Path(__file__).resolve().parent

    st.subheader("Measure the curve")
    c1, c2, c3 = st.columns(3)
    out_dir = c1.text_input("Output directory", str(Path.home() / "counts_run"),
                            key="cb_out")
    deltas = c2.text_input("Points (DELTAS)", "-20 -12 -6 0 6 12", key="cb_d")
    prod_ns = c3.number_input("ns per point", 50, 2000, 250, 50, key="cb_ns")
    b1, b2 = st.columns(2)
    box_x = b1.number_input("Box X nm", 6.0, 200.0, 12.0, key="cb_x")
    box_y = b2.number_input("Box Y nm", 6.0, 200.0, 12.0, key="cb_y")
    st.code("\n".join(protocol_b_commands(out_dir, str(here), deltas,
                                          int(prod_ns), box_x, box_y)),
            language="bash")
    st.caption("These runs take hours. Start them in a terminal and come back "
               "to this page when the points are on disk.")

    st.subheader("Read the curve")
    cdir = st.text_input("Directory holding the measured points",
                         str(Path(out_dir) / "curve"), key="cb_dir")
    if not Path(cdir).is_dir():
        st.info("No such directory yet.")
        return
    try:
        pts = curve_points(cdir)
    except Exception as exc:                      # a half-written point
        st.error("Could not read the points: %s" % exc)
        return
    if not pts:
        st.info("No points under that directory yet.")
        return

    st.dataframe([{"delta": p["delta"],
                   "phospholipids upper": p["pl_upper"],
                   "phospholipids lower": p["pl_lower"],
                   "imbalance %": round(p["imbalance"], 2),
                   "sterol upper %": round(p["share"], 2),
                   "runs": p["n"],
                   "sd": None if p["sd"] is None else round(p["sd"], 2)}
                  for p in pts], hide_index=True)

    t1, t2 = st.columns(2)
    target = t1.number_input("Sterol share the run must hold (%)",
                             1.0, 99.0, 60.0, 0.5, key="cb_t")
    total = t2.number_input("Phospholipid molecules the system will hold "
                            "(0 = as measured)", 0, 100000, 0, key="cb_tot")
    sol = curve_solution(pts, float(target), int(total))
    st.caption("fit residual %.2f points rms, %.2f worst; measured imbalance "
               "%.2f%% to %.2f%%"
               % (sol["rms"], sol["worst"], sol["imbalance_range"][0],
                  sol["imbalance_range"][1]))
    if not sol.get("ok"):
        st.error(sol["reason"] + ". A target outside the measured range needs "
                 "points measured there. Extrapolating the fit returns a "
                 "number with no measurement behind it, and a leaflet "
                 "stretched far enough stops behaving like a bilayer.")
        return
    m1, m2, m3 = st.columns(3)
    m1.metric("imbalance", "%+.2f %%" % sol["imbalance"])
    m2.metric("phospholipids upper", sol["pl_upper"])
    m3.metric("phospholipids lower", sol["pl_lower"])
    if "molecules_uncertainty" in sol:
        st.caption("The scatter between runs of one build moves that imbalance "
                   "by %.2f%%, which is %d phospholipid molecules."
                   % (sol["imbalance_uncertainty"], sol["molecules_uncertainty"]))
    st.success("Build at those two phospholipid numbers, leaving the sterol "
               "numbers as they are. The run then settles at the target rather "
               "than away from it.")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        fig, ax = plt.subplots(figsize=(5.4, 3.2))
        xs = np.linspace(sol["imbalance_range"][0], sol["imbalance_range"][1], 200)
        ax.plot(xs, np.polyval(sol["coefficients"], xs), color="#2a78d6", lw=1.8)
        ax.errorbar([p["imbalance"] for p in pts], [p["share"] for p in pts],
                    yerr=[0.0 if p["sd"] is None else p["sd"] / max(p["n"], 1) ** 0.5
                          for p in pts],
                    fmt="o", color="#2a78d6", capsize=2.5)
        ax.axhline(float(target), color="#52514e", lw=0.8, ls=(0, (4, 3)))
        ax.plot([sol["imbalance"]], [float(target)], marker="o", ms=7,
                mfc="none", mec="#b5322e", mew=1.8)
        ax.set_xlabel("phospholipid imbalance (% of the total)")
        ax.set_ylabel("sterol in the upper leaflet (%)")
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        st.pyplot(fig)
    except Exception:
        pass


def settled_page():
    """Tab 2. What a finished run did with the composition it was built with."""
    import streamlit as st

    st.caption("Protocol A. Run the built system, count the sterol of each "
               "leaflet over the settled part of that run, and build again at "
               "those two numbers. The production run then keeps the "
               "composition the Methods section states.")
    here = Path(__file__).resolve().parent

    c1, c2 = st.columns(2)
    work = c1.text_input("Work directory of a built system", "", key="sa_w")
    xtc = c2.text_input("Trajectory in that directory", "prod.xtc", key="sa_x")
    prod_ns = st.number_input("ns to run before counting", 50, 2000, 200, 50,
                              key="sa_ns")
    if work:
        st.code("\n".join(protocol_a_commands(work, xtc, str(here),
                                              int(prod_ns))), language="bash")

    st.subheader("Read a measurement that is already on disk")
    jf = st.text_input("leaflet_relax.py JSON", "", key="sa_j")
    if jf and Path(jf).is_file():
        try:
            st.dataframe(settled_rows(jf), hide_index=True)
            st.caption("built is the number system.top gave the upper leaflet. "
                       "The first frame of a production run is not that number, "
                       "because the equilibration has already moved the sterol "
                       "by the time the frame is written.")
        except Exception as exc:
            st.error("Could not read that file: %s" % exc)


def main():
    import streamlit as st

    st.set_page_config(page_title="Martini 3 membrane builder", layout="wide")
    st.title("Martini 3 membrane-protein system builder")
    tabs = st.tabs(["Build a system",
                    "The composition a run keeps",
                    "The sterol asymmetry a run holds"])
    with tabs[0]:
        build_page()
    with tabs[1]:
        settled_page()
    with tabs[2]:
        curve_page()


if __name__ == "__main__":
    main()
