# SPDX-License-Identifier: MPL-2.0
# Copyright (C) 2021- The MultiPie developers
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""
Tests for SAMB figures (samb_figure), with a recording stand-in of QtDraw.
"""

import os
import sys
import types

import numpy as np
import pytest
import sympy as sp

from multipie import MaterialModel
from multipie.core.cmd import create_model
from multipie.util.util_samb_figure import lobe_directions, select_samb_figure, samb_figure_type, _polar_color

MODEL = {
    "model": "sq",
    "group": 123,
    "cell": {"a": 1.0, "c": 3.0},
    "site": {"A": ("[0,0,0]", ["s", "p"])},
    "bond": [("A", "A", [1, 2])],
    "pdf": {"create": False},
    "qtdraw": {"create": False},
}


# ==================================================
@pytest.fixture
def model(tmp_path, monkeypatch):
    """
    Model with a recording QtDraw: files[name] = [(method, args, kwargs)].
    """
    files = {}

    class Recorder:
        def __init__(self):
            self.calls = []

        def save(self, filename):
            files[os.path.basename(filename)] = self.calls
            self.calls = []

        def __getattr__(self, method):
            return lambda *args, **kwargs: self.calls.append((method, args, kwargs))

    def create_qtdraw_file(filename, callback):
        recorder = Recorder()
        callback(recorder)
        recorder.save(filename)

    qtdraw = types.ModuleType("qtdraw")
    qtdraw.create_qtdraw_file = create_qtdraw_file
    monkeypatch.setitem(sys.modules, "qtdraw", qtdraw)
    monkeypatch.setattr("multipie.core.material_model.check_qtdraw", lambda: True)

    create_model(dict(MODEL), topdir=str(tmp_path))
    mm = MaterialModel(topdir=str(tmp_path))
    mm.load("sq")
    mm["qtdraw_prop"]["create"] = True
    return mm, files, tmp_path


# ==================================================
def test_samb_figure_list(model):
    mm, files, tmp_path = model
    mm.save_samb_qtdraw(["x1", "y1", "z1", "z1"])
    assert sorted(files) == ["sq_x1.qtdw", "sq_y1.qtdw", "sq_z1.qtdw"]
    assert sorted(os.listdir(tmp_path / "sq" / "samb")) == []  # files are written by QtDraw (recorded here).
    for calls in files.values():
        assert not any(m in ("add_text2d",) for m, _, _ in calls)


# ==================================================
def test_samb_figure_true(model):
    mm, files, _ = model
    mm.save_samb_qtdraw(True)
    names = {f[3:-5] for f in files}  # sq_<tag>.qtdw.
    assert {t for t in names if t[0] == "x"} == set(mm["atomic_id"])
    assert {t for t in names if t[0] == "z"} == set(mm["combined_id"])  # neighbors 1, 2 < max_neighbor.
    assert not any(f.endswith("_def.qtdw") for f in files)
    wps = {mm["wyckoff"][sb] for sb in mm["wyckoff"]}
    assert {t for t in names if t[0] == "y"} == {yn for yn, (wp, _, _) in mm["cluster_id"].items() if wp in wps}


# ==================================================
def test_samb_figure_false(model):
    mm, files, tmp_path = model
    mm.save_samb_qtdraw(False)
    assert files == {}
    assert not os.path.exists(tmp_path / "sq" / "samb")


# ==================================================
@pytest.mark.parametrize("bad", ["z1", ["q1"], ["z"], ["z100000"], [1]])
def test_samb_figure_invalid(model, bad):
    mm, files, tmp_path = model
    with pytest.raises(ValueError):
        mm.save_samb_qtdraw(bad)
    assert not os.path.exists(tmp_path / "sq" / "samb")


# ==================================================
def test_cluster_samb_drawn_as_q0(model):
    # a cluster SAMB is drawn as a combined SAMB with the atomic Q0 (spheres of one sign), except an antisymmetric
    # (T, M) bond cluster, drawn as arrows along the bonds whose directions follow the sign of Im(Y).
    mm, files, _ = model
    tags = list(mm["cluster_id"])
    mm.save_samb_qtdraw(tags)
    n_flow = 0
    for tag in tags:
        wp, ckey, comp = mm["cluster_id"][tag]
        calls = files[f"sq_{tag}.qtdw"]
        orbitals = [kw for m, _, kw in calls if m == "add_orbital"]
        vectors = [kw for m, _, kw in calls if m == "add_vector"]
        if "@" in wp and ckey[0] in "TM":
            n_flow += 1
            assert not orbitals and vectors
            sb = next(s for s, w in mm["wyckoff"].items() if w == wp)
            Y = np.array(mm["cluster_samb"][wp][ckey][0][comp]).reshape(-1)
            w = [float(sp.im(sp.sympify(v))) for v in Y]
            bonds = [b for b, wi in zip(mm["bond"]["cell"][sb], w) if abs(wi) > 1e-8]
            for b, wi, kw in zip(bonds, [wi for wi in w if abs(wi) > 1e-8], vectors):
                assert np.allclose(kw["direction"], np.sign(wi) * np.asarray(b.vector, dtype=float))
                assert np.isclose(-kw["length"], 0.7 * abs(wi) / max(abs(x) for x in w))
                assert kw["color"] == "crimson"  # each arrow is a T, whatever the type of the cluster.
        else:
            assert orbitals and all(kw["color"] in ("mediumaquamarine", "burlywood") for kw in orbitals)  # one sign.
            assert all(sp.sympify(kw["shape"]).is_constant() for kw in orbitals)
            assert not vectors
    assert n_flow > 0


# ==================================================
def test_axial_atomic_samb_arrows(model):
    # an axial atomic SAMB (G or M) has translucent lobes and arrows; a polar one has colored lobes only.
    mm, files, _ = model
    tags = {X: next((t for t, (_, key, _) in mm["atomic_id"].items() if key[0] == X), None) for X in "QGTM"}
    mm.save_samb_qtdraw([t for t in tags.values() if t is not None])
    for X, tag in tags.items():
        if tag is None:
            continue
        methods = [m for m, _, _ in files[f"sq_{tag}.qtdw"]]
        assert ("add_vector" in methods) == (X in "GM")


# ==================================================
def test_samb_figure_type():
    assert [samb_figure_type(t) for t in ["x1", "y20", "z300"]] == ["atomic", "cluster", "combined"]
    for bad in ["w1", "z", "zz1", 3]:
        with pytest.raises(ValueError):
            samb_figure_type(bad)


# ==================================================
def test_lobe_directions():
    # dipole z: two tips, +z (f > 0) and -z (f < 0); constant: six directions with the same sign.
    tips = lobe_directions(sp.Symbol("z", real=True))
    assert len(tips) == 2
    assert all(np.allclose(np.abs(d), [0, 0, 1], atol=0.05) and np.sign(f) == np.sign(d[2]) for d, f in tips)
    tips = lobe_directions(sp.S(-1))
    assert len(tips) == 6 and all(f == -1 for _, f in tips)


# ==================================================
def test_polar_color_one_sign():
    # a lobe of one sign is colored uniformly by the middle color of its sign (QtDraw does not use a symmetric range).
    z = sp.Symbol("z", real=True)
    pts = np.array([[0, 0, 1.0], [0, 0, -1.0]])
    assert _polar_color("Q", z, np.array([1.0, -1.0])) == ("BrBG", "z")
    assert _polar_color("Q", 1 + z / 2, np.array([1.5, 0.5])) == ("mediumaquamarine", "1")
    assert _polar_color("Q", -1 - z / 2, np.array([-1.5, -0.5])) == ("burlywood", "1")
    assert _polar_color("T", sp.S(1), np.array([1.0, 1.0])) == ("darksalmon", "1")


# ==================================================
def test_samb_figure_unformatted(model, monkeypatch):
    # with QtDraw 3.4.2 or later ("formatted"), all the files are saved without formatting.
    mm, files, _ = model
    flags = []

    class Recorder:
        def save(self, filename, formatted=True):
            flags.append((os.path.basename(filename), formatted))

        def __getattr__(self, method):
            return lambda *args, **kwargs: None

    def create_qtdraw_file(filename, callback, formatted=True):
        recorder = Recorder()
        callback(recorder)
        recorder.save(filename, formatted)

    monkeypatch.setattr(sys.modules["qtdraw"], "create_qtdraw_file", create_qtdraw_file)
    mm.save_samb_qtdraw(["y1", "z1", "z2"])
    assert flags == [("sq_y1.qtdw", False), ("sq_z1.qtdw", False), ("sq_z2.qtdw", False)]


# ==================================================
def test_samb_figure_true_max_neighbor(model):
    # with max_neighbor = 2, the SAMBs of the 2nd-neighbor bonds are not drawn.
    mm, files, _ = model
    mm["qtdraw_prop"]["max_neighbor"] = 2
    tags = select_samb_figure(mm, True)
    wp2 = {w for sb, w in mm["wyckoff"].items() if ";" in sb and int(sb.split("_")[1]) == 2}
    wp1 = {w for sb, w in mm["wyckoff"].items() if ";" not in sb or int(sb.split("_")[1]) == 1}
    y2 = {yn for yn, (wp, _, _) in mm["cluster_id"].items() if wp in wp2 - wp1}
    z2 = {zn for zn, (_, u, _, _) in mm["combined_id"].items() if u.neighbor == 2}
    assert y2 and z2
    assert not (set(tags) & (y2 | z2))
    assert {t for t in tags if t[0] == "z"} == set(mm["combined_id"]) - z2


# ==================================================
def test_samb_figure_png(model, monkeypatch):
    # PNG files are saved only with png=True, with the name of the QtDraw file.
    mm, files, tmp_path = model
    saved = []
    monkeypatch.setattr("multipie.core.material_model.save_samb_png", lambda qtdraw, filename, view: saved.append(filename))
    mm.save_samb_qtdraw(["x1", "z1"])
    assert saved == []
    mm.save_samb_qtdraw(["x1", "z1"], png=True)
    assert [os.path.basename(f) for f in saved] == ["sq_x1.png", "sq_z1.png"]
    assert all(os.path.dirname(f) == str(tmp_path / "sq" / "samb") for f in saved)


# ==================================================
def test_samb_figure_png_failure(model, monkeypatch, caplog):
    # a failure of the off-screen rendering skips the PNG with a warning.
    mm, files, _ = model

    def fail(*args):
        raise RuntimeError("no OpenGL")

    monkeypatch.setattr("multipie.core.material_model.save_samb_png", fail)
    mm.save_samb_qtdraw(["x1"], png=True)
    assert "sq_x1.qtdw" in files
    assert "skip PNG of x1: no OpenGL" in caplog.text


# ==================================================
def test_combined_antisymmetric_bond(model, monkeypatch):
    # antisymmetric bond in a combined SAMB: lobes of the atomic part with red arrows (T) along the bonds; with the
    # atomic Q0 (substituted here, as the model has none), the same drawing as the cluster SAMB.
    mm, files, _ = model
    zn = next(z for z in mm["combined_id"] if all(c[0] in "TM" for _, _, _, c, _ in mm.Z(z)[0]))
    mm.save_samb_qtdraw([zn])
    calls = files[f"sq_{zn}.qtdw"]
    arrows = [kw for m, _, kw in calls if m == "add_vector" and kw["color"] == "crimson"]
    assert arrows and all(kw["length"] == -0.7 for kw in arrows)
    assert [kw for m, _, kw in calls if m == "add_orbital"]

    q0 = next(key for _, key, _ in mm["atomic_id"].values() if key[0] == "Q" and key[1] == 0)
    lc, sym, s = mm.Z(zn)
    lc_q0 = [(cg, q0, 0, ckey, ccomp) for cg, _, _, ckey, ccomp in lc]
    monkeypatch.setattr(mm, "Z", lambda tag: (lc_q0, sym, s))
    mm.save_samb_qtdraw([zn])
    calls = files[f"sq_{zn}.qtdw"]
    arrows = [kw for m, _, kw in calls if m == "add_vector"]
    assert arrows and all(kw["color"] == "crimson" for kw in arrows)
    assert max(-kw["length"] for kw in arrows) == pytest.approx(0.7)
    assert not [kw for m, _, kw in calls if m == "add_orbital"]
