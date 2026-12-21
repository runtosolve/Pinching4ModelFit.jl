#!/usr/bin/env python
"""Reference responses of the official OpenSees Pinching4 material (openseespy) for the package tests.

The material is the OpenSees wiki example (https://opensees.berkeley.edu/wiki/index.php/Pinching4_Material, RCyclicPinch.tcl):
envelope (0.0001, 2.0) (0.0055, 6.0) (0.0188, 7.0) (0.0189, 0.2), rDisp 0.5, rForce 0.25, uForce 0.05,
gammaK 1.0 0.2 0.3 0.2 0.9, gammaD 0.5 0.5 2.0 2.0 0.5, gammaF 1.0 0.0 1.0 1.0 0.9, gammaE 10.
Cases: the example's peak points with one cycle each, damage type "energy" (as in the example) and "cycle";
and the same pinching and damage values on an envelope that softens after its second point, cycled past the peak.
Writes <case>.csv (displacement, force) and cases.json.   python opensees_reference.py
"""
import json
import numpy as np
import openseespy.opensees as ops

def cyclic(amps, step, cycles_each=1):
    pts, cur = [0.0], 0.0
    for a in amps:
        for _ in range(cycles_each):
            for tgt in (a, -a, 0.0):
                n = max(1, int(round(abs(tgt - cur) / step)))
                pts.extend(np.linspace(cur, tgt, n + 1)[1:].tolist()); cur = tgt
    return np.array(pts)

def run(disp, vals, dmg):
    ops.wipe(); ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
    ops.uniaxialMaterial("Pinching4", 1, *vals, dmg)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1); ops.load(2, 1.0)
    ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 1000); ops.algorithm("Newton")
    f = np.zeros(len(disp)); prev = 0.0; last = 0.0; nfail = 0
    for i, target in enumerate(disp):
        incr = target - prev
        if abs(incr) > 1.0e-16:
            ops.integrator("DisplacementControl", 2, 1, incr); ops.analysis("Static")
            if ops.analyze(1) != 0:
                ops.algorithm("ModifiedNewton"); ok = ops.analyze(1); ops.algorithm("Newton"); nfail += ok != 0
            r = ops.eleResponse(1, "material", 1, "stress"); last = float(r[0]) if isinstance(r, (list, tuple)) else float(r)
        f[i] = last; prev = target
    return f, nfail

def vals(env, pinch=(0.5, 0.25, 0.05), gK=(1.0, 0.2, 0.3, 0.2, 0.9), gD=(0.5, 0.5, 2.0, 2.0, 0.5), gF=(1.0, 0.0, 1.0, 1.0, 0.9), gE=10.0):
    pos = [x for d, s in env for x in (s, d)]; neg = [-x for x in pos]
    return pos + neg + list(pinch) + list(pinch) + list(gK) + list(gD) + list(gF) + [gE]

wiki_env = [(0.0001, 2.0), (0.0055, 6.0), (0.0188, 7.0), (0.0189, 0.2)]
soft_env = [(0.0005, 2.4), (0.0055, 6.0), (0.0120, 4.5), (0.0300, 1.5)]
wiki_peaks = [0.0001, 0.001, 0.002, 0.003, 0.005, 0.006, 0.007, 0.009, 0.01, 0.011, 0.012, 0.013]
soft_peaks = [0.0005, 0.001, 0.002, 0.003, 0.0045, 0.006, 0.008, 0.010, 0.013, 0.016, 0.020, 0.025]
cases = [("wiki_energy", vals(wiki_env), "energy", cyclic(wiki_peaks, 2.0e-5)),
         ("wiki_cycle", vals(wiki_env), "cycle", cyclic(wiki_peaks, 2.0e-5)),
         ("softening_cycle", vals(soft_env, gK=(0.0, 0.0, 1.0, 1.0, 0.0), gD=(0.1, 0.2, 1.0, 1.0, 0.3), gF=(0.5, 0.0, 1.0, 1.0, 0.3), gE=10.0), "cycle", cyclic(soft_peaks, 2.5e-5, cycles_each=2))]
manifest = []
for name, v, dmg, d in cases:
    f, nfail = run(d, v, dmg)
    np.savetxt(name + ".csv", np.column_stack([d, f]), delimiter=",", header="displacement,force", comments="", fmt="%.12g")
    manifest.append({"name": name, "dmgtype": dmg, "params": v, "points": len(d), "failed_steps": int(nfail), "peak_force": float(np.max(np.abs(f)))})
    print(name, len(d), "points, failed steps", nfail, "peak", float(np.max(np.abs(f))))
json.dump({"openseespy_version": ops.version(), "cases": manifest}, open("cases.json", "w"), indent=1)
