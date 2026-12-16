"""Hot compression of the dry-stacked BCEPQ prism, keeping the history of the fields.

Runs the calibrated non-linear prism model of examples/07_ufv_test_nonlinear.py (same mesh,
materials, joint gaps and calibrated strength) at the given temperatures and stores, for every
increment of heating and loading, the displacements, the tensile, compressive and effective
damage of the ceramic and the contact state of every joint element. The figures of the paper on
crack closure are drawn from these files (figures.py in this folder).

    python examples/fire_technology/prism_fields.py                      # 30, 600, 800 and 1000 °C
    python examples/fire_technology/prism_fields.py --temperatures 600 800 --no-closure

--no-closure switches crack closure off (CeramicDamage.crack_closure = False): a tensile crack
then never transmits compression again, the counterfactual that shows what closure contributes.

Outputs: one .npz per run in --states (2 to 4 MB each, not kept in the repository) and the
load-displacement curve and a summary line per run, as CSV, in --out.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from mef_masonry import mesh as msh, studies
from mef_masonry.parameters import Geometry, Test, CeramicDamage, FrictionJoint, LOADS_UFV_KGF, CALIBRATION_30C
from mef_masonry.thermal import Materials
from mef_masonry.nonlinear import NonlinearModel
from mef_masonry.output import save_csv

ap = argparse.ArgumentParser()
ap.add_argument("--temperatures", type=float, nargs="+", default=[30, 600, 800, 1000])
ap.add_argument("--no-closure", action="store_true", help="tensile cracks never close (counterfactual)")
ap.add_argument("--steps", type=int, default=40)
ap.add_argument("--delta_max", type=float, default=0.8, help="maximum platen displacement, mm")
ap.add_argument("--out", default=os.path.join(HERE, "..", "..", "results", "fire_technology"))
ap.add_argument("--states", default=os.path.join(HERE, "..", "..", "results", "fire_technology", "states"))
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
os.makedirs(a.states, exist_ok=True)

geo = Geometry()
M = Materials()
Pd = CeramicDamage(fc=CALIBRATION_30C["fc"], crack_closure=not a.no_closure)   # as --calibrated in script 07
Pj = FrictionJoint()                                                            # gaps of the calibrated model
m = msh.prism_mesh(geo, h=0.012, dz=0.020, t_joint=M.joint.thickness)            # default mesh of script 07
tag = "_no_closure" if a.no_closure else ""
print("Mesh:", msh.summary(m))
print(f"Ceramic: ft = {Pd.ft / 1e6:.2f} MPa, fc = {Pd.fc / 1e6:.2f} MPa, crack closure {Pd.crack_closure}; "
      f"joints: gap std {Pj.gap_std * 1e3:.3f} mm, seed {Pj.seed}", flush=True)

rows = []
for T_target in a.temperatures:
    t0 = time.time()
    print(f"\nTest at {T_target:.0f} °C{' without crack closure' if a.no_closure else ''}", flush=True)
    fields = studies.heating_fields(m, M, Test(T_target=T_target)) if T_target > M.ceramic.T_ref + 1 else None
    # the same steps as studies.nonlinear_test, with the states of every increment recorded
    mod = NonlinearModel(m, M, Pd, Pj, verbose=True)
    mod.tol_u, mod.tol_d = 1e-4, 5e-3
    mod.set_extensometer(geo.prism_height / 3, 2 * geo.prism_height / 3)
    mod.instantaneous = []
    contact = []
    record = mod._record

    def record_with_joints(phase, label, load, it, conv, _record=record, _mod=mod, _c=contact):
        p = _record(phase, label, load, it, conv)
        _c.append(np.packbits(_mod._en_j < -_mod.eg))      # joint elements in contact (as in Step.contact)
        return p

    mod._record = record_with_joints
    if fields is None:
        fields = {0.0: np.full(m.n_nodes, M.ceramic.T_ref)}
    mod.heat(fields)
    deltas, loads = mod.apply_load(a.delta_max / 1000, a.steps)

    inst = mod.instantaneous
    hist = mod.history
    i_pk = int(np.argmax(loads))
    vc = mod.vol[mod.ic]
    frac_heat = float(vc[mod.d_heating > 0.5].sum() / vc.sum())
    P_exp = LOADS_UFV_KGF.get(int(T_target), np.nan) * 9.80665
    heat_T = [s["T"] for s in inst if s["T"] is not None]
    name = f"prism_{int(T_target)}C{tag}"
    np.savez_compressed(
        os.path.join(a.states, name + ".npz"),
        xyz=m.xyz.astype(np.float32), conn3=m.conn3.astype(np.int32), mat=m.mat.astype(np.int8),
        layer=np.asarray(m.layer, np.int16), id_glob=mod.id_glob.astype(np.int32),
        ic=mod.ic.astype(np.int32), ij=mod.ij.astype(np.int32), bed=mod.bed, gap_mm=(mod.gap * 1e3).astype(np.float32),
        vol_ceramic=vc.astype(np.float32), d_heating=mod.d_heating.astype(np.float16),
        phase=np.array([s["phase"] for s in inst]), label=np.array([s["label"] for s in inst]),
        load_N=np.array([s["load_N"] for s in inst]),
        converged=np.array([p.converged for p in hist]), iterations=np.array([p.iterations for p in hist]),
        contact_fraction=np.array([p.contact for p in hist]),
        middle_third_strain=np.array([p.eps_ext for p in hist]),
        u_mm=np.stack([s["u"].reshape(-1, 3) * 1e3 for s in inst]).astype(np.float16),
        dt=np.stack([s["dt"] for s in inst]).astype(np.float16),
        dc=np.stack([s["dc"] for s in inst]).astype(np.float16),
        d=np.stack([s["d"] for s in inst]).astype(np.float16),
        T_heating=np.stack(heat_T).astype(np.float32) if heat_T else np.zeros((0, m.n_nodes), np.float32),
        joint_contact=np.stack(contact),
        T_target=T_target, crack_closure=Pd.crack_closure, fc=Pd.fc, ft=Pd.ft, gap_std=Pj.gap_std, seed=Pj.seed,
    )
    load_hist = [p for p in hist if p.phase == "load"]
    save_csv(os.path.join(a.out, f"load_displacement_{name}.csv"),
             [[f"{p.label * 1e3:.4f}", f"{p.load_N / 1e3:.3f}", f"{-p.eps_ext * 1e3:.4f}", f"{100 * p.contact:.1f}",
               f"{100 * p.damaged_vol:.2f}", int(p.converged)] for p in load_hist],
             ["delta_mm", "load_kN", "middle_third_strain_permil", "joint_contact_pct", "ceramic_d_above_0.5_pct",
              "converged"])
    rows.append([int(T_target), int(Pd.crack_closure), f"{loads[i_pk] / 1e3:.2f}", f"{P_exp / 1e3:.1f}",
                 f"{(loads[i_pk] / P_exp - 1) * 100:+.1f}", f"{deltas[i_pk] * 1e3:.3f}", f"{100 * frac_heat:.2f}",
                 sum(1 for p in load_hist if not p.converged), len(inst), f"{time.time() - t0:.0f}"])
    print(f"  peak {loads[i_pk] / 1e3:.2f} kN at {deltas[i_pk] * 1e3:.3f} mm (test {P_exp / 1e3:.1f} kN); "
          f"ceramic with d > 0.5 after heating {100 * frac_heat:.2f}%; {len(inst)} increments kept "
          f"({time.time() - t0:.0f} s)", flush=True)

save_csv(os.path.join(a.out, f"summary{tag}_{'_'.join(str(int(t)) for t in a.temperatures)}.csv"), rows,
         ["T_target_C", "crack_closure", "peak_model_kN", "peak_test_kN", "difference_pct", "delta_at_peak_mm",
          "ceramic_d_above_0.5_after_heating_pct", "increments_not_converged", "increments_kept", "time_s"])
