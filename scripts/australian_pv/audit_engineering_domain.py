"""Independent sampled-carrier validation of the declared engineering domain.

The reference JSON comes from Julia; this oracle builds its own LCL circuit in
phase coordinates (floating star for three legs, star on the neutral for four
legs), its own triangular carrier, a zero-order-hold discretisation and the
periodic solution by a discrete Fourier solve. It does not import PowerOptLab.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
DECLARED_DOMAIN = dict(p_W=[0., 1200., 10000.], q_var=[-4000., 0., 4000.],
    negative_sequence_A=[0., 1.5], sequence_angle_rad=[0., 2*math.pi/3, 4*math.pi/3],
    modulation_fraction=[.3, .7, .98], carrier_line_angle_rad=[0., math.pi/3, 2*math.pi/3],
    voltage_negative_sequence_fraction=.02, four_leg_zero_sequence_A=.15,
    sampled_steps=[8192, 16384], reference_steps=16384,
    event_rms_tolerance_A=.005, event_dc_tolerance_V=.01)
# CSIRO three-phase residential design (topologies A and C).
DECLARED_HARDWARE = dict(s_max=10000., v_nom=230., v_dc=850., v_dc_max=900., v_dc_min=800.,
    f_sw=8000., dead_time=0.7e-6, modulation="sinusoidal", c_dc=40e-6, c_dc_four_leg=220e-6,
    l_conv=4.336e-3, r_conv=.155, l_grid=1.4e-3, r_grid=.05, c_filter=9.945e-6, r_damping=3.49,
    l_neutral=1.8e-3, r_neutral=.064, phase_peak_A=25.)
BOUND_KEYS = ("phase_rms_bound_A", "phase_peak_bound_A", "grid_rms_bound_A", "grid_peak_bound_A",
              "neutral_rms_bound_A", "neutral_peak_bound_A")
ENVELOPE_KEYS = dict(phase_rms_bound_A="converter_rms_A", phase_peak_bound_A="phase_peak_A",
    grid_rms_bound_A="grid_rms_A", grid_peak_bound_A="grid_peak_A",
    neutral_rms_bound_A="neutral_rms_A", neutral_peak_bound_A="neutral_peak_A")


def expm(M):
    """Scaling-and-squaring Taylor exponential for the small ZOH matrices."""
    scale = max(0, int(math.ceil(math.log2(max(np.abs(M).sum(axis=1).max(), 1e-300))))+1)
    A = M/2**scale
    E = np.eye(len(M))
    term = np.eye(len(M))
    for k in range(1, 20):
        term = term@A/k
        E = E+term
    for _ in range(scale):
        E = E@E
    return E


def lcl_state_space(hw, four):
    """dx/dt = A x + B v_pole for x = (converter i, grid i, capacitor v), phase coordinates."""
    L1, R1, L2, R2 = hw["l_conv"], hw["r_conv"], hw["l_grid"], hw["r_grid"]
    C, Rd = hw["c_filter"], hw["r_damping"]
    I3, Z3 = np.eye(3), np.zeros((3, 3))
    if four:
        # Loop pole k -> L1 -> capacitor -> star = neutral node <- Ln <- pole n:
        # (L1 I + Ln 11') di1/dt = v_k - v_n - (R1 I + Rn 11') i1 - Rd ic - vc.
        Ln, Rn = hw["l_neutral"], hw["r_neutral"]
        Minv = np.linalg.inv(L1*I3+Ln*np.ones((3, 3)))
        Rs = R1*I3+Rn*np.ones((3, 3))
        drive = Minv@np.column_stack((I3, -np.ones(3)))
        P = I3
    else:
        # Floating star and three-wire grid: every loop equation is taken
        # between phases, so only the zero-sum projection P is observable.
        Minv = I3/L1
        Rs = R1*I3
        P = I3-np.ones((3, 3))/3
        drive = Minv@P
    A = np.block([[Minv@P@(-Rs-Rd*I3), Minv@P@(Rd*I3), -Minv@P],
                  [P@(Rd*I3)/L2, P@(-(R2+Rd)*I3)/L2, P/L2],
                  [I3/C, -I3/C, Z3]])
    B = np.vstack((drive, np.zeros((6, drive.shape[1]))))
    return A, B


def sampled_carrier(ref, hw, plant, n):
    four = ref["topology"] == "FOUR_LEG"
    period = 1/plant["f_sw_Hz"]
    dt = period/n
    A, B = lcl_state_space(hw, four)
    m, legs = A.shape[0], B.shape[1]
    aug = np.zeros((m+legs, m+legs))
    aug[:m, :m], aug[:m, m:] = A*dt, B*dt
    E = expm(aug)
    Phi, Gam = E[:m, :m], E[:m, m:]
    tau = (np.arange(n)+.5)/n
    carrier = np.where(tau < .5, -1+4*tau, 3-4*tau)
    duty = np.array(ref["duties"])
    gates = (2*duty[:, None]-1 >= carrier).astype(float)
    # Bridge at the envelope's v_dc_max; sampling-only mean error removed (the
    # analytical PWM forcing has exactly zero carrier mean).
    u = plant["v_dc_max_V"]*(gates-duty[:, None])
    u -= u.mean(axis=1, keepdims=True)
    # Periodic ZOH solution x[j+1] = Phi x[j] + Gam u[j], per DFT harmonic.
    U = np.fft.fft(Gam@u, axis=1)
    z = np.exp(2j*math.pi*np.arange(n)/n)
    X = np.zeros((m, n), complex)
    system = z[1:, None, None]*np.eye(m)[None]-Phi[None]
    X[:, 1:] = np.linalg.solve(system, U[:, 1:].T[..., None])[..., 0].T
    x = np.real(np.fft.ifft(X, axis=1))
    closure = float(np.max(np.abs(np.roll(x, -1, axis=1)-Phi@x-Gam@u)))
    x -= x.mean(axis=1, keepdims=True)
    conv, grid, cap = x[:3], x[3:6], x[6:]
    neutral = -conv.sum(axis=0) if four else np.zeros(n)
    frozen = np.array(ref["frozen_leg_current_A"])
    frozen_dc = (gates*frozen[:, None]).sum(axis=0)
    frozen_dc -= frozen_dc.mean()
    frozen_voltage = -dt/plant["c_dc_F"]*(np.cumsum(frozen_dc)-frozen_dc/2)
    frozen_voltage -= frozen_voltage.mean()
    legs_ripple = np.vstack((conv, neutral)) if four else conv
    bridge = (gates*(frozen[:, None]+legs_ripple)).sum(axis=0)
    bridge -= bridge.mean()
    charge = -dt/plant["c_dc_F"]*(np.cumsum(bridge)-bridge/2)
    charge -= charge.mean()
    rms = lambda w: np.sqrt(np.mean(w**2, axis=-1))
    peak = lambda w: np.max(np.abs(w), axis=-1)
    return dict(phase_rms=rms(conv), phase_peak=peak(conv), grid_rms=rms(grid), grid_peak=peak(grid),
                neutral_rms=float(rms(neutral)), neutral_peak=float(peak(neutral)),
                three_wire_kcl=float(max(peak(conv.sum(axis=0)), peak(grid.sum(axis=0)))) if not four else 0.,
                frozen_dc_min=float(frozen_voltage.min()), frozen_dc_max=float(frozen_voltage.max()),
                coupled_dc_peak=float(np.max(np.abs(charge))), closure=closure)


def audit(inputs, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(dict(accepted=False, reason="AUDIT_INCOMPLETE"))+"\n")
    checks = 0
    def require(test, message):
        nonlocal checks
        checks += 1
        if not test:
            raise ValueError(message)
    try:
        env = json.loads(inputs.read_text())
        for file, digest in env["source_sha256"].items():
            require(hashlib.sha256((REPO/file).read_bytes()).hexdigest() == digest, f"stale source: {file}")
        d = env["domain"]
        require(d == DECLARED_DOMAIN, "operating domain or comparison bands changed")
        keys = ("p_W", "q_var", "negative_sequence_A", "sequence_angle_rad", "modulation_fraction", "carrier_line_angle_rad")
        plan = set(itertools.product(("THREE_LEG", "FOUR_LEG"), *(d[k] for k in keys)))
        actual = {(r["topology"], r["p_W"], r["q_var"], r["i2_A"], r["sequence_angle_rad"],
                   r["modulation_fraction"], r["carrier_line_angle_rad"]) for r in env["cases"]}
        require(actual == plan and len(actual) == len(env["cases"]), "missing or duplicated operating-domain case")
        require({r["id"] for r in env["cases"]} == set(range(1, len(plan)+1)), "invalid case IDs")
        require(not env["sizing_changed"], "sizing changed")
        hw = env["hardware"]
        require(all(hw.get(k) == v for k, v in DECLARED_HARDWARE.items()), "unexpected hardware")
        plants, envelopes = env["plants"], env["envelopes"]
        require(set(plants) == set(envelopes) == {"THREE_LEG", "FOUR_LEG"}, "plant coverage")
        for name, plant in plants.items():
            require(plant["v_dc_V"] == hw["v_dc"] and plant["f_sw_Hz"] == hw["f_sw"] and
                    plant["v_dc_max_V"] == env["operating_limits"]["dc_max_V"] == hw["v_dc_max"] and
                    plant["c_dc_F"] == (hw["c_dc_four_leg"] if name == "FOUR_LEG" else hw["c_dc"]) and
                    abs(plant["m_max"]-(1-2*hw["dead_time"]*hw["f_sw"])) < 1e-12 and
                    plant["modulation"] == "sinusoidal" and
                    plant["c_filter_star"] == ("neutral" if name == "FOUR_LEG" else "floating"),
                    f"{name}: unexpected plant")
            env_bounds = envelopes[name]
            require(all(np.all(np.asarray(env_bounds[k]) > 0) for k in ("converter_rms_A", "phase_peak_A",
                    "grid_rms_A", "grid_peak_A")) and
                    (env_bounds["neutral_peak_A"] > 0 if name == "FOUR_LEG" else
                     max(env_bounds["neutral_peak_A"], env_bounds["neutral_rms_A"]) < 1e-6),
                    f"{name}: degenerate envelope")
        records = []
        a = complex(-.5, math.sqrt(3)/2)
        for ref in env["cases"]:
            ident = ref["id"]
            four = ref["topology"] == "FOUR_LEG"
            plant = plants[ref["topology"]]
            u = np.array([complex(*z) for z in ref["converter_voltage"]])
            i = np.array([complex(*z) for z in ref["converter_current"]])
            require(abs(np.dot(u, i.conj())-complex(ref["p_W"], ref["q_var"])) < 1e-8, f"{ident}: P/Q declaration")
            require(abs(abs((i[0]+a*a*i[1]+a*i[2])/3)-ref["i2_A"]) < 1e-10, f"{ident}: I2 declaration")
            require(abs(abs(i.sum()/3)-(d["four_leg_zero_sequence_A"] if four else 0.)) < 1e-10, f"{ident}: I0 declaration")
            # Sinusoidal hull: |pole| <= m*v_dc/2 in peak; three legs drop the zero sequence.
            pole = u if four else u-u.mean()
            rail = 2*math.sqrt(2)*max(abs(pole))
            require(abs(rail/(plant["v_dc_V"]*plant["m_max"])-ref["modulation_fraction"]) < 1e-12, f"{ident}: modulation declaration")
            instantaneous = math.sqrt(2)*np.real(u*np.exp(1j*ref["carrier_line_angle_rad"]))
            if four:
                duties = np.append(.5+instantaneous/plant["v_dc_V"], .5)
            else:
                duties = .5+(instantaneous-instantaneous.mean())/plant["v_dc_V"]
            require(np.max(np.abs(duties-ref["duties"])) < 1e-12 and np.all((duties >= 0)&(duties <= 1)), f"{ident}: clipped/inconsistent gates")
            fund = math.sqrt(2)*np.real(i*np.exp(1j*ref["carrier_line_angle_rad"]))
            legs = np.append(fund, -fund.sum()) if four else fund
            require(np.max(np.abs(legs-ref["frozen_leg_current_A"])) < 1e-12, f"{ident}: frozen leg currents")
            require(bool(ref["failed_engineering_checks"]) != ref["engineering_limits_passed"], f"{ident}: engineering failure retention")
            for key in BOUND_KEYS:
                require(np.max(np.abs(np.asarray(ref[key])-np.asarray(envelopes[ref["topology"]][ENVELOPE_KEYS[key]]))) == 0,
                        f"{ident}: {key} differs from the plant envelope")
            # DC reserve arithmetic, from the declared AC peak bounds.
            frozen_bound = math.sqrt(2)*(np.abs(i).sum()+(abs(i.sum()) if four else 0.))/(8*plant["f_sw_Hz"]*plant["c_dc_F"])
            variation = (np.sum(ref["phase_peak_bound_A"])+ref["neutral_peak_bound_A"])/(4*plant["f_sw_Hz"]*plant["c_dc_F"])
            for key, value in (("dc_frozen_bound_V", frozen_bound), ("dc_ac_variation_bound_V", variation),
                               ("dc_voltage_bound_V", frozen_bound+variation)):
                require(abs(value-ref[key]) < 1e-10, f"{ident}: incorrect analytical {key}")
            meshes = [sampled_carrier(ref, hw, plant, n) for n in d["sampled_steps"]]
            coarse, fine = meshes[-2:]
            reference_error = max(np.max(np.abs(fine["phase_rms"]-ref["reference_converter_rms_A"])),
                                  np.max(np.abs(fine["grid_rms"]-ref["reference_grid_rms_A"])),
                                  np.max(np.abs(fine["phase_peak"]-ref["reference_converter_peak_A"])),
                                  np.max(np.abs(fine["grid_peak"]-ref["reference_grid_peak_A"])),
                                  abs(fine["neutral_peak"]-ref["reference_neutral_peak_A"]))
            dc_error = max(abs(fine["frozen_dc_min"]-ref["event_dc_min_V"]), abs(fine["frozen_dc_max"]-ref["event_dc_max_V"]))
            require(reference_error <= d["event_rms_tolerance_A"], f"{ident}: Julia/Python LCL carrier disagreement {reference_error}")
            require(dc_error <= d["event_dc_tolerance_V"], f"{ident}: event/sample DC disagreement {dc_error}")
            require(ref["reference_closure"] < 1e-9, f"{ident}: Julia periodic closure")
            for sample in meshes:
                require(np.all(sample["phase_rms"] <= np.array(ref["phase_rms_bound_A"])+1e-6), f"{ident}: converter RMS envelope")
                require(np.all(sample["phase_peak"] <= np.array(ref["phase_peak_bound_A"])+1e-6), f"{ident}: converter peak envelope")
                require(np.all(sample["grid_rms"] <= np.array(ref["grid_rms_bound_A"])+1e-6), f"{ident}: grid RMS envelope")
                require(np.all(sample["grid_peak"] <= np.array(ref["grid_peak_bound_A"])+1e-6), f"{ident}: grid peak envelope")
                require(sample["neutral_rms"] <= ref["neutral_rms_bound_A"]+1e-6, f"{ident}: neutral RMS envelope")
                require(sample["neutral_peak"] <= ref["neutral_peak_bound_A"]+1e-6, f"{ident}: neutral peak envelope")
                require(sample["coupled_dc_peak"] <= ref["dc_voltage_bound_V"]+1e-6, f"{ident}: coupled charge envelope")
                require(sample["three_wire_kcl"] < 1e-9, f"{ident}: three-wire KCL")
                require(sample["closure"] < 1e-9, f"{ident}: periodic closure")
            mesh_error = max(np.max(np.abs(fine["phase_rms"]-coarse["phase_rms"])),
                             np.max(np.abs(fine["grid_rms"]-coarse["grid_rms"])))
            dc_mesh_error = abs(fine["coupled_dc_peak"]-coarse["coupled_dc_peak"])
            require(mesh_error <= d["event_rms_tolerance_A"], f"{ident}: AC mesh convergence")
            require(dc_mesh_error <= d["event_dc_tolerance_V"], f"{ident}: DC mesh convergence")
            ratio = lambda x, b: float(np.max(np.asarray(x)/np.asarray(b)))
            records.append(dict(id=ident, topology=ref["topology"], engineering_limits_passed=ref["engineering_limits_passed"],
                failed_engineering_checks=ref["failed_engineering_checks"], reference_error_A=float(reference_error),
                event_dc_error_V=dc_error, mesh_rms_error_A=float(mesh_error), mesh_dc_error_V=dc_mesh_error,
                coupled_dc_peak_V=fine["coupled_dc_peak"], dc_bound_V=ref["dc_voltage_bound_V"],
                maximum_phase_rms_A=float(max(fine["phase_rms"])), maximum_phase_peak_A=float(max(fine["phase_peak"])),
                maximum_grid_rms_A=float(max(fine["grid_rms"])), maximum_grid_peak_A=float(max(fine["grid_peak"])),
                neutral_rms_A=fine["neutral_rms"], neutral_peak_A=fine["neutral_peak"],
                converter_rms_tightness=ratio(fine["phase_rms"], ref["phase_rms_bound_A"]),
                converter_peak_tightness=ratio(fine["phase_peak"], ref["phase_peak_bound_A"]),
                grid_rms_tightness=ratio(fine["grid_rms"], ref["grid_rms_bound_A"]),
                grid_peak_tightness=ratio(fine["grid_peak"], ref["grid_peak_bound_A"]),
                sampled_closure=fine["closure"]))
        report = dict(accepted=True, checks=checks, cases=len(records), records=records,
            engineering_limit_failures=sum(not r["engineering_limits_passed"] for r in records),
            input_sha256=hashlib.sha256(inputs.read_bytes()).hexdigest(),
            audit_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), numpy_version=np.__version__,
            scope=env["scope"]+"; analytical carrier-domain validation is separate from engineering feasibility and coupled EMT")
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        return report
    except Exception as exc:
        output.write_text(json.dumps(dict(accepted=False, reason="AUDIT_FAILED", error=str(exc)))+"\n")
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = audit(args.inputs, args.output)
    print(f"Carrier-domain audit: {result['cases']} cases, {result['checks']} checks; accepted={result['accepted']}")
