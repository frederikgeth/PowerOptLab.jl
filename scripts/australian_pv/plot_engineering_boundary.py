"""Reaudit and publish the fixed-hardware LF/carrier voltage boundary experiment."""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from audit_emt import audit

ROOT = Path(__file__).resolve().parents[2] / "studies/australian_pv"
IDS = ("lf_only_boundary", "combined", "four_leg_combined")
LABELS = ("Three-leg: LF voltage only", "Three-leg: combined bound", "Four-leg: combined bound")


def publish(root=ROOT):
    inputs = root / "results/engineering_boundary_emt_inputs.json"
    folder = root / "results/engineering_boundary_emt"
    receipt = audit(inputs, folder)
    if not receipt["accepted"]:
        raise ValueError("EMT record audit must pass before publication")
    env = json.loads(inputs.read_text())
    refs = {r["case_id"]: r for r in env["cases"]}
    result = json.loads((folder / "results.json").read_text())
    if set(refs) != set(IDS) or env["sizing_changed"]:
        raise ValueError("Unexpected boundary experiment coverage or sizing")
    hw, limits = env["hardware"], env["operating_limits"]
    lo, hi = limits["dc_min_V"], limits["dc_max_V"]
    cap, peak = limits["capacitor_rms_A"], limits["phase_peak_A"]
    if not math.isclose(lo+hi, 2*hw["v_dc"]) or not lo < hw["v_dc"] < hi:
        raise ValueError("Boundary DC band is not centred on the nominal link voltage")
    for r in refs.values():
        if (r["dc_voltage_min_rating_V"], r["dc_voltage_max_rating_V"],
                r["capacitor_current_rating_A"], r["phase_peak_rating_A"]) != (lo, hi, cap, peak):
            raise ValueError("Boundary hardware/operating ceilings changed")
        if not r.get("compensate_carrier_filter_loss", False):
            raise ValueError("Boundary references must declare the carrier filter-loss supply")

    def failed(f):
        names = {"dc_voltage_min": "DC lower voltage", "dc_voltage_max": "DC upper voltage"}
        return [names.get(k, k.replace("_", " ")) for k, ok in f["engineering_checks"].items() if not ok]

    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11,
                         "svg.hashsalt": "engineering-boundary"})
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.7), layout="constrained",
                             gridspec_kw={"width_ratios": [1.6, 1, 1]})
    colors = {"averaged": "#7b8084", "switched": "#167d9a"}
    offsets = {"averaged": -.12, "switched": .12}
    metrics = []
    for j, ident in enumerate(IDS):
        for mode in ("averaged", "switched"):
            f = result["cases"][ident]["modes"][mode]["finest"]
            y = j + offsets[mode]
            color = "#ba3e35" if not f["all_engineering_checks_passed"] else colors[mode]
            label = mode.capitalize() if j == 1 else None
            axes[0].plot([f["v_dc_min_V"], f["v_dc_max_V"]], [y, y], "|-", color=color,
                         lw=2, markersize=11, label=label)
            axes[0].plot(f["v_dc_mean_V"], y, ".", color=color)
            axes[1].barh(y, f["capacitor_total_rms_A"], height=.19, color=color)
            axes[2].plot(max(f["current_peak_A"]), y, "o", color=color, ms=5)
            if ident == "four_leg_combined":
                axes[2].plot(f["neutral_peak_A"], y, "x", color=color, ms=7)
            metrics.append({"case_id": ident, "mode": mode,
                "dc_min_V": f["v_dc_min_V"], "dc_max_V": f["v_dc_max_V"],
                "dc_mean_V": f["v_dc_mean_V"], "capacitor_rms_A": f["capacitor_total_rms_A"],
                "largest_phase_peak_A": max(f["current_peak_A"]), "neutral_peak_A": f["neutral_peak_A"],
                "engineering_accepted": f["all_engineering_checks_passed"]})
    switched = [result["cases"][i]["modes"]["switched"]["finest"] for i in IDS]
    for ax in axes:
        ax.set_ylim(2.6, -.6)
        ax.set_yticks(range(3), LABELS if ax is axes[0] else [""]*3)
        ax.grid(axis="x", alpha=.2)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].axvspan(lo, hi, color="#e3efe5", alpha=.5, zorder=0)
    for v in (lo, hi):
        axes[0].axvline(v, color="#b2182b", ls="--", lw=1)
    vmin = min(lo, *(f["v_dc_min_V"] for f in switched))
    vmax = max(hi, *(f["v_dc_max_V"] for f in switched))
    pad = .06*(vmax-vmin)
    axes[0].set(xlim=(vmin-pad, vmax+pad), xlabel="DC voltage range and mean (V)",
                title="a  DC voltage extrema\nSwitching exposes the LF-only failure")
    axes[0].legend(loc="lower left", frameon=False, fontsize=9)
    for j, f in enumerate(switched):
        for key, limit, side in (("v_dc_min_V", lo, -1), ("v_dc_max_V", hi, 1)):
            if side*(f[key]-limit) > 1e-5:
                axes[0].annotate(f"{f[key]:.3f} V: rejected", xy=(f[key], j+.12),
                                 xytext=(hw["v_dc"]-side*.1*(hi-lo), j+.55), ha="center", fontsize=9,
                                 color="#a52e27", arrowprops={"arrowstyle": "->", "color": "#a52e27"})
    axes[1].axvline(cap, color="#b2182b", ls="--", lw=1)
    axes[1].set(xlim=(0, 1.08*cap), xlabel="Capacitor current (A RMS)",
                title=f"b  Capacitor RMS current\n{cap:g} A declared rating")
    axes[2].axvline(peak, color="#b2182b", ls="--", lw=1)
    axes[2].set(xlim=(0, 1.08*peak), xlabel="Converter current peak (A)",
                title=f"c  Phase and neutral peaks\n{peak:g} A module peak ceiling")
    axes[2].text(.03, .03, "● largest phase    × neutral", transform=axes[2].transAxes, fontsize=8)
    hardware_text = (f"{hw['s_max']/1000:g} kVA · {hw['v_dc']:g} V · {hw['c_dc']*1e6:g} µF (three-leg) / "
                     f"{hw['c_dc_four_leg']*1e6:g} µF (four-leg) · LCL filter · {hw['f_sw']/1000:g} kHz sinusoidal PWM")
    fig.suptitle("Combined DC bounds leave room for carrier ripple\n"+hardware_text, fontsize=13)
    target = root / "figures"
    target.mkdir(exist_ok=True)
    for suffix in ("png", "svg"):
        path = target / f"engineering_boundary.{suffix}"
        fig.savefig(path, dpi=180,
                    metadata={"Date": None} if suffix == "svg" else {})
        if suffix == "svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
    plt.close(fig)
    with (folder / "comparison.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(metrics[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(metrics)

    lines = ["# Combined switching and nonlinear DC-voltage boundary", "",
        "This boundary experiment compares the existing LF-only voltage guard with the combined LF/carrier guard, "
        "and exercises the four-leg implementation. It is separate from the matched feeder PF/OPF benchmark. "
        f"All three use the study's CSIRO hardware ({hardware_text}) and its declared {cap:g} A capacitor and {peak:g} A peak limits, "
        f"with a deliberately narrow {lo:g}–{hi:g} V band so the DC-voltage bound binds. The fixture is described in the "
        "[study README](README.md).", "",
        "![DC extrema, capacitor RMS and phase/neutral peaks](figures/engineering_boundary.png)", "",
        "The grey rows show averaged integration; blue rows show switched integration. Red identifies a reference that fails an engineering check. "
        "The voltage segments span measured minimum to maximum, with a dot at the measured mean. "
        "All three meshes (32, 64 and 128 steps/carrier) remain in the saved record; the figure uses the finest mesh.", "",
        "| Reference | P at POC (W) | Q at POC (var) | I₂ (A RMS) | Switched DC range (V) | Capacitor RMS (A) | Outcome |",
        "|---|---:|---:|---:|---:|---:|---|"]
    for ident, label in zip(IDS, LABELS):
        ref = refs[ident]
        v = [complex(*z) for z in ref["grid_voltage"]]
        i = [complex(*z) for z in ref.get("grid_current", ref["current"])]  # POC side of the LCL filter
        s = sum(x*y.conjugate() for x, y in zip(v, i))
        a = complex(-.5, math.sqrt(3)/2)
        i2 = abs((i[0]+a*a*i[1]+a*i[2])/3)
        f = result["cases"][ident]["modes"]["switched"]["finest"]
        outcome = "Pass" if f["all_engineering_checks_passed"] else "Fail: "+", ".join(failed(f))
        lines.append(f"| {label} | {s.real:.3f} | {s.imag:.3f} | {i2:.6f} | "
                     f"{f['v_dc_min_V']:.6f}–{f['v_dc_max_V']:.6f} | {f['capacitor_total_rms_A']:.6f} | {outcome} |")
    three = refs["combined"]["allocation_request"]; four = refs["four_leg_combined"]["allocation_request"]
    p_request = three["active_fraction"]*three["p_rated_W"]
    def poc(ident):
        ref = refs[ident]
        v = [complex(*z) for z in ref["grid_voltage"]]
        i = [complex(*z) for z in ref.get("grid_current", ref["current"])]
        return sum(x*y.conjugate() for x, y in zip(v, i))
    p_combined = poc("combined").real
    lf_failures = failed(result["cases"]["lf_only_boundary"]["modes"]["switched"]["finest"])
    compensation = [result["cases"][i]["modes"]["switched"]["finest"]["dc_loss_compensation_W"] for i in IDS]
    lines += ["", f"The three-leg references request the same {p_request:.0f} W active power, {three['reactive_request_var']:g} var "
        f"reactive power and {abs(complex(*three['negative_sequence_request_A'])):g} A negative-sequence current. "
        "Q has priority. To leave voltage headroom, the combined guard reduces the remaining service"
        + (f": it drops the sequence current and curtails P to {p_combined:.0f} W. " if p_combined < p_request-1 else ". ") +
        f"The four-leg reference has a different declared request ({four['active_fraction']*four['p_rated_W']:.0f} W and per-phase Q of "
        f"[{', '.join(f'{q:g}' for q in four['reactive_request_var'])}] var); "
        "its row demonstrates that topology and is not a matched controller performance comparison.", "",
        "The record audit covers provenance, mechanism agreement, energy, "
        "mesh convergence, extrema witnesses and engineering flags. "
        + (f"The LF-only switched reference fails only the {', '.join(lf_failures)} check; "
           "its failure remains in the results and is not accepted as hardware-feasible." if lf_failures else
           "The LF-only switched reference passes its checks at this operating point."), "",
        "These are fixed-POC, feedforward LCL-filter circuits with a constant-power DC input and fixed mean converter loss. "
        "The switched circuit dissipates carrier-ripple current in the damping and arm resistances, which the mean loss omits. "
        f"On the {hw['c_dc']*1e6:g} µF link that loss would pull the window mean down by tens of volts, so each switched source also supplies it, as a "
        f"DC-voltage loop would ({min(compensation):.2f}–{max(compensation):.2f} W, recorded per reference and checked by the audit). "
        "The remaining finite-window drift stays in the extrema. "
        "This experiment does not isolate a carrier-only error or establish periodic steady state, closed-loop regulation, "
        "feeder dynamics or all-time transient bounds. The 10% frozen-current validation allowance remains separate from the coupled thermal bound.", "",
        "Reproduce from the repository root:", "", "```sh",
        "julia --project=. scripts/australian_pv/prepare_engineering_boundary_emt.jl /tmp/boundary_inputs.json",
        "julia --project=. scripts/australian_pv/emt_circuit.jl /tmp/boundary_inputs.json /tmp/boundary_emt",
        "python3 scripts/australian_pv/audit_emt.py /tmp/boundary_inputs.json /tmp/boundary_emt",
        "python3 scripts/australian_pv/plot_engineering_boundary.py", "```", "",
        "The plotting command reaudits the committed records before regenerating the figure, table and report. "
        "New simulations retain their own input/source hashes and are not relabeled as the committed campaign.", ""]
    (root / "engineering_boundary.md").write_text("\n".join(lines))
    return receipt


if __name__ == "__main__":
    print(f"Boundary publication: {publish()['checks']} checks")
