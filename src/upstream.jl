# BMOPFTools 0.1.x compatibility adapter.
#
# HELM and the operability checker read the connection-aware load decomposition
# through BMOPFTools' public `load_components` API (the same decomposition its
# linearized Y-bus and OPF load constraints use). The remaining private imports
# are node typing, pair stamping and neutral/phase identification. Keep every
# private import in this file so an upstream change fails in one obvious place.
using BMOPFTools: LoadComponent, load_components, load_power, load_admittance
using BMOPFTools: _Node, _stamp_pair!, _neutral_terminal, _neutral_labels,
    _neutral_pos, _phase_positions, _DEFAULT_CONFIG

# `load_power` rejects a non-finite voltage magnitude. Diagnostic records are
# also written for diverged candidates, where the power is reported as NaN.
_load_power(component::LoadComponent, magnitude::Real; constant_impedance::Bool=true) =
    isfinite(magnitude) ? load_power(component, magnitude; constant_impedance) :
        complex(NaN, NaN)

# Transformer representation, shunts and domain validation are owned by the
# public ybus_augmented API. HELM consumes its full bordered matrix directly;
# it needs no private transformer classification or primitive reconstruction.

const _OPERABILITY_UPSTREAM_ADAPTER_VERSION =
    "bmopftools-0.1.0-public-load-components/v2"
const _OPERABILITY_UPSTREAM_PRIVATE_IMPORTS = (
    "_Node", "_stamp_pair!", "_neutral_terminal", "_neutral_labels",
    "_neutral_pos", "_phase_positions", "_DEFAULT_CONFIG")
const _OPERABILITY_UPSTREAM_PUBLIC_LOAD_API = (
    "LoadComponent", "load_components", "load_power", "load_admittance")

"""
    operability_upstream_audit()

Return the compatibility boundary used by the native operability and HELM
implementations. The record is intentionally explicit: the pinned upstream
release provides the public `ybus_linearized` equilibrium seam and the public
`load_components` load decomposition; the remaining private imports (node
typing, pair stamping, neutral and phase identification) are isolated here.
The record is provenance, not a claim that generator, IBR, or controller
equations are included in the native static closure.
"""
function operability_upstream_audit()
    upstream_version = string(Base.pkgversion(BMOPFTools))
    private_imports = collect(_OPERABILITY_UPSTREAM_PRIVATE_IMPORTS)
    fingerprint = join(("BMOPFTools", upstream_version,
                        _OPERABILITY_UPSTREAM_ADAPTER_VERSION,
                        join(private_imports, ",")), "|")
    public_equilibrium_seam_available = isdefined(BMOPFTools, :ybus_linearized)
    private_imports_available = all(isdefined(BMOPFTools, Symbol(name))
                                    for name in private_imports)
    private_imports_bound = all(isdefined(@__MODULE__, Symbol(name))
                                for name in private_imports)
    private_imports_match_upstream = private_imports_bound && all(
        getfield(@__MODULE__, Symbol(name)) ===
        getfield(BMOPFTools, Symbol(name)) for name in private_imports)
    public_load_decomposition_available = all(isdefined(BMOPFTools, Symbol(name))
        for name in _OPERABILITY_UPSTREAM_PUBLIC_LOAD_API)
    Dict{String,Any}(
        "upstream_package" => "BMOPFTools",
        "upstream_version" => upstream_version,
        "adapter_version" => _OPERABILITY_UPSTREAM_ADAPTER_VERSION,
        "adapter_fingerprint" => fingerprint,
        "public_equilibrium_seam" => "BMOPFTools.ybus_linearized",
        "public_equilibrium_seam_available" => public_equilibrium_seam_available,
        "private_imports" => private_imports,
        "private_imports_available" => private_imports_available,
        "private_imports_bound" => private_imports_bound,
        "private_imports_match_upstream" => private_imports_match_upstream,
        "public_load_decomposition" => "BMOPFTools.load_components",
        "public_load_decomposition_available" => public_load_decomposition_available,
        "compatibility_status" => public_equilibrium_seam_available &&
            public_load_decomposition_available &&
            private_imports_available && private_imports_match_upstream ?
            :supported : :not_applicable,
        "private_load_decomposition" => false,
        "generator_ibr_controller_residual_seam" => false,
        "replacement_plan" =>
            "replace the remaining private node and neutral helpers with public equivalents, and add a public equilibrium/device residual seam before extending closure scope",
    )
end
