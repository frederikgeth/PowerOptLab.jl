# Cell chemistry data

This page is for readers who need a [`BatteryChemistry`](@ref) for the
[IVQ battery](ivq_battery.md): you have an OCV curve and a resistance, from a
datasheet, a test or a published parameter set, and want a cell model the
optimizer can use. It shows how to build one, what to check before solving
with it, and what the included presets are.

## Choose a constructor for the data you have

Each constructor builds one cell model in SI units per cell: volts, amperes
(positive on discharge), ohms and ampere-hours. Series and parallel counts
belong to the [`IVQBattery`](@ref), not the chemistry.

| Constructor | OCV(soc) | Resistance | Data needed |
|:--|:--|:--|:--|
| [`thevenin_chemistry`](@ref) | constant | constant | a nominal voltage and a resistance |
| [`linear_chemistry`](@ref) | linear from `v_empty` to `v_full` | constant | two endpoint voltages and a resistance |
| [`tabulated_chemistry`](@ref) | PCHIP interpolation of a table | constant, or a table `r_points` | an OCV curve; optionally resistance against SoC |

All three also take the capacity `q_cell`, the voltage limits `v_cell_min`
and `v_cell_max`, the current limits `i_charge_max` and `i_discharge_max`, the
usable window `soc_min` to `soc_max`, and a `source` string for provenance.

## Build a tabulated chemistry

The OCV curve is usually measured by a slow discharge (about C/20) or by
resting the cell at several states of charge. The resistance usually comes from
a pulse test (HPPC). The values below are synthetic, chosen only to show the
call.

```julia
using PowerOptLab

cell = tabulated_chemistry(
    name       = "example-NMC",
    soc_points = [0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0],      # strictly increasing
    ocv_points = [3.00, 3.45, 3.62, 3.75, 3.92, 4.10, 4.20], # V, non-decreasing
    r_points   = [0.040, 0.030, 0.025, 0.024, 0.025, 0.027, 0.030],  # Ω
    q_cell     = 5.0,                                       # Ah
    v_cell_min = 3.0, v_cell_max = 4.2,                     # V
    i_charge_max = 5.0, i_discharge_max = 10.0,             # A
    soc_min = 0.05, soc_max = 0.95,                         # strictly inside the table
    source = "synthetic example; replace with the test report reference",
)
```

The constructor rejects a SoC table that is not strictly increasing, an OCV
table that decreases, a negative resistance, and a usable window outside the
table. OCV is interpolated with a monotone cubic (PCHIP), which does not
overshoot the data, so a non-decreasing table gives a non-decreasing curve.
Outside the table the curve is held flat.

## Check the cell before solving

Three checks catch most data errors.

- **Rated currents are reachable.** At mid-window SoC, the rated charge
  current should keep the terminal voltage below `v_cell_max`, and the rated
  discharge current should keep it above `v_cell_min`. If not, the resistance
  or the limits are probably in the wrong units, or the resistance belongs to a
  module rather than a cell.
- **Units are per cell.** A 12 V lead-acid block is six cells, and a module
  resistance is the sum of its series cells. Divide accordingly.
- **The window is inside the table.** With `soc_min` and `soc_max` strictly
  inside the outer knots, the solver never meets the derivative jump where the
  curve is clamped.

```julia
s = (cell.soc_min + cell.soc_max) / 2
cell.ocv(s) + cell.i_charge_max * cell.r_internal(s) <= cell.v_cell_max
cell.ocv(s) - cell.i_discharge_max * cell.r_internal(s) >= cell.v_cell_min
```

The test suite applies the rated-current check to every preset.

## The illustrative presets

!!! warning "The presets are illustrative, not measured"
    [`illustrative_lfp`](@ref), [`illustrative_nmc`](@ref),
    [`illustrative_nca`](@ref), [`illustrative_lead_acid`](@ref) and
    [`illustrative_leaf`](@ref) are hand-drawn OCV shapes in a plausible
    voltage band for each chemistry. They are not fits to measured data and
    carry no temperature, state-of-health or test-protocol metadata. Their
    capacity, current and resistance values are representative round numbers,
    not those of a specific cell. Use them for examples and tests, not for
    scientific comparison or operational studies.

| Preset | OCV shape | Default cell |
|:--|:--|:--|
| `illustrative_lfp` | flat plateau near 3.3 V between steep ends | 100 Ah, 0.8 mΩ |
| `illustrative_nmc` | sloped, 3.0 to 4.2 V | 5 Ah, 30 mΩ |
| `illustrative_nca` | sloped, 2.5 to 4.2 V | 3.2 Ah, 35 mΩ |
| `illustrative_lead_acid` | linear, 1.75 to 2.15 V | 100 Ah, 0.7 mΩ |
| `illustrative_leaf` | sloped, in the 3.20 to 4.15 V band of the Aaslid et al. cell | 29 Ah, 3.5 mΩ |

The LFP shape is a useful stress case: a constant-voltage model is close to it
in mid-SoC, but the voltage limits bind at the steep ends. The Leaf preset
uses the voltage band, capacity and current limits of the cell in Aaslid et al.
(2020), Table 2, with a hand-drawn OCV; it does not reproduce that paper, which
used a fitted voltage surface. Each preset records this provenance in its
`source` field.

## Open data sources

| Source | Provides | Notes |
|:--|:--|:--|
| [PyBaMM parameter sets](https://docs.pybamm.org/en/latest/source/api/parameters/parameter_sets.html) (BSD-3) | OCV(soc) as cited functions | `Chen2020` (NMC811, LG M50), `Prada2013` (LFP), NCA, LCO |
| [Battery Archive](https://batteryarchive.org) | OCV and cycling data in one format | collects CALCE, Sandia, Oxford, HNEI and SNL data |
| Sandia National Laboratories (through Battery Archive) | OCV and resistance at several temperatures, for NMC, NCA and LFP | temperature dependence is not modeled here |
| [CALCE, University of Maryland](https://calce.umd.edu/battery-data) | HPPC tests for R(soc), and OCV | equivalent-circuit identification data |
| [Oxford Battery Degradation Dataset 1](https://ora.ox.ac.uk/objects/uuid:03ba4b01-cfed-46d3-9b1a-7d4a7bdf6fac) (CC-BY) | Kokam pouch-cell OCV and aging | aging is not modeled here |
| Nissan Leaf 2013 cell ([Zenodo 2580327](https://doi.org/10.5281/zenodo.2580327), CC-BY) | voltage against SoC and current at several C-rates | the cell of Aaslid et al. (2020) |

A calibrated chemistry for a study should record, for OCV, resistance,
capacity and limits separately, the data source and license, the test
protocol and temperature, the fitting procedure, and the voltage error of the
fitted model across SoC, current and direction. The package provides the
constructors and checks; it does not include calibrated cell sets.
