# Battery storage roadmap

Development note, not published documentation. The published pages describe
current behavior: `docs/src/components/battery_storage.md` and the pages it
links.

## Open items

1. **PE warm start for multi-period IVQ.** Seed `solve_multiperiod_opf` with an
   IVQ battery from a PE schedule of the same horizon, to help Ipopt on
   configurations that do not converge from the default start (for example net
   charging against the price signal). Needs a mapping from PE energy to IVQ SoC
   that states its voltage assumption.
2. **Shared DC-link voltage.** Make the inverter `v_dc` a decision variable equal
   to the pack terminal voltage, so three-phase switching limits follow the SoC.
   Today the coupling is through DC power only and `v_dc` is fixed.
3. **Temperature and degradation.** Add temperature dependence to `R(soc)` and
   capacity fade; Sandia data (through Battery Archive) has R(soc, T).
4. **Calibrated chemistry sets.** Named, versioned cell parameter sets with
   stored data and license, deterministic fitting scripts, separate provenance
   for OCV, resistance, capacity and limits, and voltage-error validation over
   SoC, current, temperature and direction.
5. **Voltage surface.** Optionally reproduce the Aaslid et al. (2020) bivariate
   `f_v(soc, i)` from the Nissan Leaf data (Zenodo 2580327), with a monotone,
   non-extrapolating fit.
6. **`soc` alias on PE results.** `dispatch[id].soc` duplicates `energy_wh` in Wh
   and is easy to confuse with IVQ's dimensionless SoC. The docs now lead with
   `energy_wh`; removing the alias is a breaking change for a later release.
