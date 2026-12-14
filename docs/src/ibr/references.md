# [IBR references](@id ibr-references)

This bibliography is organized by the layer of the model each source
supports. A reference here does not imply that every mechanism in it is
implemented; each entry says what it is used for. Journal and conference DOIs
were checked against Crossref in December 2026. Standards are cited by
designation; where an edition could not be confirmed from a public record,
the entry says so.

## Inverters in four-wire power flow and OPF

These papers define the modeling problem the chapter solves: an inverter as a
set of constraints inside an unbalanced, explicit-neutral network
optimization.

1. R. Heidari and F. Geth, “Improved algebraic inverter modeling for
   four-wire power flow optimization,” *Electric Power Systems Research*,
   vol. 234, 110825, 2024.
   [doi:10.1016/j.epsr.2024.110825](https://doi.org/10.1016/j.epsr.2024.110825).
   Primary basis for the internal node, four-conductor KVL/KCL, topology,
   sequence limits, losses, and steady-state grid-following and grid-forming
   constraints.
2. M. Deakin, R. Heidari, and X. Deng, “Power converter DC link ripple and
   network unbalance as active constraints in distribution system optimal
   power flow,” arXiv:2512.18293, 2025.
   [doi:10.48550/arXiv.2512.18293](https://doi.org/10.48550/arXiv.2512.18293).
   Preprint. Primary basis for the oscillating power ``\widetilde S``, the
   small-ripple DC-link relation, and the six equation/PLECS benchmark cases.
3. M. Deakin, X. Deng, S. Odhano, and R. Heidari, “DC link capacitor ripple
   constraints limit the benefits of utility-owned four-wire power
   converters,” arXiv:2606.21934, 2026; accepted for PowerUp 2026.
   [arXiv:2606.21934](https://arxiv.org/abs/2606.21934).
   Basis for simultaneous capacitor ripple allocation and for the
   reconfigurable four-leg-plus-split-link topology, which PowerOptLab does
   not implement.
4. E. O. Badmus and A. Pandey, “Two-stage bidirectional inverter equivalent
   circuit model for distribution grid steady-state analysis and
   optimization,” *IEEE Transactions on Power Systems*, vol. 41, no. 4,
   pp. 2994–3007, 2026.
   [doi:10.1109/TPWRS.2026.3656315](https://doi.org/10.1109/TPWRS.2026.3656315).
   Two-stage DC/DC-plus-DC/AC coupling; the model here has a single stage.
5. R. M. Ciric, A. P. Feltrin, and L. F. Ochoa, “Power flow in four-wire
   distribution networks—general approach,” *IEEE Transactions on Power
   Systems*, vol. 18, no. 4, pp. 1283–1290, 2003.
   [doi:10.1109/TPWRS.2003.818597](https://doi.org/10.1109/TPWRS.2003.818597).
   Explicit-neutral power flow, the network setting of every POC voltage here.
6. S. Claeys, F. Geth, and G. Deconinck, “Optimal power flow in four-wire
   distribution networks: formulation and benchmarking,” *Electric Power
   Systems Research*, vol. 213, 108522, 2022.
   [doi:10.1016/j.epsr.2022.108522](https://doi.org/10.1016/j.epsr.2022.108522).
   The current-voltage four-wire OPF formulation that hosts the inverter
   constraints.
7. L. Gan and S. H. Low, “Convex relaxations and linear approximation for
   optimal power flow in multiphase radial networks,” *Power Systems
   Computation Conference*, 2014.
   [doi:10.1109/PSCC.2014.7038399](https://doi.org/10.1109/PSCC.2014.7038399).
8. A. Bernstein, C. Wang, E. Dall'Anese, J.-Y. Le Boudec, and C. Zhao, “Load
   flow in multiphase distribution networks: existence, uniqueness,
   non-singularity and linear models,” *IEEE Transactions on Power Systems*,
   vol. 33, no. 6, pp. 5832–5843, 2018.
   [doi:10.1109/TPWRS.2018.2823277](https://doi.org/10.1109/TPWRS.2018.2823277).
   Solvability conditions and linear sensitivities, the background for the
   network voltage sensitivities used by the closed-loop screens.
9. E. Dall'Anese, S. V. Dhople, and G. B. Giannakis, “Optimal dispatch of
   photovoltaic inverters in residential distribution systems,” *IEEE
   Transactions on Sustainable Energy*, vol. 5, no. 2, pp. 487–497, 2014.
   [doi:10.1109/TSTE.2013.2292828](https://doi.org/10.1109/TSTE.2013.2292828).
   Inverter P–Q capability inside an unbalanced OPF, the terminal-level model
   that `AdvancedInverter` refines.

## Topology, modulation, and the DC link

10. D. G. Holmes and T. A. Lipo, *Pulse Width Modulation for Power
    Converters: Principles and Practice*, Wiley-IEEE Press, 2003.
    [doi:10.1109/9780470546284](https://doi.org/10.1109/9780470546284).
    Linear-modulation limits of sinusoidal and space-vector PWM, behind the
    ``mV_{dc}/\sqrt6`` and ``mV_{dc}/(2\sqrt2)`` switching hulls.
11. R. Zhang, V. H. Prasad, D. Boroyevich, and F. C. Lee, “Three-dimensional
    space vector modulation for four-leg voltage-source converters,” *IEEE
    Transactions on Power Electronics*, vol. 17, no. 3, pp. 314–326, 2002.
    [doi:10.1109/TPEL.2002.1004239](https://doi.org/10.1109/TPEL.2002.1004239).
    The four-leg modulation reference. The four-leg hull here is a sampled
    rail-feasibility region, not a modulation strategy.
12. J. Liang, T. C. Green, C. Feng, and G. Weiss, “Increasing voltage
    utilization in split-link, four-wire inverters,” *IEEE Transactions on
    Power Electronics*, vol. 24, no. 6, pp. 1562–1569, 2009.
    [doi:10.1109/TPEL.2009.2013351](https://doi.org/10.1109/TPEL.2009.2013351).
    The half-bus limit and voltage-utilization penalty of the split link.
13. I. Ziyat, J. Wang, and P. R. Palmer, “Voltage ripple model and capacitor
    sizing for the three-phase four-wire converter used for power
    redistribution,” *IEEE Journal of Emerging and Selected Topics in Power
    Electronics*, vol. 12, no. 2, pp. 1437–1445, 2024.
    [doi:10.1109/JESTPE.2023.3289485](https://doi.org/10.1109/JESTPE.2023.3289485).
    Basis for treating the split midpoint as a charge-balance problem with two
    distinct half-banks. The unequal-capacitance and bounded-charge equations
    here are quasi-static reductions, not a reproduction of the paper's
    switching and control dynamics.
14. J. W. Kolar and S. D. Round, “Analytical calculation of the RMS current
    stress on the DC-link capacitor of voltage-PWM converter systems,” *IEE
    Proceedings – Electric Power Applications*, vol. 153, no. 4, pp. 535–543,
    2006. [doi:10.1049/ip-epa:20050458](https://doi.org/10.1049/ip-epa:20050458).
    Closed-form switching-frequency capacitor current used to choose `i_sw`
    in [Choosing parameters](@ref ibr-parameter-selection).
15. M. Vujacic, M. Hammami, M. Srndovic, and G. Grandi, “Analysis of dc-link
    voltage switching ripple in three-phase PWM inverters,” *Energies*,
    vol. 11, no. 2, 471, 2018.
    [doi:10.3390/en11020471](https://doi.org/10.3390/en11020471).
    The finite series R–L source branch, DC-node harmonic current sharing, and
    the high-source-impedance limit. The implementation extends that circuit
    beyond the paper's balanced centered-PWM cases.
16. M. Hammami, R. Mandrioli, A. Viatkin, M. Ricco, and G. Grandi, “Analysis
    of input voltage switching ripple in three-phase four-wire split capacitor
    PWM inverters,” *Energies*, vol. 13, no. 19, 5076, 2020.
    [doi:10.3390/en13195076](https://doi.org/10.3390/en13195076).
    Split-capacitor switching ripple under SPWM near unity power factor.
17. R. Mandrioli, A. Viatkin, M. Hammami, M. Ricco, and G. Grandi,
    “Prediction of DC-link voltage switching ripple in three-phase four-leg
    PWM inverters,” *Energies*, vol. 14, no. 5, 1434, 2021.
    [doi:10.3390/en14051434](https://doi.org/10.3390/en14051434).
    Basis for the ideal shared-carrier DC-link audit and its balanced SPWM and
    centered-PWM regression formulas.
18. A. Viatkin, R. Mandrioli, M. Hammami, M. Ricco, and G. Grandi, “AC current
    ripple in three-phase four-leg PWM converters with neutral line inductor,”
    *Energies*, vol. 14, no. 5, 1430, 2021.
    [doi:10.3390/en14051430](https://doi.org/10.3390/en14051430).
    Phase and neutral ripple for an arbitrary neutral-to-phase inductance ratio.
19. R. Mandrioli, M. Hammami, A. Viatkin, R. Barbone, D. Pontara, and
    M. Ricco, “Phase and neutral current ripple analysis in three-phase
    four-wire split-capacitor grid converter for EV chargers,” *Electronics*,
    vol. 10, no. 9, 1016, 2021.
    [doi:10.3390/electronics10091016](https://doi.org/10.3390/electronics10091016).
    Source of the split-link SPWM phase and neutral RMS regression formulas.
20. R. Mandrioli, F. Lo Franco, M. Ricco, and G. Grandi, “A generalized
    approach for determining the current ripple RMS in four-leg inverters with
    the neutral inductor,” *Energies*, vol. 16, no. 4, 1710, 2023.
    [doi:10.3390/en16041710](https://doi.org/10.3390/en16041710).
    Arbitrary common-mode and neutral-inductance formulation, validated
    numerically for ten PWM techniques.

Items 15–20 support the DC-link and AC-side carrier audits. `i_sw` remains a
separate allowance for residual unmodeled content. The harmonic-network solve
generalizes the papers' independent-inductor circuits to the supplied
primitive L/LCL model, but not their experimental validation.

## Filters and frequency-domain stability

21. M. Liserre, F. Blaabjerg, and S. Hansen, “Design and control of an
    LCL-filter-based three-phase active rectifier,” *IEEE Transactions on
    Industry Applications*, vol. 41, no. 5, pp. 1281–1291, 2005.
    [doi:10.1109/TIA.2005.853373](https://doi.org/10.1109/TIA.2005.853373).
    Converter- and grid-side arms, the damped midpoint branch, and the scalar
    undamped resonance formula. The model optimizes the passive circuit at the
    fundamental; it does not implement the paper's control design.
22. K. Jalili and S. Bernet, “Design of LCL filters of active-front-end
    two-level voltage-source converters,” *IEEE Transactions on Industrial
    Electronics*, vol. 56, no. 5, pp. 1674–1689, 2009.
    [doi:10.1109/TIE.2008.2011251](https://doi.org/10.1109/TIE.2008.2011251).
    Ripple-driven LCL sizing, for choosing the filter parameters declared to
    the model.
23. J. Sun, “Impedance-based stability criterion for grid-connected
    inverters,” *IEEE Transactions on Power Electronics*, vol. 26, no. 11,
    pp. 3075–3078, 2011.
    [doi:10.1109/TPEL.2011.2136439](https://doi.org/10.1109/TPEL.2011.2136439).
24. A. Rygg, M. Molinas, C. Zhang, and X. Cai, “A modified sequence-domain
    impedance definition and its equivalence to the dq-domain impedance
    definition for the stability analysis of AC power electronic systems,”
    *IEEE Journal of Emerging and Selected Topics in Power Electronics*,
    vol. 4, no. 4, pp. 1383–1396, 2016.
    [doi:10.1109/JESTPE.2016.2588733](https://doi.org/10.1109/JESTPE.2016.2588733).

Items 23–24 define a model layer that is not implemented: frequency-dependent
controller, PLL, grid, and sequence-coupling impedances. A solved
fundamental-frequency point says nothing about that kind of stability.

## Sequence control at the converter

25. C. L. Fortescue, “Method of symmetrical co-ordinates applied to the
    solution of polyphase networks,” *Transactions of the AIEE*, vol. 37,
    no. 2, pp. 1027–1140, 1918.
    [doi:10.1109/T-AIEE.1918.4765570](https://doi.org/10.1109/T-AIEE.1918.4765570).
26. C. J. O'Rourke, M. M. Qasim, M. R. Overlin, and J. L. Kirtley, “A
    geometric interpretation of reference frames and transformations: dq0,
    Clarke, and Park,” *IEEE Transactions on Energy Conversion*, vol. 34,
    no. 4, pp. 2070–2083, 2019.
    [doi:10.1109/TEC.2019.2941175](https://doi.org/10.1109/TEC.2019.2941175).
27. H.-S. Song and K. Nam, “Dual current control scheme for PWM converter
    under unbalanced input voltage conditions,” *IEEE Transactions on
    Industrial Electronics*, vol. 46, no. 5, pp. 953–959, 1999.
    [doi:10.1109/41.793344](https://doi.org/10.1109/41.793344).
    Positive- and negative-sequence current references as two independently
    commanded channels.
28. Y. Suh and T. A. Lipo, “Modeling and analysis of instantaneous active and
    reactive power for PWM AC/DC converter under generalized unbalanced
    network,” *IEEE Transactions on Power Delivery*, vol. 21, no. 3,
    pp. 1530–1540, 2006.
    [doi:10.1109/TPWRD.2005.860274](https://doi.org/10.1109/TPWRD.2005.860274).
    The mean-plus-2ω power algebra under unbalance and the four real degrees
    of freedom of a three-wire converter: the provenance of the ``S`` and
    ``\widetilde S`` decomposition.
29. P. Rodríguez, A. V. Timbus, R. Teodorescu, M. Liserre, and F. Blaabjerg,
    “Flexible active power control of distributed power generation systems
    during grid faults,” *IEEE Transactions on Industrial Electronics*,
    vol. 54, no. 5, pp. 2583–2592, 2007.
    [doi:10.1109/TIE.2007.899914](https://doi.org/10.1109/TIE.2007.899914).
    Scalar weighting between positive- and negative-sequence references, the
    antecedent of `ripple_blend`.
30. R. Teodorescu, M. Liserre, and P. Rodríguez, *Grid Converters for
    Photovoltaic and Wind Power Systems*, Wiley, 2011.
    [doi:10.1002/9780470667057](https://doi.org/10.1002/9780470667057).
31. F. Wang, J. L. Duarte, and M. A. M. Hendrix, “Pliant active and reactive
    power control for grid-interactive converters under unbalanced voltage
    dips,” *IEEE Transactions on Power Electronics*, vol. 26, no. 5,
    pp. 1511–1521, 2011.
    [doi:10.1109/TPEL.2010.2052289](https://doi.org/10.1109/TPEL.2010.2052289).
    The BPSC/PNSC/AARC/IARC taxonomy used to position the implemented policies.
32. F. Nejabatkhah, Y. W. Li, and B. Wu, “Control strategies of three-phase
    distributed generation inverters for grid unbalanced voltage
    compensation,” *IEEE Transactions on Power Electronics*, vol. 31, no. 7,
    pp. 5228–5241, 2016.
    [doi:10.1109/TPEL.2015.2479601](https://doi.org/10.1109/TPEL.2015.2479601).
33. Y. Guo, B. C. Pal, and R. A. Jabr, “On the optimality of voltage unbalance
    attenuation by inverters,” *IEEE Transactions on Sustainable Energy*,
    vol. 13, no. 3, pp. 1492–1506, 2022.
    [doi:10.1109/TSTE.2022.3163074](https://doi.org/10.1109/TSTE.2022.3163074).
    Why current, active-power, and feasibility constraints belong in
    negative-sequence voltage attenuation.
34. N. Helaly, “A predictive negative sequence current control algorithm for
    voltage imbalance compensation and power oscillation minimization under
    unbalanced conditions,” *Applied Science and Engineering Progress*,
    vol. 16, no. 4, 6562, 2023.
    [doi:10.14416/j.asep.2023.01.003](https://doi.org/10.14416/j.asep.2023.01.003).
35. M. Savaghebi, A. Jalilian, J. C. Vasquez, and J. M. Guerrero, “Autonomous
    voltage unbalance compensation in an islanded droop-controlled
    microgrid,” *IEEE Transactions on Industrial Electronics*, vol. 60, no. 4,
    pp. 1390–1402, 2013.
    [doi:10.1109/TIE.2012.2185914](https://doi.org/10.1109/TIE.2012.2185914).
    The autonomous negative-sequence conductance law; the implemented
    ``I_2=-\kappa e^{-j\phi_2}U_2`` admittance droop belongs to this family.
36. M. Savaghebi, A. Jalilian, J. C. Vasquez, and J. M. Guerrero, “Secondary
    control scheme for voltage unbalance compensation in an islanded
    droop-controlled microgrid,” *IEEE Transactions on Smart Grid*, vol. 3,
    no. 2, pp. 797–807, 2012.
    [doi:10.1109/TSG.2011.2181432](https://doi.org/10.1109/TSG.2011.2181432).
37. B. Meersman, B. Renders, L. Degroote, T. Vandoorn, and L. Vandevelde,
    “Three-phase inverter-connected DG-units and voltage unbalance,”
    *Electric Power Systems Research*, vol. 81, no. 4, pp. 899–906, 2011.
    [doi:10.1016/j.epsr.2010.11.024](https://doi.org/10.1016/j.epsr.2010.11.024).
    The LV predecessor of the `impedance_angle=0` admittance droop.
38. A. Camacho, M. Castilla, J. Miret, J. C. Vasquez, and E. Alarcón-Gallo,
    “Flexible voltage support control for three-phase distributed generation
    inverters under grid fault,” *IEEE Transactions on Industrial
    Electronics*, vol. 60, no. 4, pp. 1429–1441, 2013.
    [doi:10.1109/TIE.2012.2185016](https://doi.org/10.1109/TIE.2012.2185016).
39. A. Camacho, M. Castilla, J. Miret, L. García de Vicuña, and R. Guzman,
    “Positive and negative sequence control strategies to maximize the
    voltage support in resistive–inductive grids during grid faults,” *IEEE
    Transactions on Power Electronics*, vol. 33, no. 6, pp. 5362–5373, 2018.
    [doi:10.1109/TPEL.2017.2732452](https://doi.org/10.1109/TPEL.2017.2732452).
    With item 38, the closest published relative of `SequencePriorityLimiter`:
    sequence references chosen in closed form under a peak current limit.
40. E. Afshari, G. R. Moradi, R. Rahimi, B. Farhangi, Y. Yang, F. Blaabjerg,
    and S. Farhangi, “Control strategy for three-phase grid-connected PV
    inverters enabling current limitation under unbalanced faults,” *IEEE
    Transactions on Industrial Electronics*, vol. 64, no. 11, pp. 8908–8918,
    2017. [doi:10.1109/TIE.2017.2733481](https://doi.org/10.1109/TIE.2017.2733481).
41. T. Kauffmann, U. Karaagac, I. Kocar, S. Jensen, E. Farantatos,
    A. Haddadi, and J. Mahseredjian, “Short-circuit model for type-IV wind
    turbine generators with decoupled sequence control,” *IEEE Transactions on
    Power Delivery*, vol. 34, no. 5, pp. 1998–2007, 2019.
    [doi:10.1109/TPWRD.2019.2908686](https://doi.org/10.1109/TPWRD.2019.2908686).
    A steady-state, sequence-wise, current-limited inverter model for
    unbalanced conditions: the closest precedent for reading
    `SequencePriorityLimiter` as an algebraic fault model.

Items 27–41 are prior art for dual-sequence reference generation. The
contribution studied here is a fixed-structure algebraic controller embedded
in a network NLP, not the sequence reference itself.

## Local voltage control: equilibrium, stability, and design

42. K. Turitsyn, P. Šulc, S. Backhaus, and M. Chertkov, “Options for control
    of reactive power by distributed photovoltaic generators,” *Proceedings of
    the IEEE*, vol. 99, no. 6, pp. 1063–1073, 2011.
    [doi:10.1109/JPROC.2011.2116750](https://doi.org/10.1109/JPROC.2011.2116750).
43. P. Jahangiri and D. C. Aliprantis, “Distributed Volt/VAr control by PV
    inverters,” *IEEE Transactions on Power Systems*, vol. 28, no. 3,
    pp. 3429–3439, 2013.
    [doi:10.1109/TPWRS.2013.2256375](https://doi.org/10.1109/TPWRS.2013.2256375).
44. M. Farivar, L. Chen, and S. H. Low, “Equilibrium and dynamics of local
    voltage control in distribution systems,” *52nd IEEE Conference on
    Decision and Control*, pp. 4329–4334, 2013.
    [doi:10.1109/CDC.2013.6760555](https://doi.org/10.1109/CDC.2013.6760555).
    Existence, uniqueness, and convergence of the equilibrium of a local
    Volt-var droop, under a slope condition. This is why a solved equilibrium
    here is not a stability result.
45. X. Zhou, M. Farivar, Z. Liu, L. Chen, and S. H. Low, “Reverse and forward
    engineering of local voltage control in distribution networks,” *IEEE
    Transactions on Automatic Control*, vol. 66, no. 3, pp. 1116–1128, 2021.
    [doi:10.1109/TAC.2020.2994184](https://doi.org/10.1109/TAC.2020.2994184).
    Local Volt-var equilibria as solutions of an optimization problem, and
    incremental laws that converge where the plain droop does not.
46. H. Zhu and H. J. Liu, “Fast local voltage control under limited reactive
    power: optimality and stability analysis,” *IEEE Transactions on Power
    Systems*, vol. 31, no. 5, pp. 3794–3803, 2016.
    [doi:10.1109/TPWRS.2015.2504419](https://doi.org/10.1109/TPWRS.2015.2504419).
47. G. Qu and N. Li, “Optimal distributed feedback voltage control under
    limited reactive power,” *IEEE Transactions on Power Systems*, vol. 35,
    no. 1, pp. 315–331, 2020.
    [doi:10.1109/TPWRS.2019.2931685](https://doi.org/10.1109/TPWRS.2019.2931685).
48. A. Eggli, S. Karagiannopoulos, S. Bolognani, and G. Hug, “Stability
    analysis and design of local control schemes in active distribution
    grids,” *IEEE Transactions on Power Systems*, vol. 36, no. 3,
    pp. 1900–1909, 2021.
    [doi:10.1109/TPWRS.2020.3026448](https://doi.org/10.1109/TPWRS.2020.3026448).
    Stability conditions on Volt-var and Volt-watt curve slopes with
    measurement filtering, the counterpart of the loop-gain screen in
    [closed-loop evidence](closed_loop_evidence.md).
49. J. H. Braslavsky, L. D. Collins, and J. K. Ward, “Voltage stability in a
    grid-connected inverter with automatic Volt-Watt and Volt-VAR functions,”
    *IEEE Transactions on Smart Grid*, vol. 10, no. 1, pp. 84–94, 2019.
    [doi:10.1109/TSG.2017.2732000](https://doi.org/10.1109/TSG.2017.2732000).
    Instability from the interaction of Volt-watt and Volt-var on a single
    inverter with Australian-style settings. Read it before interpreting an
    AS/NZS 4777.2 equilibrium.
50. S. Bolognani, R. Carli, G. Cavraro, and S. Zampieri, “On the need for
    communication for voltage regulation of power distribution grids,” *IEEE
    Transactions on Control of Network Systems*, vol. 6, no. 3,
    pp. 1111–1123, 2019.
    [doi:10.1109/TCNS.2019.2921268](https://doi.org/10.1109/TCNS.2019.2921268).
    Limits of purely local control, which bound what any local law here can
    achieve.
51. K. Baker, A. Bernstein, E. Dall'Anese, and C. Zhao, “Network-cognizant
    voltage droop control for distribution grids,” *IEEE Transactions on
    Power Systems*, vol. 33, no. 2, pp. 2098–2108, 2018.
    [doi:10.1109/TPWRS.2017.2735379](https://doi.org/10.1109/TPWRS.2017.2735379).
52. E. Dall'Anese and A. Simonetto, “Optimal power flow pursuit,” *IEEE
    Transactions on Smart Grid*, vol. 9, no. 2, pp. 942–952, 2018.
    [doi:10.1109/TSG.2016.2571982](https://doi.org/10.1109/TSG.2016.2571982).
    Local controllers that track an OPF solution online; a closest-feasible
    per-phase projection law belongs to this family.
53. R. A. Jabr, “Linear decision rules for control of reactive power by
    distributed photovoltaic generators,” *IEEE Transactions on Power
    Systems*, vol. 33, no. 2, pp. 2165–2174, 2018.
    [doi:10.1109/TPWRS.2017.2734694](https://doi.org/10.1109/TPWRS.2017.2734694).
54. S. Gupta, V. Kekatos, and S. Chatzivasileiadis, “Optimal design of
    Volt/VAR control rules of inverters using deep learning,” *IEEE
    Transactions on Smart Grid*, vol. 15, no. 5, pp. 4731–4743, 2024.
    [doi:10.1109/TSG.2024.3381984](https://doi.org/10.1109/TSG.2024.3381984).
    Curve-parameter design, relevant to
    [identifying smart-inverter controls](../tutorials/learning_smart_inverter_controls.md).
55. A. Inaolaji, A. Savasci, and S. Paudyal, “Distribution grid optimal power
    flow with Volt-VAr and Volt-Watt settings of smart inverters,” *IEEE
    Industry Applications Society Annual Meeting*, 2021.
    [doi:10.1109/IAS48185.2021.9715792](https://doi.org/10.1109/IAS48185.2021.9715792).
    Piecewise control curves embedded in OPF, the closest related work to the
    [controller-to-equilibrium workbook](../tutorials/controller_program_to_equilibrium.md).

## Unbalance in low-voltage networks

56. S. Weckx and J. Driesen, “Load balancing with EV chargers and PV inverters
    in unbalanced distribution grids,” *IEEE Transactions on Sustainable
    Energy*, vol. 6, no. 2, pp. 635–643, 2015.
    [doi:10.1109/TSTE.2015.2402834](https://doi.org/10.1109/TSTE.2015.2402834).
57. F. Shahnia, R. Majumder, A. Ghosh, G. Ledwich, and F. Zare, “Voltage
    imbalance analysis in residential low voltage distribution networks with
    rooftop PVs,” *Electric Power Systems Research*, vol. 81, no. 9,
    pp. 1805–1814, 2011.
    [doi:10.1016/j.epsr.2011.05.001](https://doi.org/10.1016/j.epsr.2011.05.001).
58. P. Pillay and M. Manyage, “Definitions of voltage unbalance,” *IEEE Power
    Engineering Review*, vol. 21, no. 5, pp. 50–51, 2001.
    [doi:10.1109/39.920965](https://doi.org/10.1109/39.920965).
    The true ``|U_2|/|U_1|`` factor versus the NEMA and IEEE approximations;
    the reported unbalance factor is the true one.
59. K. Girigoudar and L. A. Roald, “On the impact of different voltage
    unbalance metrics in distribution system optimization,” *Electric Power
    Systems Research*, vol. 189, 106656, 2020.
    [doi:10.1016/j.epsr.2020.106656](https://doi.org/10.1016/j.epsr.2020.106656).

## Smoothing, complementarity, and bilevel optimization

These sources support the numerical choices: smoothing nonsmooth control laws,
the alternative of complementarity constraints, and the hierarchical
problems built on them.

60. Yu. Nesterov, “Smooth minimization of non-smooth functions,”
    *Mathematical Programming*, vol. 103, pp. 127–152, 2005.
    [doi:10.1007/s10107-004-0552-5](https://doi.org/10.1007/s10107-004-0552-5).
    The accuracy-versus-smoothness trade-off: ``O(\mu)`` error against an
    ``O(1/\mu)`` gradient Lipschitz constant. Its worst-case bound is over a
    function class; here the conditioning is set mostly by the network.
61. C. Chen and O. L. Mangasarian, “A class of smoothing functions for
    nonlinear and mixed complementarity problems,” *Computational
    Optimization and Applications*, vol. 5, pp. 97–138, 1996.
    [doi:10.1007/BF00249052](https://doi.org/10.1007/BF00249052).
    The smoothing class of ``\sqrt{x^2+\epsilon^2}``, behind every smooth
    min/max selector in the control laws.
62. P. Charbonnier, L. Blanc-Féraud, G. Aubert, and M. Barlaud,
    “Deterministic edge-preserving regularization in computed imaging,” *IEEE
    Transactions on Image Processing*, vol. 6, no. 2, pp. 298–311, 1997.
    [doi:10.1109/83.551699](https://doi.org/10.1109/83.551699).
    The same function under its pseudo-Huber name.
63. A. Wächter and L. T. Biegler, “On the implementation of an interior-point
    filter line-search algorithm for large-scale nonlinear programming,”
    *Mathematical Programming*, vol. 106, pp. 25–57, 2006.
    [doi:10.1007/s10107-004-0559-y](https://doi.org/10.1007/s10107-004-0559-y).
    Ipopt. Its scaled optimality tolerance and bound relaxation are why every
    solved point passes an independent physical check before it is published.
64. Z.-Q. Luo, J.-S. Pang, and D. Ralph, *Mathematical Programs with
    Equilibrium Constraints*, Cambridge University Press, 1996.
    [doi:10.1017/CBO9780511983658](https://doi.org/10.1017/CBO9780511983658).
65. S. Scholtes, “Convergence properties of a regularization scheme for
    mathematical programs with complementarity constraints,” *SIAM Journal on
    Optimization*, vol. 11, no. 4, pp. 918–936, 2001.
    [doi:10.1137/S1052623499361233](https://doi.org/10.1137/S1052623499361233).
    Theory for the relaxed complementarity that a smoothed min/max implicitly
    solves.
66. S. Leyffer, G. López-Calva, and J. Nocedal, “Interior methods for
    mathematical programs with complementarity constraints,” *SIAM Journal on
    Optimization*, vol. 17, no. 1, pp. 52–77, 2006.
    [doi:10.1137/040621065](https://doi.org/10.1137/040621065).
    Why an interior-point solver needs relaxation or penalization on an exact
    complementarity graph: MFCQ fails at every feasible point.
67. W. Rosehart, C. Roman, and A. Schellenberg, “Optimal power flow with
    complementarity constraints,” *IEEE Transactions on Power Systems*,
    vol. 20, no. 2, pp. 813–822, 2005.
    [doi:10.1109/TPWRS.2005.846171](https://doi.org/10.1109/TPWRS.2005.846171).
    The power-systems precedent for complementarity-modeled piecewise
    controls.
68. S. Dempe, *Foundations of Bilevel Programming*, Kluwer, 2002.
    [doi:10.1007/b101970](https://doi.org/10.1007/b101970).
69. D. Pozo, E. Sauma, and J. Contreras, “Basic theoretical foundations and
    insights on bilevel models and their applications to power systems,”
    *Annals of Operations Research*, vol. 254, pp. 303–334, 2017.
    [doi:10.1007/s10479-017-2453-z](https://doi.org/10.1007/s10479-017-2453-z).
    Background for the [bilevel PV and tap study](../problems/bilevel.md).

## Grid forming

70. Y. Lin, J. H. Eto, B. B. Johnson, J. D. Flicker, R. H. Lasseter,
    H. N. Villegas Pico, G.-S. Seo, B. J. Pierre, and A. Ellis, *Research
    Roadmap on Grid-Forming Inverters*, NREL/TP-5D00-73476, 2020.
    [doi:10.2172/1721727](https://doi.org/10.2172/1721727).
71. J. Rocabert, A. Luna, F. Blaabjerg, and P. Rodríguez, “Control of power
    converters in AC microgrids,” *IEEE Transactions on Power Electronics*,
    vol. 27, no. 11, pp. 4734–4749, 2012.
    [doi:10.1109/TPEL.2012.2199334](https://doi.org/10.1109/TPEL.2012.2199334).
    The grid-following/grid-forming taxonomy, which `grid_forming=true` only
    names: it is a steady-state voltage constraint, not a control class.
72. R. Rosso, X. Wang, M. Liserre, X. Lu, and S. Engelken, “Grid-forming
    converters: control approaches, grid-synchronization, and future
    trends—a review,” *IEEE Open Journal of Industry Applications*, vol. 2,
    pp. 93–109, 2021.
    [doi:10.1109/OJIA.2021.3074028](https://doi.org/10.1109/OJIA.2021.3074028).
73. B. Fan, T. Liu, F. Zhao, H. Wu, and X. Wang, “A review of current-limiting
    control of grid-forming inverters under symmetrical disturbances,” *IEEE
    Open Journal of Power Electronics*, vol. 3, pp. 955–969, 2022.
    [doi:10.1109/OJPEL.2022.3227507](https://doi.org/10.1109/OJPEL.2022.3227507).
74. Q. Liu, M. Wang, M. Nick, C. Chen, and X. Zhao, “Current-limiting control
    design for grid-forming capability enhancement of IBRs under asymmetric
    grid disturbances,” *IEEE Transactions on Power Electronics*, vol. 41,
    no. 4, pp. 6430–6448, 2026.
    [doi:10.1109/TPEL.2025.3632684](https://doi.org/10.1109/TPEL.2025.3632684).
    Impedance-angle alignment with dynamic and controller-HIL validation. A
    passive ``I_2=-U_2/Z`` snapshot is therefore a specific comparator, not
    evidence of a general GFM performance ranking.

Items 70–74 are guardrails on terminology: dynamic voltage-source behavior,
current limiting, fault recovery, and interaction stability need their own
models and tests.

## Standards and reference implementations

75. IEEE Std 1547-2018, *IEEE Standard for Interconnection and
    Interoperability of Distributed Energy Resources with Associated Electric
    Power Systems Interfaces*.
    [IEEE record](https://standards.ieee.org/ieee/1547/5915/).
76. IEEE Std 1547.1-2020, *IEEE Standard Conformance Test Procedures for
    Equipment Interconnecting Distributed Energy Resources with Electric
    Power Systems and Associated Interfaces*.
    [IEEE record](https://standards.ieee.org/ieee/1547.1/6039/).
77. IEEE Std 2800-2022, *IEEE Standard for Interconnection and
    Interoperability of Inverter-Based Resources (IBRs) Interconnecting with
    Associated Transmission Electric Power Systems*.
    [IEEE record](https://standards.ieee.org/ieee/2800/10453/).
    Addresses negative-sequence current behavior normatively; it is a
    bulk-system document, not an LV controller specification.
78. AS/NZS 4777.2:2020, including Amendment 1:2021 and Amendment 2:2024,
    *Grid connection of energy systems via inverters, Part 2: Inverter
    requirements*.
    [AEMO standards overview](https://www.aemo.com.au/initiatives/major-programs/nem-distributed-energy-resources-der-program/standards-and-connections/as-nzs-4777-2-inverter-requirements-standard).
    The licensed clause specifying which voltage a multi-phase inverter
    observes for Volt-var and Volt-watt has not been read; see
    [Phase-aware local control laws](@ref ibr-phase-aware-control-laws). The
    Australia A curve knots and bases are public in
    [Energex STNW1170 v10 (2025), Tables 8–9](https://www.energex.com.au/__data/assets/pdf_file/0010/1072549/STNW1170-Standard-for-Small-IES-Connections.pdf).
79. IEEE Std 519-2022, *IEEE Standard for Harmonic Control in Electric Power
    Systems*. Harmonic current and voltage limits, the context for the
    carrier-harmonic audit thresholds.
80. EN 50549-1 and EN 50549-2, *Requirements for generating plants to be
    connected in parallel with distribution networks*; VDE-AR-N 4105,
    *Generators connected to the low-voltage distribution network*. European
    LV/MV connection rules, cited for scope only. Editions were not confirmed
    from a public record.
81. VDE-AR-N 4110 and VDE-AR-N 4120, and Commission Regulation (EU) 2016/631
    of 14 April 2016 (network code on requirements for generators, NC RfG).
    Fault-time positive- and negative-sequence current injection proportional
    to voltage deviation ("k-factor"). The VDE editions and clause numbers
    were not confirmed from a public record.
82. IEC 61000-4-30:2025, *Electromagnetic compatibility – Testing and
    measurement techniques – Power quality measurement methods*.
    [IEC record](https://webstore.iec.ch/en/publication/71611).
83. IEC TR 61000-3-13:2008, *Assessment of emission limits for the connection
    of unbalanced installations to MV, HV and EHV power systems*.
    [IEC record](https://webstore.iec.ch/en/publication/4145).
84. EN 50160, *Voltage characteristics of electricity supplied by public
    distribution networks*. A network-quality benchmark; pin the edition
    (the 2010 edition has amendments from 2015 and 2019) before citing it in
    a manuscript.
85. EPRI OpenDSS documentation, `InvControl` monitored-voltage, Volt-watt
    axis, and inverter-priority properties:
    [monitored voltage](https://opendss.epri.com/Commonproperties.html),
    [Volt-watt bases](https://opendss.epri.com/Propertiesofsmartinvertervolt-wa.html),
    [capability priority](https://opendss.epri.com/ViolationofInverterCapabilityCur.html).

Items 75–85 define terminology, test scope, and reference-tool behavior.
PowerOptLab does not reproduce their complete profiles or claim conformance;
a compliance study must use the current licensed standard and its prescribed
measurement and response-time procedures.

## Open literature questions

These questions decide how a result from this chapter can be positioned.

- Which voltage the licensed AS/NZS 4777.2 and IEEE 1547-2018 clauses require
  a multi-phase DER to observe for Volt-var and Volt-watt. This decides
  whether the worst-phase envelope is a contribution or prior art. A search
  in December 2026 found no peer-reviewed work on phase-aware (per-phase or
  worst-phase sensed) Volt-var for three-phase inverters.
- DC-link 2ω ripple as an OPF constraint has, to our knowledge, been treated
  only in items 2–3.
- Parameter-identical EMT validation for all three topologies, dynamic
  midpoint balancing, and frequency- and temperature-dependent capacitor
  models.
- Zero-sequence and common-mode grounding paths, including parasitic
  capacitance, which also determine what a three-wire inverter's voltage
  sensor measures.
- Control-aware harmonic linearization with sequence coupling, and
  current-limited grid-forming equilibria linked to dynamic fault models.
