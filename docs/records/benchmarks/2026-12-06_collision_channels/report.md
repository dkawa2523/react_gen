# Collision-channel benchmark

| Input | Supplied states | States | Channels | Electron | Ion | Neutral | Exploration |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| [ar](inputs/ar.yaml) | Ar@ground | 10 | 442 | 55 | 222 | 165 | Partial (max_depth=2) |
| [ar_cf4](inputs/ar_cf4.yaml) | Ar@ground, CF4@ground | 295 | 10000 | 327 | 5158 | 4515 | Partial (max_reactions=10000) |
| [he_ch4](inputs/he_ch4.yaml) | H4C@ground, He@ground | 98 | 3000 | 159 | 1703 | 1138 | Partial (max_reactions=3000) |
| [literature_ar](inputs/literature_ar.yaml) | Ar+@ground, Ar@ground | 8 | 24 | 0 | 14 | 10 | Partial (max_depth=1) |
| [literature_ar_cf4](inputs/literature_ar_cf4.yaml) | Ar+@ground, CF4@ground | 45 | 126 | 0 | 126 | 0 | Partial (max_depth=1) |
| [n2_o2](inputs/n2_o2.yaml) | N2@ground, O2@ground | 55 | 3000 | 217 | 1568 | 1215 | Partial (max_reactions=3000) |

## Ar ion channels

| Assessment | Pass | Fail | Unresolved | Not applicable |
| --- | ---: | ---: | ---: | ---: |
| Allowed COM energies | 3 | 0 | 11 | 0 |
| Incident energy | 2 | 0 | 9 | 3 |

## Literature comparisons

[Reference channels and experimental conditions](inputs/channels.json)

| Reference | Comparison | Matching candidates | Source energy (eV) |
| --- | --- | ---: | --- |
| ARI-01 | Identified roles | 1 |  |
| ARI-02 | Identified roles | 1 |  |
| ARI-03 | Excitation category | 2 | 11.8 (CM threshold) |
| ARI-04 | Excitation category | 1 | 22.0 (CM threshold) |
| ARI-05 | Excitation category | 2 | 13.1 (CM threshold) |
| ARI-06 | Identified roles | 1 | 15.8 (CM threshold) |
| ARN-01 | Identified roles | 1 |  |
| ARN-02 | Excitation category | 2 | 11.6 (CM threshold) |
| ARN-03 | Excitation category | 2 | 13.1 (CM threshold) |
| ARN-04 | Excitation category | 2 | 11.6 (CM threshold) |
| ARN-05 | Identified roles | 1 | 15.8 (CM threshold) |
| CF4-01 | Formula hypothesis | 1 | -1.07 (atomic-F thermochemical) |
| CF4-02 | Formula hypothesis | 1 | 4.77 (atomic-F thermochemical) |
| CF4-03 | Formula hypothesis | 1 | 8.1 (atomic-F thermochemical) |

Phelps lists center-of-mass collision thresholds. Fisher's thermochemical energies refer to the specified atomic-F products. The reference quantities and the specified beam energies describe different physical conditions.

| Reference | Measured ion signature | Atomic-F path | Molecular-F alternative (formula / ground-state scope) |
| --- | ---: | ---: | ---: |
| CF4-01 | 5 | 1 | — |
| CF4-02 | 7 | 1 | 1 / 0 |
| CF4-03 | 10 | 1 | 1 / 0 |

| Product ion undetected in Fisher's experiment | Generated candidate signatures |
| --- | ---: |
| CF4+ | 2 |
| ArF+ | 1 |
| C+ | 17 |
| F+ | 28 |

Not detected only in the stated Ar+ beam experiment, without numerical upper bounds. Mechanical hypotheses are not failures merely because they are listed. Unsupported claims of observed/stable final products must be distinguished from hypothesis output.
Fisher et al. assumed a 2:1 population of the Ar+ J = 3/2 and 1/2 levels, separated by 0.178 eV. They measured product-ion yields summed over the beam populations. The benchmark uses ground-state Ar+ at 20 eV center-of-mass energy to compare candidate formulas.

The 6 optical reference rows correspond to 5 distinct generic excitation candidates. Spectral endpoint identity remains unresolved. CF product-ion matches with atomic-F coproducts are formula hypotheses. The experiment measured the ion. The neutral final states remain unresolved.

[Ar ion collision screening](views/literature_ar-screening-outcomes/screening-outcomes-32ebc9a1fe94.svg)
[CF4-01 example, rxn_8f9b83f0d5fc](views/literature_ar_cf4-reaction-network/reaction-network-7a6ce0eec258.svg)
[DNT channels (25)](views/literature_ar_cf4-dnt/dnt_channels.csv)

Balances, discovery depths and plotted IDs were checked against the inputs, reference and saved reaction lists. Each comparison uses the listed supplies and exploration limits. This benchmark measures channel-list coverage.

- [Hartmann et al. (2020), PSST 29, 075014, Fig.1(b,c), section2.1.2](https://plasma.szfki.kfki.hu/~harti/resources/Hartmann_2020_PSST_29_075014.pdf)
- [Phelps (1991), JPCRD20,557-573, Tables7/9, sections8/9](https://srd.nist.gov/jpcrdreprint/1.555889.pdf)
- [Fisher, Weber, Armentrout (1990), JCP92,2296-2302, Fig.1/Eqs4-6/TableI](https://tpc_gas.cfnssbu.physics.sunysb.edu/tpc_gas/Papers/Fisher.pdf)
