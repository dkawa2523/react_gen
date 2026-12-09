# 文献反応リストの網羅ベンチマーク（外部DB・計算あり）

- 実行日: 2026-12-09
- 版: plasma-reactgen 2.1.0.dev3（コミット f79c492 の作業ツリー、src の変更なし）
- 実行環境: WSL Ubuntu、Python 3.11.18、Psi4 1.10.2、OptKing 0.5.0、RDKit 2024.09.6
- 外部DB: NIST ASD（電子項・準位）、NIST Chemistry WebBook SRD 69（生成熱・IE・EA）、PubChem（CF₄の構造）。内部Registryは不使用
- 計算: Psi4 PBE0/def2-TZVPD。energy 段の state_energy_difference_eV・ionization_energy_eV に endpoints、thermochemistry 段の ΔH°・ΔG°（298.15 K、100 kPa）に thermal（RRHO）
- 照合: litcompare.py。反応物は基底状態の同じ化学種、生成物は同じ化学種と同じ種類の事象。衝突区分は問わない

## 網羅の要約

| 実行 | 候補 | 区分（電子/イオン/中性） | 文献行 | 含まれる | 同じ意味 | なし | 納品集合に入った行 |
|---|---:|---|---:|---:|---:|---:|---:|
| ar | 33 | 9/14/10 | 11 | 5 | 6 | 0 | 0 |
| ar_e_only | 623 | 70/376/177 | 11 | 5 | 6 | 0 | 0 |
| ar_cf4 | 570 | 134/206/230 | 14 | 8 | 6 | 0 | 0 |

## ar

状態 9、候補 33、探索停止 `max_depth=1`、納品 0 件。
- 全候補の状態整合: 未確定 33
- 全候補の熱力学: 成立 6, 未確定 27
- 全候補の固有エネルギー: 成立 9, 未確定 24
- 照合の反証: 誤った文献行と項の順序反転 14/14 件が期待どおり

| 文献 | 文献の反応 | 照合 | 出力の対応反応（区分・過程） | 状態 / 熱力学 / エネルギー | 端点差 | 文献の値 | 採否 |
|---|---|---|---|---|---|---|---|
| ARI-01 | Ar⁺ + Ar → Ar⁺ + Ar | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-02 | Ar⁺ + Ar → Ar + Ar⁺ | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・resonant_charge_exchange） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-03 | Ar⁺ + Ar → Ar⁺ + Ar*(UV) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.8 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-04 | Ar⁺ + Ar → Ar⁺*(488 nm) + Ar | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 22.0 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-05 | Ar⁺ + Ar → Ar⁺ + Ar*(811 nm) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-06 | Ar⁺ + Ar → 2 Ar⁺ + e | 含まれる | Ar+ + Ar → e + 2 Ar+（ion・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |
|  |  | 同じ意味 | Ar+ + Ar → e + Ar⁺(電子励起群) + Ar+（ion・collision_ionization） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-01 | 2 Ar → 2 Ar | 含まれる | 2 Ar → 2 Ar（neutral・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARN-02 | 2 Ar → Ar + Ar*(UV) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-03 | 2 Ar → Ar + Ar*(811 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-04 | 2 Ar → Ar + Ar*(795 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-05 | 2 Ar → Ar + Ar⁺ + e | 含まれる | 2 Ar → e + Ar+ + Ar（neutral・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |
|  |  | 同じ意味 | 2 Ar → e + Ar⁺(電子励起群) + Ar（neutral・collision_ionization） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |

取得・計算の実績

| 操作 | 取得先・計算 | 状態 | 対象要求 | ジョブ | 準備で止まった要求 |
|---|---|---|---:|---:|---:|
| atomic_levels | asd | attempted | 2 | 2 | 0 |
| webbook | webbook | attempted | 2 | 1 | 0 |
| method_1_calc | compute.thermal | preparation_required | 33 | 0 | 33 |
| method_2_calc | compute.thermal | preparation_required | 33 | 0 | 33 |
| method_3_calc | compute.endpoints | attempted | 33 | 1 | 29 |
| method_4_calc | compute.endpoints | attempted | 2 | 1 | 0 |

| 取得操作 | 対象 | 量 | 結果 | 件数 |
|---|---|---|---|---:|
| atomic_levels | Ar+ | electronic_state_assignment | produced | 1 |
| atomic_levels | Ar | electronic_state_assignment | produced | 1 |
| webbook | Ar | electron_affinity_eV | not_found | 1 |
| webbook | Ar | ionization_energy_eV | produced | 1 |

- method_3_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar、量の結果 {'computed': 4}

- method_4_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar、量の結果 {'computed': 1}

## ar_e_only

状態 11、候補 623、探索停止 `max_depth=2`、納品 0 件。
- 全候補の状態整合: 未確定 623
- 全候補の熱力学: 成立 42, 未確定 581
- 全候補の固有エネルギー: 成立 45, 未確定 578
- 照合の反証: 誤った文献行と項の順序反転 14/14 件が期待どおり

| 文献 | 文献の反応 | 照合 | 出力の対応反応（区分・過程） | 状態 / 熱力学 / エネルギー | 端点差 | 文献の値 | 採否 |
|---|---|---|---|---|---|---|---|
| ARI-01 | Ar⁺ + Ar → Ar⁺ + Ar | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-02 | Ar⁺ + Ar → Ar + Ar⁺ | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・resonant_charge_exchange） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-03 | Ar⁺ + Ar → Ar⁺ + Ar*(UV) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.8 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-04 | Ar⁺ + Ar → Ar⁺*(488 nm) + Ar | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 22.0 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-05 | Ar⁺ + Ar → Ar⁺ + Ar*(811 nm) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-06 | Ar⁺ + Ar → 2 Ar⁺ + e | 含まれる | Ar+ + Ar → e + 2 Ar+（ion・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |
|  |  | 同じ意味 | Ar+ + Ar → e + Ar⁺(電子励起群) + Ar+（ion・collision_ionization） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-01 | 2 Ar → 2 Ar | 含まれる | 2 Ar → 2 Ar（neutral・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARN-02 | 2 Ar → Ar + Ar*(UV) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-03 | 2 Ar → Ar + Ar*(811 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-04 | 2 Ar → Ar + Ar*(795 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-05 | 2 Ar → Ar + Ar⁺ + e | 含まれる | 2 Ar → e + Ar+ + Ar（neutral・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |

取得・計算の実績

| 操作 | 取得先・計算 | 状態 | 対象要求 | ジョブ | 準備で止まった要求 |
|---|---|---|---:|---:|---:|
| atomic_levels | asd | attempted | 2 | 2 | 0 |
| webbook | webbook | attempted | 2 | 1 | 0 |
| method_1_calc | compute.thermal | preparation_required | 623 | 0 | 623 |
| method_2_calc | compute.thermal | preparation_required | 623 | 0 | 623 |
| method_3_calc | compute.endpoints | attempted | 623 | 1 | 618 |
| method_4_calc | compute.endpoints | attempted | 2 | 1 | 0 |

| 取得操作 | 対象 | 量 | 結果 | 件数 |
|---|---|---|---|---:|
| atomic_levels | Ar+ | electronic_state_assignment | produced | 1 |
| atomic_levels | Ar | electronic_state_assignment | produced | 1 |
| webbook | Ar | electron_affinity_eV | not_found | 1 |
| webbook | Ar | ionization_energy_eV | produced | 1 |

- method_3_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar、量の結果 {'computed': 5}

- method_4_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar、量の結果 {'computed': 1}

## ar_cf4

状態 63、候補 570、探索停止 `max_depth=1`、納品 0 件。
- 全候補の状態整合: 未確定 570
- 全候補の熱力学: 成立 10, 未確定 560
- 全候補の固有エネルギー: 成立 14, 未確定 556
- 照合の反証: 誤った文献行と項の順序反転 18/18 件が期待どおり

| 文献 | 文献の反応 | 照合 | 出力の対応反応（区分・過程） | 状態 / 熱力学 / エネルギー | 端点差 | 文献の値 | 採否 |
|---|---|---|---|---|---|---|---|
| ARI-01 | Ar⁺ + Ar → Ar⁺ + Ar | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-02 | Ar⁺ + Ar → Ar + Ar⁺ | 含まれる | Ar+ + Ar → Ar+ + Ar（ion・resonant_charge_exchange） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARI-03 | Ar⁺ + Ar → Ar⁺ + Ar*(UV) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.8 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-04 | Ar⁺ + Ar → Ar⁺*(488 nm) + Ar | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・charge_exchange） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 22.0 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar⁺(電子励起群) + Ar（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-05 | Ar⁺ + Ar → Ar⁺ + Ar*(811 nm) | 同じ意味 | Ar+ + Ar → Ar+ + Ar(準安定群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | Ar+ + Ar → Ar+ + Ar(共鳴群)（ion・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARI-06 | Ar⁺ + Ar → 2 Ar⁺ + e | 含まれる | Ar+ + Ar → e + 2 Ar+（ion・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |
|  |  | 同じ意味 | Ar+ + Ar → e + Ar⁺(電子励起群) + Ar+（ion・collision_ionization） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-01 | 2 Ar → 2 Ar | 含まれる | 2 Ar → 2 Ar（neutral・elastic） | 未確定 / 成立 / 成立 | 0.000 eV（同一状態の相殺） | - | 保留 |
| ARN-02 | 2 Ar → Ar + Ar*(UV) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-03 | 2 Ar → Ar + Ar*(811 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 13.1 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-04 | 2 Ar → Ar + Ar*(795 nm) | 同じ意味 | 2 Ar → Ar + Ar(準安定群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - | 重心系しきい値 11.6 eV（Phelps） | 代替表現 |
|  |  | 同じ意味 | 2 Ar → Ar + Ar(共鳴群)（neutral・level_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| ARN-05 | 2 Ar → Ar + Ar⁺ + e | 含まれる | 2 Ar → e + Ar+ + Ar（neutral・collision_ionization） | 未確定 / 未確定 / 成立 | 15.731 eV（psi4_calculation/calculated） | 重心系しきい値 15.8 eV（Phelps） | 保留 |
|  |  | 同じ意味 | 2 Ar → e + Ar⁺(電子励起群) + Ar（neutral・collision_ionization） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| CF4-01 | Ar⁺ + CF4 → Ar + CF3⁺ + F | 含まれる | Ar+ + CF4 → Ar + CF3+（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - | 原子F経路の熱化学 ΔE -1.07 eV（Fisher） | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(準安定群) + CF3+（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(共鳴群) + CF3+（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| CF4-02 | Ar⁺ + CF4 → Ar + CF2⁺ + 2 F | 含まれる | Ar+ + CF4 → Ar + CF2+（組成仮説） + 2 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - | 原子F経路の熱化学 ΔE 4.77 eV（Fisher） | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(共鳴群) + CF2+（組成仮説） + F2（組成仮説）（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(準安定群) + CF2+（組成仮説） + 2 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(準安定群) + CF2+（組成仮説） + F2（組成仮説）（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar + CF2+（組成仮説） + F2（組成仮説）（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(共鳴群) + CF2+（組成仮説） + 2 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
| CF4-03 | Ar⁺ + CF4 → Ar + CF⁺ + 3 F | 含まれる | Ar+ + CF4 → Ar + CF+（組成仮説） + 3 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - | 原子F経路の熱化学 ΔE 8.1 eV（Fisher） | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(準安定群) + CF+（組成仮説） + F2（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(共鳴群) + CF+（組成仮説） + F2（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar + CF+（組成仮説） + F2（組成仮説） + F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(共鳴群) + CF+（組成仮説） + 3 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |
|  |  | 同じ意味 | Ar+ + CF4 → Ar(準安定群) + CF+（組成仮説） + 3 F（ion・dissociative_charge_transfer） | 未確定 / 未確定 / 未確定 | - |  | 代替表現 |

取得・計算の実績

| 操作 | 取得先・計算 | 状態 | 対象要求 | ジョブ | 準備で止まった要求 |
|---|---|---|---:|---:|---:|
| atomic_levels | asd | attempted | 6 | 6 | 0 |
| molecular_structures | pubchem | no_matching_request | 0 | 0 | 0 |
| webbook | webbook | attempted | 2 | 1 | 0 |
| method_1_calc | compute.thermal | attempted | 570 | 1 | 565 |
| method_2_calc | compute.thermal | attempted | 570 | 1 | 565 |
| method_3_calc | compute.endpoints | attempted | 570 | 1 | 551 |
| method_4_calc | compute.endpoints | attempted | 2 | 1 | 0 |

| 取得操作 | 対象 | 量 | 結果 | 件数 |
|---|---|---|---|---:|
| atomic_levels | Ar+ | electronic_state_assignment | produced | 1 |
| atomic_levels | Ar | electronic_state_assignment | produced | 1 |
| atomic_levels | C+ | electronic_state_assignment | produced | 1 |
| atomic_levels | C | electronic_state_assignment | produced | 1 |
| atomic_levels | F+ | electronic_state_assignment | produced | 1 |
| atomic_levels | F | electronic_state_assignment | produced | 1 |
| webbook | Ar | electron_affinity_eV | not_found | 1 |
| webbook | Ar | ionization_energy_eV | produced | 1 |

- method_3_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar, C+, C, CF4, F+, F、量の結果 {'computed': 19}

- method_4_calc（pbe0/def2-tzvpd）: 状態 Ar+, Ar、量の結果 {'computed': 1}

| 計算 | RRHOの反応 | ΔE₀ / eV | ΔH° / eV | ΔG° / eV | 条件 |
|---|---|---:|---:|---:|---|
| method_1_calc | 2 CF4 → C + CF4 + 4 F | 20.256 | 20.446 | 18.879 | 298.15 K、100 kPa |
| method_1_calc | Ar+ + CF4 → Ar+ + C + 4 F | 20.256 | 20.446 | 18.879 | 298.15 K、100 kPa |
| method_1_calc | Ar+ + CF4 → Ar + C+ + 4 F | 16.036 | 16.225 | 14.677 | 298.15 K、100 kPa |
| method_1_calc | Ar+ + CF4 → Ar + C + F+ + 3 F | 21.969 | 22.158 | 20.622 | 298.15 K、100 kPa |
| method_1_calc | Ar + CF4 → Ar + C + 4 F | 20.256 | 20.446 | 18.879 | 298.15 K、100 kPa |
