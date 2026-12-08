# 図4　状態整合・保存則・式整合

[掲載用PDF](04_state_balance.pdf) · [編集用SVG](04_state_balance.svg) · [600 dpi PNG](04_state_balance.png) · [全図の一覧](../README.md)

![Arの励起準位の同定、存在の根拠、電子束縛、気相式の元素・電荷の収支と励起方向を独立に確かめる手順](04_state_balance.svg)

Ar(1s₅)はAr Iの励起準位を指すPaschen表記です。図4aの不足補完では指定した手元資料を先に照合し、不足した量に対応する取得操作が設定されているときだけ外部に照会します。例えば原子の電子項・準位にはNIST ASD、同定した気相・中性・基底種の構造にはPubChemを使い、取得後に対象と適用範囲を照合します。その名前がどの状態を指すか、どの記録が存在を支持するか、該当する基底一価陰イオンが電子を束縛するかは別の命題です。

図4bでは、気相式の両辺で量論係数を掛けた元素数・電荷・指定された核種を比較します。図4cでは、保存を満たす式でも、電子の役割と準位変化の向きが「励起」の宣言に合うかを別に調べます。比較に必要な端点が不足すれば向きは未確定です。保存則と式整合は常時検査し、状態の存在支持は状態段を実行したときに評価します。

> **Figure 4. State assignment, conservation and equation consistency.** (a) The Paschen label 1s₅ identifies an excited Ar I level. Assignment, support for existence and, for ground-state monoanions, electron binding are distinct propositions. In the missing-data route, only configured sources are queried. The returned record is checked against its target and use. (b) The illustrated excitation conserves the argon nucleus and net charge. (c) The process check also requires matching particle roles and a positive internal level change for excitation.

Arの電子準位の表現にはMcMillin・Zachariahの準位図を参照しました。[原著・図1](https://mrzgroup.engr.ucr.edu/sites/default/files/2019-02/1995_JAP_mcmillin.pdf#page=2)

[NIST Ar I準位表](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm) · [状態の根拠](../../../src/reactgen/state_support.py) · [過程と式の照合](../../../src/reactgen/process.py) · [作図コード](../source/state_energy.py)
