# 팀 연결 규칙 (충전 · 방전 · 통합)

각자 계산이 맞아도, 서로 만나는 지점의 형식이 다르면 연결했을 때 틀립니다.
예를 들어 A가 `flow = 1 % kmol/s`, B가 `flow = 1000 % mol/s`로 쓰면 둘 다 맞지만, A의 값을 B의 함수에 넣으면 B는 1 mol/s로 읽습니다.
이 문서는 **연결 지점에서만** 지킬 약속을 정리합니다. 각 파일의 내부 계산 순서, 변수 이름, 해석식/`fzero` 선택은 자유입니다. 같은 조건에서 결과와 수지만 맞으면 됩니다.

- 기준 문서: **Term_Project_2026_Noon_Energy_revV4.pdf** (교수님 수정본)
- 2026-11-28 팀 합의: 별도 물성 도우미 함수 없이 **각 모드 파일에서 Cantera를 직접 set/get** 한다(수업 방식).
  장치 함수 구조(혼합기, HEX, 히터, 반응기, 셀 …)를 두고, 그 안에서 물성을 set/get으로 구한다. (예전 `thermo/` 공통 함수는 삭제됨)
- 기준 구현: `run_discharging_analysis.m` 머리 주석의 규칙 [1]~[7] (이 문서와 같은 내용)
- 통합 코드가 자동으로 확인하는 항목: `verification/check_mode_result.m` (규칙 [5], [6]의 단위·부호·수지)

---

## [1] 공통 설정

- 과제 조건은 모두 `noon_config.m`에서 가져온다. 모드 파일 안에 조건 숫자(5 bar, 850 °C, 0.85 …)를 직접 쓰지 않는다.
- 스윕과 민감도는 `noon_config('P_bar', 10)`, `noon_config('Tcell_C', 900, 'eff_hex', 0.95)`처럼 이름-값 쌍으로 바꾼다.
- 모드 파일 호출 형식: `R = run_xxx_analysis(cfg)` → 화면 출력 없이 결과만. 인자 없이 실행하면 단독 분석.

## [2] 물성 (Cantera 3.0.0 MATLAB toolbox, 각 모드 파일에서 직접)

| 대상 | 파일 | 만드는 곳 |
|---|---|---|
| 기체 CO, CO2, O2, N2 | `Solution('gri30.yaml')` (GRI-Mech 3.0, NASA 다항식, 이상기체) | 각 모드 파일 안 |
| 고체 탄소 C(gr) | `Solution('graphite.yaml')` (과제 지정, 활동도 1) | 각 모드 파일 안 |

자주 쓰는 호출과 단위 (Cantera 3.0.0 legacy MATLAB toolbox 소스로 확인)

| 호출 | 단위 / 주의 |
|---|---|
| `set(gas, 'T', T, 'P', P, 'X', X)` | T [K], P [Pa]. X는 `nSpecies(gas)`×1 몰분율 벡터 또는 `'CO2:1'` 같은 문자열 |
| `enthalpy_mole(gas)` | [J/kmol] → 엔탈피 유량 H [W] = `moleFR` [kmol/s] × h |
| `enthalpy_mass(gas)`, `meanMolecularWeight(gas)` | [J/kg], [kg/kmol] → H = `moleFR` × M × h_mass 로 써도 같다 |
| `set(gas, 'H', h, 'P', P)` | **h는 질량 기준 [J/kg]** (내부적으로 `setState_HP`). 조성을 먼저 맞춘 뒤 `temperature(gas)`로 T를 꺼낸다 |
| `gibbs_mole(gas)` (순수 성분, P = p° = 1 bar) | 표준 몰 Gibbs 에너지 g°(T) [J/kmol]. K_B와 E° 계산에 쓴다 |
| `set(carbon, 'T', T, 'P', p0)`, `enthalpy_mole(carbon)`, `gibbs_mole(carbon)` | 흑연 [J/kmol] |
| `speciesIndex(gas, 'CO')` | 1부터 시작하는 번호 |
| `molecularWeights(gas)` | `nSpecies`×1 열벡터 [kg/kmol] |

- Cantera 엔탈피는 생성엔탈피를 포함한 절대값이다. 반응 전후 엔탈피 차이에 반응열이 자동으로 들어가므로 반응열을 따로 더하지 않는다.
- 네른스트 식의 F는 [C/mol]이므로 Gibbs 에너지 [J/kmol]는 1000으로 나눠 [J/mol]로 바꾼다.

## [3] 스트림 형식 (교수님 방식 구조체)

```matlab
stream.T      = 298.15;          % 온도 [K]
stream.P      = 5e5;             % 압력 [Pa]
stream.X      = zeros(NSP, 1);   % 몰분율, gri30.yaml 화학종 순서의 NSP x 1 열벡터 (합 = 1)
stream.X(iCO2) = 1;
stream.moleFR = 1;               % 전체 몰유량 [kmol/s]   <- 성분별 유량 = moleFR * X
stream.phase  = 'gas';           % 'gas' 또는 'graphite'
```

- `moleFR`은 Cantera 변수가 아니라 팀이 붙인 필드다. **단위는 kmol/s**로 약속한다.
- 고체 탄소 스트림(충전 10·11, 방전 14)은 `phase = 'graphite'`, `X = zeros(NSP,1)`, `moleFR` = 탄소 유량 [kmol/s].

## [4] 장치 함수 입출력 순서

```matlab
[출구 스트림들, Q, W, 상세] = 장치(입구 스트림들, 운전 조건..., gas[, carbon])
```

- 입구·출구 스트림은 각각 **스트림 번호 오름차순** (교수님 예: `[stream3, stream8] = HEX1(stream2, stream7)`).
- 그다음 Q [W], W [W] 스칼라 (해당 없는 항은 생략), 마지막에 상세 정보 구조체.
- 충전 HEX 1(저온 2 → 3, 고온 7 → 8), 방전 HEX 3(15 → 16, 20 → 21), HEX 4(25 → 26, 28 → 29) 모두 저온측 입구 번호가 더 작으므로 `(cold, hot)` 순서가 곧 번호 오름차순이다.

## [5] 열 · 전력 단위와 부호

- 계산 단위는 W. 표에서만 MW로 바꾼다. 온도 K, 압력 Pa (표에서만 °C, bar).
- **수지 부호** (장치 함수의 Q, W와 수지표): Q > 0 장치로 들어가는 열, W > 0 장치로 들어가는 전력.
  에너지수지 `Q + W = Σ H_out − Σ H_in` → 발전하는 SOFC의 W는 음수.
- **성능표 부호** (`R.elec`, `R.P_in`, `R.P_out` 등 보고값): 소비·발전 모두 **양수 크기**로 보고.
  `R.elec.W_cell`(셀 전력), `W_sep`, `W_comp`, `Qel_tot` > 0. `R.P_out` > 0이면 순발전.

## [6] 통합 결과 (run_roundtrip.m / main.m 이 읽는 이름)

| 필드 | 단위 | 충전 | 방전 | 비고 |
|---|---|:-:|:-:|---|
| `R.mode` | – | `'charging'` | `'discharging'` | |
| `R.cfg` | – | ○ | ○ | 받은 `cfg` 그대로 |
| `R.nC` | kmol/s | ○ | ○ | `cfg.nCO2_feed` / `cfg.nC_dis`와 같아야 함 |
| `R.P_in` | W | ○ | | 셀 전력 + 전기 가열 |
| `R.P_out` | W | | ○ | 셀 발전 − 분리기 − 압축 − 전기 가열 |
| `R.eta_ch` / `R.eta_dis` | – | ○ | ○ | `nC·LHV_C/P_in`, `P_out/(nC·LHV_C)` |
| `R.Qel_tot`, `R.Qrej_tot` | W | ○ | ○ | 전기 가열 합, 방출열 합 (≥ 0) |
| `R.Q_exhaust` | W | | ○ | stream 29 현열 |
| `R.streams` | 표 | ○ | ○ | 열: `No, Desc, T_C, P_bar, n_kmol_s, m_kg_s, x_CO, x_CO2, x_O2, x_N2, x_C` |
| `R.balance` | 표 | ○ | ○ | 열: `Unit, Q_W, W_W, res_C, res_O, res_N, res_E_W` (수지 부호) |
| `R.heat` | 표 | ○ | ○ | 열: `Unit, T_C, Q_MW, Qlink_MW, Qel_MW, Qrej_MW` |
| `R.units` | W, K | ○ | ○ | 필드: `name, Q, T, Qlink, Qel, Qrej` |
| `R.link` | W | ○ | ○ | 필드: `Q, from, to` |
| `R.hex` | W, K | ○ | ○ | 필드와 순서: `name, Q, Qmax, dTmin, Th_in, Th_out, Tc_in, Tc_out` |
| `R.eq` | – | ○ | ○ | 필드: `T_C, K_B, yCO, n_cell_in, res_lnK` (+ 자유) |
| `R.cell` | V, A, W | ○ | ○ | 필드: `E0, E_rev, V, V_tn, I, W` (W = I·V > 0) |
| `R.elec` | W | ○ | ○ | 필드: `W_cell, Qel_tot, W_sep, W_comp` (충전은 W_sep = W_comp = 0) |
| `R.sep` | –, V, A | | ○ | 필드: `xCO2_15, V, I` |

`main.m`이 충전·방전 표를 `[ch.streams; dis.streams]`처럼 한 표로 합치므로 **열 이름과 순서가 같아야** 한다.
필드·열 이름이 틀리면 MATLAB이 접근하거나 표를 합칠 때 바로 오류를 낸다. `check_mode_result`는 그 밖의 단위 착오(nC를 mol/s로, 전력을 MW로, 온도를 °C로 넘긴 경우)와 부호, 수지 잔차를 검사한다.

## [7] 검산 허용오차 (충전 · 방전 같은 기준)

| 항목 | 허용 |
|---|---|
| 원소(C, O, N) 잔차 | ≤ 1e-8 × max(1, 최대 스트림 유량) kmol/s |
| 에너지 잔차 | ≤ 0.1 W + 1e-8 × \|P_in 또는 P_out\| |
| 평형 ln K 잔차 | < 1e-8 |
| 재순환 루프 닫힘 | < 1e-7 kmol/s |

---

## revV4 에서 바뀐 점 (revV3 대비, 코드 반영 완료)

| 항목 | revV3 | revV4 (적용) |
|---|---|---|
| 방전 18 → 19 장치 | Trim unit | **Heater H3** (가열 전력을 전기 가열에 포함) |
| SOEC 가역전압 계산 조성 | stream 5, 12 | **stream 4, 12** |
| SOFC 가역전압 계산 조성 | stream 20, 28 | **stream 19, 27** |

## 과제 가정 밖 계산은 cf. 로 구분

`extended/` 폴더의 계산(손실의 엑서지, 공정도에 없는 추가 열회수, 송풍기 일 추정)은 revV4 공정도·가정 밖의 확장 개념이다.
`main.m` [6] 부록에서만 호출하고, 표·그림·발표에서 항상 **cf.** 로 표시해 본문 (a)~(f) 결과와 섞지 않는다.
(f) 개선안은 (d), (e)에서 다룬 압력 P와 셀 온도 Tcell을 바꾸지 않고, 손실 항목을 직접 줄이는 설계 변수(TB,ch, λ, HEX 유용도, TB,dis)만 바꾼다.
