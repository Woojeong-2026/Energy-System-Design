# 시스템 구성도

각 그림은 `.mmd`(Mermaid 원본)에서 그렸고, 보고서·발표용 `.png`(2배 해상도)와 `.svg`를 같이 둡니다.
아래 코드 블록은 깃허브에서 바로 그림으로 보입니다.

## 1. 코드 구조도

`main.m` → `run_roundtrip(cfg)` → 충전·방전 모델 → Cantera 순서로 호출합니다.
2026-11-28 팀 합의에 따라 물성은 공통 함수(`thermo/`) 대신 **각 모드 파일 안에서 Cantera를 직접 set/get** 합니다.
두 모델의 결과는 `check_mode_result`가 연결 규칙([`docs/interface_rules.md`](../interface_rules.md))대로 넘어왔는지 확인한 뒤 왕복 효율 계산에 씁니다.
점선 상자(`thermo/`, `system/`의 예전 공통 함수)는 충전 코드가 set/get 방식으로 바뀌기 전까지만 쓰입니다.
파란색은 팀원 3, 초록색은 팀원 1, 주황색은 팀원 2 담당입니다.

```mermaid
flowchart TB
    classDef t3 fill:#E8F0FE,stroke:#3B6FD8,color:#13254d
    classDef t1 fill:#E7F6EC,stroke:#2E8B57,color:#123d25
    classDef t2 fill:#FFF1E0,stroke:#D9822B,color:#4a2a07
    classDef cfg fill:#F3F3F3,stroke:#777,color:#222
    classDef old fill:#FAFAFA,stroke:#AAA,color:#777,stroke-dasharray:4 3

    MAIN["main.m<br/>(a)~(f) 전체 재현 · 압력/셀 온도 스윕 · 민감도 · 그림"]:::t3
    CFG["noon_config.m<br/>과제 지정 조건 (P, Tcell, TB, 효율 가정, 상수)"]:::cfg
    RT["system/run_roundtrip.m<br/>run_roundtrip(cfg)<br/>충전+방전 실행 · t_dis/t_ch 맞추기 · η_RT · 손실 내역"]:::t3
    CHK["system/check_mode_result.m<br/>결과 필드 · 단위(kmol/s, W, K) · 부호 검사"]:::t3
    RULE["docs/interface_rules.md<br/>팀 연결 규칙 [1]~[7]<br/>스트림 형식 · 장치 함수 입출력 · 단위 · 부호 · 결과 필드"]:::cfg

    subgraph MODES["모드 모델 (저장소 최상위) — 물성은 파일 안에서 Cantera set/get"]
        direction LR
        CH["run_charging_analysis.m<br/>run_charging_analysis(cfg)<br/>Stream 1~13 · R.P_in · R.eta_ch<br/>(set/get 방식으로 전환 중)"]:::t1
        DIS["run_discharging_analysis.m<br/>run_discharging_analysis(cfg)<br/>Stream 14~29 · R.P_out · R.eta_dis<br/>장치 함수: HEX · heater · gasifier · SOFC · CO2_separator ..."]:::t2
    end

    OLD["thermo/ · system/ 예전 공통 함수<br/>stream_H · hex_counterflow · settle_heat · 표 함수<br/>(충전 코드 전환 후 삭제 예정)"]:::old

    CANTERA[("Cantera 3.0.0 MATLAB toolbox<br/>gri30.yaml (기체) · graphite.yaml (흑연)<br/>set · enthalpy_mole · gibbs_mole · temperature")]:::cfg

    MAIN --> CFG
    MAIN --> RT
    RT --> CH
    RT --> DIS
    RT --> CHK
    RULE -.-> CH
    RULE -.-> DIS
    DIS -- "set / get" --> CANTERA
    CH -- "set / get (전환 후)" --> CANTERA
    CH -. "전환 전까지" .-> OLD
    OLD -.-> CANTERA
```

## 2. 충전 모드 공정 흐름도 (Figure 2(a), Stream 1~13)

노란색은 전력을 쓰거나 내는 장치, 하늘색은 냉각기입니다. 화살표 위 숫자는 스트림 번호입니다.

```mermaid
flowchart LR
    classDef elec fill:#FFF4CC,stroke:#C9A100,color:#3d3000
    classDef unit fill:#E8F0FE,stroke:#3B6FD8,color:#13254d
    classDef store fill:#EDEDED,stroke:#666,color:#222
    classDef cool fill:#E3F4F8,stroke:#2B8FA8,color:#0d3a45

    TANK[("CO2 탱크<br/>25 °C")]:::store
    MIX["혼합기"]:::unit
    HEX1["HEX 1<br/>향류 ε = 0.85"]:::unit
    H1["Heater H1<br/>(전기 가열)"]:::elec
    SOEC["rSOC — SOEC 모드<br/>Tcell = 850 °C<br/>CO2 → CO + ½O2, X = 0.70<br/>V_ch = E_rev + 0.10 V"]:::elec
    TRIM["Trim unit<br/>850 → 650 °C"]:::unit
    RX["Boudouard 반응기 + 고체 분리기<br/>TB,ch = 650 °C<br/>2CO → C(s) + CO2 (평형)"]:::unit
    RC["재순환 냉각기"]:::cool
    CC["탄소 냉각기"]:::cool
    OC["O2 냉각기"]:::cool
    CST[("탄소 저장<br/>25 °C")]:::store
    VENT["O2 방출 밸브"]:::store
    PWR(["전력 입력 P_in"]):::elec

    TANK -- "1  CO2" --> MIX
    MIX -- "2" --> HEX1
    HEX1 -- "3" --> H1
    H1 -- "4  연료극 입구" --> SOEC
    SOEC -- "5  CO/CO2" --> TRIM
    TRIM -- "6" --> RX
    RX -- "7  CO/CO2 (고온측)" --> HEX1
    HEX1 -- "8" --> RC
    RC -- "9  재순환 25 °C" --> MIX
    RX -- "10  C(s)" --> CC
    CC -- "11" --> CST
    SOEC -- "12  순수 O2" --> OC
    OC -- "13" --> VENT
    PWR -.-> SOEC
    PWR -.-> H1
    RX <-. "thermal link<br/>(donor가 20 K 이상 뜨거울 때만)" .-> SOEC
```

## 3. 방전 모드 공정 흐름도 (Figure 2(b), Stream 14~29)

```mermaid
flowchart TB
    classDef elec fill:#FFF4CC,stroke:#C9A100,color:#3d3000
    classDef unit fill:#E8F0FE,stroke:#3B6FD8,color:#13254d
    classDef store fill:#EDEDED,stroke:#666,color:#222
    classDef cool fill:#E3F4F8,stroke:#2B8FA8,color:#0d3a45

    subgraph FUEL["연료측 루프 (CO/CO2, P = 5 bar)"]
        direction LR
        CST[("탄소 저장<br/>25 °C")]:::store
        SEP["CO2 분리기<br/>25 °C 전기화학 펌프"]:::elec
        HEX3["HEX 3<br/>향류 ε = 0.85"]:::unit
        H2["Heater H2"]:::elec
        RX["Boudouard 반응기 (가스화)<br/>TB,dis = 800 °C<br/>C(s) + CO2 → 2CO (평형)"]:::unit
        TRIM["Trim unit<br/>800 → 850 °C"]:::elec
        COOL["냉각기"]:::cool
        TANK[("CO2 탱크")]:::store
    end

    SOFC["rSOC — SOFC 모드<br/>Tcell = 850 °C<br/>CO + ½O2 → CO2, U = 0.80<br/>V_dis = E_rev − 0.10 V"]:::elec
    PWR(["순출력 P_out"]):::elec

    subgraph AIRL["공기측 (O2/N2, 공급 O2 = 양론 × 3)"]
        direction LR
        AIR(["주위 공기<br/>1 bar, 25 °C"]):::store
        COMP["공기 압축기<br/>25 °C 등온 가역"]:::elec
        HEX4["HEX 4<br/>향류 ε = 0.85"]:::unit
        H3["Heater H3"]:::elec
        EXH(["배기"]):::store
    end

    CST -- "14  C(s)" --> RX
    SEP -- "15  재순환" --> HEX3
    HEX3 -- "16" --> H2
    H2 -- "17" --> RX
    RX -- "18" --> TRIM
    TRIM -- "19  연료극 입구" --> SOFC
    SOFC -- "20  고온측" --> HEX3
    HEX3 -- "21" --> COOL
    COOL -- "22" --> SEP
    SEP -- "23  순수 CO2" --> TANK

    AIR -- "24" --> COMP
    COMP -- "25" --> HEX4
    HEX4 -- "26" --> H3
    H3 -- "27  공기극 입구" --> SOFC
    SOFC -- "28  고온측" --> HEX4
    HEX4 -- "29" --> EXH

    SOFC -.-> PWR
    SOFC -. "thermal link<br/>셀 발열 → 가스화 흡열" .-> RX
```
