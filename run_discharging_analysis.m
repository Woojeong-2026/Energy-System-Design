function R = run_discharging_analysis(cfg, th)
% RUN_DISCHARGING_ANALYSIS  방전 모드 (Stream 14~29) - 교수님 수업 방식 + 팀 연결 규칙
%
%   R = run_discharging_analysis()         : 기준 조건 계산 + 결과 화면 출력
%   R = run_discharging_analysis(cfg)      : 조건 cfg 로 계산, 출력 없이 R 반환
%   R = run_discharging_analysis(cfg, th)  : run_roundtrip.m 호출 형식 호환용
%                                            (th 는 받기만 하고 쓰지 않는다. 물성은 이 파일에서 set/get)
%
% 기준 문서: Term_Project_2026_Noon_Energy_revV4.pdf
%   - 18 -> 19 는 Trim unit 이 아니라 Heater H3 (revV4 Figure 2 수정)
%   - SOFC 가역전압은 stream 19 (연료극 입구), 27 (공기극 입구) 조성으로 계산 (revV4 문구 수정)
%
% ======================================================================
%  팀 연결 규칙 (충전/방전 파일이 서로 만나는 지점의 약속)
% ======================================================================
%  [1] 공통 설정 : 과제 조건은 모두 noon_config.m 에서 가져온다. 이 파일 안에 조건 숫자를 쓰지 않는다.
%  [2] 물성      : 팀 thermo/ 함수는 쓰지 않고, 각 모드 파일에서 Cantera 를 직접 set/get 한다.
%                  기체 'gri30.yaml', 고체 탄소 'graphite.yaml' (과제 지정)
%  [3] 스트림 형식 (교수님 방식 구조체)
%        stream.T       온도 [K]
%        stream.P       압력 [Pa]
%        stream.X       몰분율, gri30.yaml 화학종 순서의 NSP x 1 열벡터 (합 = 1)
%        stream.moleFR  전체 몰유량 [kmol/s]        <- 성분별 유량 = moleFR * X
%        stream.phase   'gas' 또는 'graphite'     <- 고체 탄소 스트림 구분용 (충전 담당과 확인할 것)
%                       graphite 스트림은 X = zeros(NSP,1), moleFR = 탄소 유량 [kmol/s]
%  [4] 장치 함수 입출력 순서
%        [출구 스트림들, Q, W, 상세] = 장치(입구 스트림들, 운전 조건..., Cantera 객체)
%        - 입구/출구 스트림은 각각 스트림 번호 오름차순
%          (교수님: [stream3, stream8] = HEX1(stream2, stream7))
%        - 그다음 Q [W], W [W] 를 스칼라로 (해당 없는 항은 생략), 마지막에 상세 정보 구조체
%  [5] 열/전력 단위와 부호
%        - 단위는 W (표 출력만 MW 로 변환)
%        - 수지 부호 (장치 함수의 Q, W 와 수지표):  Q > 0 장치로 들어가는 열,  W > 0 장치로 들어가는 전력
%              에너지수지  Q + W = sum(H_out) - sum(H_in)
%              -> 발전하는 SOFC 의 W 는 음수
%        - 성능표 부호 (R.elec, R.P_out 등 보고값): 소비/발전 모두 양수 크기로 보고
%              R.elec.W_cell = SOFC 발전 전력 (> 0), R.elec.W_sep / W_comp / Qel_tot = 소비 (> 0)
%              R.P_out = 방전 순출력 (> 0 이면 순발전)
%  [6] 통합 결과 : run_roundtrip.m / main.m 이 읽는 이름과 형식을 그대로 따른다
%        R.P_out [W], R.nC [kmol/s], R.units (name, Q, T, Qlink, Qel, Qrej [W]), R.Q_exhaust [W],
%        R.streams / R.balance / R.heat (충전 쪽 표와 같은 열 이름), R.hex (1x1 씩, 충전과 같은 필드 순서),
%        R.eq, R.cell, R.sep, R.elec, R.link, R.Qel_tot, R.Qrej_tot, R.eta_dis
%  [7] 검산 허용오차 (충전 코드와 같은 기준)
%        원소 잔차   <= 1e-8 x max(1, 최대 스트림 유량)  [kmol/s]
%        에너지 잔차 <= 0.1 W + 1e-8 x |P_out|          [W]
%        평형 ln K 잔차 < 1e-8,  재순환 루프 닫힘 < 1e-7 kmol/s
%
% ======================================================================
%  계산의 생각 순서 (수업에서 하신 방식)
% ======================================================================
%  스트림 하나를 "정의한다" = T, P, X, moleFR 을 모두 아는 것.
%    - 혼합물은 조성 X 를 알면, 독립인 세기 성질 2개로 상태가 정해진다 (상태 원리).
%    - 이상기체에서 h 는 T, X 만의 함수라 T 와 h 는 독립이 아니다.
%      그래서 T 를 모를 때는 (h, P, X) 로 set 하고 temperature(gas) 로 T 를 꺼낸다.
%  네 가지 도구
%    (1) 성분/원자 수지 -> moleFR, X     (2) 압력손실 무시 -> P
%    (3) 에너지수지 Q + W = sum(H_out) - sum(H_in)
%          출구 T 가 지정된 장치 (히터, 쿨러, 등온 반응기, 등온 셀) -> Q 를 구한다
%          단열이고 일이 없는 장치 (열교환기)                     -> 출구 T 를 구한다
%    (4) 화학평형 (K_B), 전기화학 (패러데이, 네른스트) -> 반응 장치의 조성 변화, 전력
%  [1단계] 조성과 유량을 먼저 푼다.
%    반응이 일어나는 가스화기(800 degC)와 셀(850 degC)이 둘 다 등온 장치라 K_B 가 상수로 정해지고,
%    질량수지 + 평형식만으로 모든 스트림의 X, moleFR 이 나온다.
%  [2단계] 장치 함수를 흐름 순서대로 부르며 온도와 열/일을 구한다.
%    stream 20, 28 은 셀 출구라 T = T_cell 이고 조성은 1단계에서 정해지므로 미리 만든다
%    (교수님 충전 코드 HEX1(stream2, stream7) 에서 stream7 이 미리 알려져 있던 것과 같은 구조).
%    장치 함수가 계산한 20, 28, 15 번이 미리 만든 값과 같은지 잔차로 확인한다.
%  (내부 계산) Cantera 의 set(gas,'H',h,...) 는 질량 기준 h [J/kg] 이므로
%    엔탈피 유량은 H = mdot * h_mass,  mdot = moleFR * (평균 분자량) 으로 계산한다.

%% 0. 입력 조건 (규칙 [1]: noon_config 에서만) ============================
if nargin < 1 || isempty(cfg)
    assert(exist('noon_config', 'file') == 2, ...
        'noon_config.m 을 찾을 수 없습니다. 팀 저장소 최상위 폴더에서 실행하세요.');
    cfg = noon_config();
end
showResults = (nargin == 0);           % 인자 없이 실행했을 때만 결과 출력

assert(cfg.P_bar >= cfg.P0_bar, '운전 압력은 주위 압력 이상이어야 합니다.');
assert(cfg.U_sofc > 0 && cfg.U_sofc < 1, 'SOFC CO 산화율은 0 과 1 사이여야 합니다.');
assert(cfg.eff_hex > 0 && cfg.eff_hex <= 1, '열교환기 유용도는 (0, 1] 이어야 합니다.');
assert(abs(cfg.xO2_air + cfg.xN2_air - 1) < 1e-12, '공기 O2 + N2 몰분율의 합은 1 이어야 합니다.');
assert(cfg.nC_dis > 0 && cfg.lambda_O2 >= 1, '탄소 소비량 > 0, 공기비 >= 1 이어야 합니다.');

T_amb  = cfg.T0_C + 273.15;            % 주위 / 저장 온도 [K]
P_amb  = cfg.P0_bar*1e5;               % 주위 압력 [Pa] (압축 전 공기, 벤트 후 배기)
P_op   = cfg.P_bar*1e5;                % 시스템 운전 압력 P [Pa]
p0     = cfg.p0;                       % 표준압력 p° = 1 bar [Pa]
T_cell = cfg.Tcell_C + 273.15;         % 셀 온도 [K]
T_B    = cfg.TBdis_C + 273.15;         % 방전 Boudouard 반응기(가스화기) 온도 [K]
U_sofc = cfg.U_sofc;                   % SOFC 에서 산화되는 CO 비율
n_sep  = cfg.nC_dis;                   % 분리기가 빼내는 CO2 [kmol/s] (= 탄소 소비량)
eff    = cfg.eff_hex;                  % 열교환기 유용도
Ru     = cfg.Ru;                       % 기체상수 [J/(kmol K)]
F      = cfg.F;                        % 패러데이 상수 [C/mol]

%% 0-1. Cantera 객체 (규칙 [2]: 이 파일에서 직접 set/get) ==================
gas    = Solution('gri30.yaml');       % CO, CO2, O2, N2 를 포함한 53 종 이상기체 혼합물
carbon = Solution('graphite.yaml');    % 고체 탄소 (흑연, 활동도 1)
NSP    = nSpecies(gas);                % 화학종 수 -> 스트림 X 는 NSP x 1
iCO    = speciesIndex(gas, 'CO');
iCO2   = speciesIndex(gas, 'CO2');
iO2    = speciesIndex(gas, 'O2');
iN2    = speciesIndex(gas, 'N2');

%% 1단계. 재순환 루프의 조성 / 유량 (미지수 a, b, c) =====================
%  Stream 15 (재순환) : CO = a, CO2 = b     [kmol/s]
%  가스화 반응진행도   : c  (C + CO2 -> 2CO 가 c kmol/s 만큼)
%    15 -> 17 : 반응 없음                    CO = a,            CO2 = b
%    18       : 가스화 c 만큼               CO = a + 2c,       CO2 = b - c
%    20 -> 22 : SOFC 에서 CO 의 U 만큼 산화  CO = (1-U)(a+2c),  CO2 = b - c + U(a+2c)
%    15'      : 분리기가 CO2 n_sep 제거      CO = (1-U)(a+2c),  CO2 = b - c + U(a+2c) - n_sep
%  식 1 : CO 닫힘    a = (1-U)(a+2c)
%  식 2 : CO2 닫힘   b = b - c + U(a+2c) - n_sep
%  식 3 : 평형       K_B = (y_CO2 P/p°) / (y_CO P/p°)^2   (stream 18)
%  -> 미지수 3 개, 식 3 개. 이 모델은 solver 없이 차례로 풀린다.
%
%  (1) 식 1, 2 를 연립하면 c = n_sep  (정상상태 탄소수지: 들어온 탄소 14 = 나간 탄소 23)
%  (2) 식 1 에 대입하면    a = 2c(1-U)/U
%  (3) stream 18 의 CO 를 m = a + 2c (= 2c/U), CO2 를 x = b - c 라 두면 식 3 은
%          x (m + x) (p°/P) = K_B m^2   ->   x^2 + m x - K' m^2 = 0,   K' = K_B (P/p°)
%      양의 근   x = m (sqrt(1 + 4K') - 1)/2 = 2 K' m / (1 + sqrt(1 + 4K'))
%      (뒤의 꼴은 K' 가 작을 때 비슷한 두 수의 뺄셈을 피하려고 분모를 유리화한 것)
%      ->  b = x + c

% 평형상수 K_B (석출 방향 2CO -> C(s) + CO2, 교수님 필기와 같은 방향)
%   dG°_B = g°_C + g°_CO2 - 2 g°_CO,   K_B = exp(-dG°_B / (R T))
dG_B = g0_carbon(carbon, T_B, p0) + g0_gas(gas, 'CO2', T_B, p0) - 2*g0_gas(gas, 'CO', T_B, p0); % [J/kmol]
K_B  = exp(-dG_B/(Ru*T_B));

nC = cfg.nC_dis;                              % 과제 지정: 탄소 소비량 [kmol/s] (= stream 14 공급량)
c  = n_sep;                                   % (1) 탄소수지
a  = 2*c*(1 - U_sofc)/U_sofc;                 % (2) CO 닫힘
m  = a + 2*c;                                 %     stream 18 CO
Kp = K_B*(P_op/p0);                           %     K' = K_B (P/p°)
x  = 2*Kp*m/(1 + sqrt(1 + 4*Kp));             % (3) stream 18 CO2 (평형)
b  = x + c;                                   %     stream 15 CO2

% 세 식을 다시 대입해서 정말 0 이 되는지 확인 (해석해 검산)
res_loop_eq = loop_equations([a; b; c], U_sofc, n_sep, K_B, P_op, p0);
assert(max(abs(res_loop_eq)) < 1e-10, '재순환 루프 식이 만족되지 않습니다.');
assert(abs(c - nC) < 1e-12, '가스화되는 탄소와 지정한 탄소 공급량이 다릅니다.');
assert(a > 0 && b > c && c > 0, '루프 해가 물리적으로 맞지 않습니다 (음의 유량).');

y18_CO  = (a + 2*c)/(a + b + c);
y18_CO2 = (b - c)/(a + b + c);
res_lnK = log((y18_CO2*P_op/p0)/(y18_CO*P_op/p0)^2) - log(K_B);   % 평형 잔차

%% 1단계 (계속). 공기측 조성 / 유량 =====================================
%  SOFC 반응 CO + 1/2 O2 -> CO2 : 산화되는 CO 의 절반만큼 O2 필요
%  공급 O2 = (양론 O2) x lambda_O2,  공기 = O2 / xO2
n_COrxn    = U_sofc*(a + 2*c);                 % SOFC 에서 산화되는 CO [kmol/s]
nO2_stoich = n_COrxn/2;                         % 양론 O2 [kmol/s]
nO2_air    = cfg.lambda_O2*nO2_stoich;          % 공급 O2 [kmol/s]
n_air      = nO2_air/cfg.xO2_air;               % 공급 공기 총량 [kmol/s]
nN2_air    = n_air*cfg.xN2_air;                 % 공급 N2 [kmol/s]

%% 1단계 결과로 미리 정할 수 있는 스트림 (규칙 [3] 형식) ================
% 교수님 코드: stream1.X = zeros(NSP,1); stream1.X(iCO2) = 1;
stream14 = make_carbon_stream(T_amb, P_op, nC, NSP);         % 저장 탄소 (25 degC), 과제 지정 유량

n15 = zeros(NSP, 1);  n15(iCO) = a;  n15(iCO2) = b;           % 재순환 (25 degC, 분리기 등온)
stream15 = make_gas_stream(T_amb, P_op, n15);

n20 = zeros(NSP, 1);                                          % SOFC 연료극 출구 (T = T_cell)
n20(iCO)  = (1 - U_sofc)*(a + 2*c);
n20(iCO2) = (b - c) + U_sofc*(a + 2*c);
stream20 = make_gas_stream(T_cell, P_op, n20);

n24 = zeros(NSP, 1);  n24(iO2) = nO2_air;  n24(iN2) = nN2_air;           % 주위 공기 (1 bar)
stream24 = make_gas_stream(T_amb, P_amb, n24);

n28 = zeros(NSP, 1);  n28(iO2) = nO2_air - nO2_stoich;  n28(iN2) = nN2_air; % SOFC 공기극 출구
stream28 = make_gas_stream(T_cell, P_op, n28);

%% 2단계. 장치 함수를 흐름 순서대로 호출 (규칙 [4]: 스트림 -> Q -> W -> 상세) ==
[stream25, Q_comp, W_comp]       = air_compressor(stream24, P_op, Ru, gas);
[stream16, stream21, Q_HEX3, hx3] = HEX(stream15, stream20, eff, gas);
[stream17, Q_H2]                 = heater(stream16, T_B, gas);
[stream18, Q_gas, gasif]         = gasifier(stream14, stream17, T_B, K_B, p0, gas, carbon);
[stream19, Q_H3fuel]             = heater(stream18, T_cell, gas);          % revV4: Trim -> Heater H3
[stream26, stream28b, Q_HEX4, hx4] = HEX(stream25, stream28, eff, gas);    % 28b = 밸브 전
[stream27, Q_H3air]              = heater(stream26, T_cell, gas);
[stream20c, stream28c, Q_SOFC, W_SOFC, sofc] = SOFC(stream19, stream27, U_sofc, cfg.dV_loss, p0, Ru, F, gas);
[stream22, Q_cool]               = cooler(stream21, T_amb, gas);
[stream15c, stream23, Q_sep, W_sep, sep] = CO2_separator(stream22, n_sep, Ru, F, gas);
[stream29]                       = vent_valve(stream28b, P_amb, gas);

hx3.name = "HEX 3";  hx4.name = "HEX 4";

% 성능표 부호 (규칙 [5]): 발전/소비를 양수 크기로
W_cell_gen = -W_SOFC;                     % SOFC 발전 전력 [W] (> 0)

% 미리 만든 20, 28, 15 와 장치 함수가 계산한 값이 같은지 (루프 닫힘)
res_tear20 = max(abs(stream20c.moleFR*stream20c.X - stream20.moleFR*stream20.X));
res_tear28 = max(abs(stream28c.moleFR*stream28c.X - stream28.moleFR*stream28.X));
res_tear15 = max(abs(stream15c.moleFR*stream15c.X - stream15.moleFR*stream15.X));
res_loop   = max([res_tear20 res_tear28 res_tear15]);
assert(res_loop < 1e-7, '재순환 루프가 닫히지 않았습니다.');
assert(abs(gasif.xi - nC) < 1e-9, '가스화기에서 평형으로 구한 진행도가 지정 탄소 공급량과 다릅니다.');
assert(abs(res_lnK) < 1e-8, 'stream 18 이 Boudouard 평형을 만족하지 않습니다.');
assert(hx3.dTmin > 0 && hx4.dTmin > 0, '열교환기 내부에서 고온측/저온측 온도가 역전됩니다.');

%% 3. Thermal link 와 전기 가열 / 방출열 정산 ============================
%  장치별 열부하 Q (수지 부호: + 가열 필요, - 냉각 필요)
unitNames = ["Heater H2"; "Carbon gasifier"; "Heater H3 (fuel 18-19)"; "SOFC"; ...
             "Heater H3 (air 26-27)"; "Cooler 21-22"; "CO2 separator"; "Air compressor"];
unitQ = [Q_H2; Q_gas; Q_H3fuel; Q_SOFC; Q_H3air; Q_cool; Q_sep; Q_comp];
unitT = [NaN; T_B; NaN; T_cell; NaN; NaN; T_amb; T_amb];   % 등온 장치만 온도 표기
units = struct('name', cellstr(unitNames), 'Q', num2cell(unitQ), 'T', num2cell(unitT));
for k = 1:numel(units), units(k).name = unitNames(k); end
iCell = 4;  iRx = 2;                                       % SOFC, 가스화기의 위치
[units, link] = thermal_link(units, iCell, iRx, cfg);

Qel_tot  = sum([units.Qel]);                               % 전기 저항 가열 합계 [W]
Qrej_tot = sum([units.Qrej]);                              % 방출열 합계 [W]

%% 4. 방전 순출력과 효율 (성능표 부호) ====================================
%  P_out = (SOFC 발전) - (분리기 소비) - (공기 압축 소비) - (전기 가열)
P_out   = W_cell_gen - W_sep - W_comp - Qel_tot;
eta_dis = P_out/(nC*cfg.LHV_C);                            % 방전 효율 = E_out / (N_C LHV_C)
res_power = W_cell_gen - (P_out + W_sep + W_comp + Qel_tot);   % 전력 항목 합 점검

% Stream 29 가 25 degC 보다 뜨겁게 버려지면서 가져가는 현열 (손실 내역용)
s29_amb = stream29;  s29_amb.T = T_amb;
Q_exhaust = H_flow(stream29, gas) - H_flow(s29_amb, gas);

%% 5. 스트림 표 (과제 a) =================================================
st = cell(29, 1);   % st{번호} = 해당 스트림
st{14} = stream14;  st{15} = stream15;  st{16} = stream16;  st{17} = stream17;
st{18} = stream18;  st{19} = stream19;  st{20} = stream20;  st{21} = stream21;
st{22} = stream22;  st{23} = stream23;  st{24} = stream24;  st{25} = stream25;
st{26} = stream26;  st{27} = stream27;  st{28} = stream28;  st{29} = stream29;
desc = strings(29, 1);
desc(14:29) = ["Stored carbon"; "Recycle CO/CO2"; "After HEX 3 (cold)"; "After H2 (reactor in)"; ...
               "Gasifier outlet"; "After H3 (SOFC fuel in)"; "SOFC fuel outlet"; "After HEX 3 (hot)"; ...
               "After cooler"; "Pure CO2 to storage"; "Ambient air"; "Compressed air"; ...
               "After HEX 4 (cold)"; "After H3 (SOFC air in)"; "SOFC air outlet"; "Vented exhaust"];
streams = stream_table(st, 14:29, desc, gas, carbon, [iCO iCO2 iO2 iN2]);   % 충전 표와 같은 열 이름
H_MW = zeros(16, 1);
for k = 14:29, H_MW(k - 13) = H_flow(st{k}, gas, carbon)*1e-6; end
streams_detail = [streams, table(H_MW)];               % 발표/검산용 (+ 엔탈피 유량)

%% 6. 장치별 / 전체 원소수지와 에너지수지 (과제 a, 수지 부호) ============
%  {장치, 입구 번호, 출구 번호, Q [W], W [W]}
%  에너지 잔차 = sum(H_in) + Q + W - sum(H_out),  원소 잔차 = 원자 유량 in - out
U = { ...
    "HEX 3",                [15 20], [16 21], 0,         0; ...
    "Heater H2",            16,      17,      Q_H2,      0; ...
    "Carbon gasifier",      [14 17], 18,      Q_gas,     0; ...
    "Heater H3 (fuel)",     18,      19,      Q_H3fuel,  0; ...
    "SOFC",                 [19 27], [20 28], Q_SOFC,    W_SOFC; ...
    "Cooler 21-22",         21,      22,      Q_cool,    0; ...
    "CO2 separator",        22,      [15 23], Q_sep,     W_sep; ...
    "Air compressor",       24,      25,      Q_comp,    W_comp; ...
    "HEX 4 + vent valve",   [25 28], [26 29], 0,         0; ...
    "Heater H3 (air)",      26,      27,      Q_H3air,   0; ...
    "DISCHARGING SYSTEM",   [14 24], [23 29], -Qrej_tot, -P_out};
balance = balance_table(st, U, gas, carbon);

% 규칙 [7] 허용오차 점검 (충전 코드와 같은 기준)
n_max   = max(cellfun(@(s) s.moleFR, st(14:29)));
tol_atm = 1e-8*max(1, n_max);
tol_E   = 0.1 + 1e-8*abs(P_out);
res_atm = max(abs([balance.res_C; balance.res_O; balance.res_N]));
res_E   = max(abs(balance.res_E_W));
assert(res_atm <= tol_atm, '원소수지 잔차가 허용오차를 넘습니다 (%.2e kmol/s).', res_atm);
assert(res_E <= tol_E, '에너지수지 잔차가 허용오차를 넘습니다 (%.2e W).', res_E);

% 전체 시스템 잔차 요약 (과제 a: "Show numerical residuals for the complete system")
MWgas = molecularWeights(gas);                         % [kg/kmol]
m_in  = nC*meanMolecularWeight(carbon) + stream24.moleFR*(MWgas'*stream24.X);
m_out = stream23.moleFR*(MWgas'*stream23.X) + stream29.moleFR*(MWgas'*stream29.X);
E_scale = abs(H_flow(stream14, gas, carbon)) + abs(H_flow(stream24, gas)) ...
        + abs(H_flow(stream23, gas)) + abs(H_flow(stream29, gas)) + abs(P_out) + Qrej_tot;
residuals = struct( ...
    'elements_kmol_s', [balance.res_C(end); balance.res_O(end); balance.res_N(end)], ... % C, O, N
    'mass_kg_s',       m_in - m_out, ...
    'energy_W',        balance.res_E_W(end), ...
    'energy_relative', balance.res_E_W(end)/E_scale, ...
    'electric_W',      res_power, ...
    'equilibrium_lnK', res_lnK, ...
    'loop_kmol_s',     res_loop, ...
    'max_unit_atom_kmol_s', res_atm, ...
    'max_unit_energy_W',    res_E);

%% 7. 결과 구조체 (규칙 [6]: run_roundtrip.m / main.m 이 읽는 이름 그대로) ===
heat = table(unitNames, ([units.T]' - 273.15), [units.Q]'*1e-6, [units.Qlink]'*1e-6, ...
             [units.Qel]'*1e-6, [units.Qrej]'*1e-6, ...
             'VariableNames', {'Unit', 'T_C', 'Q_MW', 'Qlink_MW', 'Qel_MW', 'Qrej_MW'});

R.mode    = 'discharging';
R.cfg     = cfg;
R.st      = st;                          % 스트림 구조체 (규칙 [3] 형식), st{번호}
R.streams = streams;                     % 충전 표와 같은 열 이름
R.streams_detail = streams_detail;       % + 엔탈피 유량 H_MW
R.balance = balance;                     % 수지 부호, W 단위
R.residuals = residuals;
R.units   = units;                       % W 단위
R.heat    = heat;                        % MW 단위 (표)
R.link    = link;                        % link.Q [W]
R.hex     = [hex_fields(hx3); hex_fields(hx4)];   % 각 1x1, 충전 R.hex 와 같은 필드 순서
R.eq      = struct('T_C', cfg.TBdis_C, 'dG', dG_B/1000, 'K_B', K_B, ...
                   'yCO', y18_CO, 'yCO2', y18_CO2, 'res_lnK', res_lnK, ...
                   'n_recycle', stream15.moleFR, 'n_cell_in', stream19.moleFR, ...
                   'X_pass', c/b, 'a', a, 'b', b, 'c', c, 'K_gas', 1/K_B);
R.cell    = struct('E0', sofc.E0, 'E_rev', sofc.E_rev, 'V', sofc.V, ...
                   'V_tn', sofc.V_tn, 'I', sofc.I, 'W', W_cell_gen, ...
                   'W_voltage_loss', sofc.I*cfg.dV_loss);    % 성능표 부호 (발전 > 0)
R.sep     = struct('xCO2_15', sep.y_CO2, 'V', sep.E, 'I', sep.I, 'W', W_sep);
R.elec    = struct('W_cell', W_cell_gen, 'Qel_tot', Qel_tot, 'W_sep', W_sep, 'W_comp', W_comp);
R.duties  = struct('H2', Q_H2, 'gasifier', Q_gas, 'H3_fuel', Q_H3fuel, 'SOFC', Q_SOFC, ...
                   'H3_air', Q_H3air, 'cooler', Q_cool, 'separator', Q_sep, 'compressor', Q_comp, ...
                   'HEX3', Q_HEX3, 'HEX4', Q_HEX4);   % 수지 부호 [W] (HEX 는 내부 전달열)
R.Qel_tot   = Qel_tot;                   % [W]
R.Qrej_tot  = Qrej_tot;                  % [W]
R.Q_exhaust = Q_exhaust;                 % [W]
R.P_out     = P_out;                     % [W]
R.nC        = nC;                        % [kmol/s]
R.eta_dis   = eta_dis;                   % [-]

%% 8. 단독 실행 시 결과 출력 ============================================
if showResults
    MW = 1e-6;
    fprintf('\n=========== DISCHARGING (P = %g bar, Tcell = %g degC, TB,dis = %g degC) ===========\n', ...
            cfg.P_bar, cfg.Tcell_C, cfg.TBdis_C);
    fprintf('\n[1단계] 재순환 루프 (해석해)\n');
    fprintf('  dG°_B = %.4f kJ/mol,  K_B(%.0f degC) = %.5f\n', dG_B/1e6, cfg.TBdis_C, K_B);
    fprintf('  a (CO in 15)  = %.6f kmol/s\n', a);
    fprintf('  b (CO2 in 15) = %.6f kmol/s\n', b);
    fprintf('  c (gasified)  = %.6f kmol/s   (= 분리기 CO2 %.3f : 탄소수지)\n', c, n_sep);
    fprintf('  stream 18: y_CO = %.4f, y_CO2 = %.4f\n', y18_CO, y18_CO2);

    fprintf('\n[스트림 표] (H_MW = 엔탈피 유량)\n');  disp(streams_detail);

    fprintf('[열교환기]\n');
    for h = [hx3 hx4]
        fprintf('  %s: Q = %.3f MW (Q_max = %.3f MW, 한계 = %s측)\n', h.name, h.Q*MW, h.Qmax*MW, h.limit);
        fprintf('         고온측 %.1f -> %.1f degC, 저온측 %.1f -> %.1f degC, 최소 온도차 %.1f K\n', ...
                h.Th_in-273.15, h.Th_out-273.15, h.Tc_in-273.15, h.Tc_out-273.15, h.dTmin);
    end

    fprintf('\n[SOFC] (stream 19, 27 조성 사용)\n');
    fprintf('  E° = %.4f V, E_rev = %.4f V, V = %.4f V, V_tn = %.4f V\n', sofc.E0, sofc.E_rev, sofc.V, sofc.V_tn);
    fprintf('  I = %.4e A, 발전 %.3f MW, Q_SOFC = %.3f MW\n', sofc.I, W_cell_gen*MW, Q_SOFC*MW);
    fprintf('[CO2 분리기] y_CO2,15 = %.4f, E_sep = %.5f V, W_sep = %.3f MW\n', sep.y_CO2, sep.E, W_sep*MW);
    fprintf('[공기 압축기] n_air = %.4f kmol/s, W_comp = %.3f MW\n', stream24.moleFR, W_comp*MW);

    fprintf('\n[열부하 / thermal link / 전기 가열 / 방출열] [MW]\n');  disp(heat);
    fprintf('  thermal link: %.3f MW (%s -> %s)\n', link.Q*MW, link.from, link.to);
    fprintf('  Heater H3 합계 = %.3f MW (연료측 %.3f + 공기측 %.3f)\n', ...
            (units(3).Qel + units(5).Qel)*MW, units(3).Qel*MW, units(5).Qel*MW);

    fprintf('\n[방전 순출력] (성능표 부호: 발전 +, 소비 -)\n');
    fprintf('  SOFC 발전        : %+9.3f MW\n',  W_cell_gen*MW);
    fprintf('  CO2 분리기       : %+9.3f MW\n', -W_sep*MW);
    fprintf('  공기 압축        : %+9.3f MW\n', -W_comp*MW);
    fprintf('  전기 가열 합계   : %+9.3f MW\n', -Qel_tot*MW);
    fprintf('  P_out            : %+9.3f MW\n',  P_out*MW);
    fprintf('  eta_dis = P_out / (n_C LHV_C) = %.2f %%\n', 100*eta_dis);
    fprintf('  방출열 %.3f MW, 배기(29) 현열 %.3f MW, 0.10 V 손실 %.3f MW\n', ...
            Qrej_tot*MW, Q_exhaust*MW, sofc.I*cfg.dV_loss*MW);

    fprintf('\n[장치별 원소 / 에너지 수지 잔차] (수지 부호, W)\n');  disp(balance);
    fprintf('[전체 시스템 잔차]  (허용: 원소 %.0e kmol/s, 에너지 %.2f W)\n', tol_atm, tol_E);
    fprintf('  C / O / N 원자 = %.2e / %.2e / %.2e kmol/s\n', residuals.elements_kmol_s);
    fprintf('  질량           = %.2e kg/s\n', residuals.mass_kg_s);
    fprintf('  에너지         = %.2e W (상대 %.1e)\n', residuals.energy_W, residuals.energy_relative);
    fprintf('  전력 항목 합   = %.2e W\n', residuals.electric_W);
    fprintf('  평형 ln K      = %.2e\n', residuals.equilibrium_lnK);
    fprintf('  루프 닫힘      = %.2e kmol/s\n', residuals.loop_kmol_s);
end
end


%% =====================================================================
%  1단계 식, 스트림 만들기 (규칙 [3]), 물성 set/get (규칙 [2])
%  =====================================================================
function Fv = loop_equations(x, U, n_sep, K_B, P, p0)
% 재순환 루프의 세 식 (x = [a; b; c]). 해석해를 대입해 세 식이 0 이 되는지 검산하는 데 쓴다.
%   식 3 은 나눗셈 없이 곱한 꼴로 썼다.
%   (y_CO2 P/p°) = K_B (y_CO P/p°)^2   <=>   (CO2_18)(n_18)(p°/P) - K_B (CO_18)^2 = 0
    a = x(1);  b = x(2);  c = x(3);
    CO_18  = a + 2*c;                  % stream 18 CO
    CO2_18 = b - c;                    % stream 18 CO2
    n_18   = a + b + c;                % stream 18 전체
    Fv = zeros(3, 1);
    Fv(1) = a - (1 - U)*CO_18;                              % 식 1: CO 닫힘
    Fv(2) = b - (CO2_18 + U*CO_18 - n_sep);                 % 식 2: CO2 닫힘
    Fv(3) = CO2_18*n_18*(p0/P) - K_B*CO_18^2;               % 식 3: 평형
end

function s = make_gas_stream(T, P, n)
% 성분별 몰유량 벡터 n (NSP x 1) [kmol/s] -> 규칙 [3] 형식의 기체 스트림
    s.T = T;                % [K]
    s.P = P;                % [Pa]
    s.X = n/sum(n);         % 몰분율 (gri30 화학종 순서)
    s.moleFR = sum(n);      % 전체 몰유량 [kmol/s]
    s.phase = 'gas';
end

function s = make_carbon_stream(T, P, nC, NSP)
% 규칙 [3] 형식의 고체 탄소 스트림. X 는 기체 조성이 아니므로 0 벡터.
    s.T = T;  s.P = P;  s.X = zeros(NSP, 1);  s.moleFR = nC;  s.phase = 'graphite';
end

function H = H_flow(s, gas, carbon)
% 스트림의 엔탈피 유량 H = mdot * h_mass [W]   (set 으로 상태를 맞추고 get 으로 꺼낸다)
%   Cantera 엔탈피는 생성엔탈피를 포함한 절대값이라 반응열이 자동으로 들어간다.
    if strcmp(s.phase, 'graphite')
        set(carbon, 'T', s.T, 'P', s.P);
        H = s.moleFR*meanMolecularWeight(carbon)*enthalpy_mass(carbon);
    else
        set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
        H = s.moleFR*meanMolecularWeight(gas)*enthalpy_mass(gas);
    end
end

function T = T_from_H(H, s, gas)
% 에너지수지로 얻은 엔탈피 유량 H [W] -> 온도 [K]
%   X, P 는 그대로이고 h = H/mdot 이므로 (h, P, X) 로 상태가 정해진다.
%   교수님 코드: set(gas,'H',h2,'P',stream2.P,'X',stream2.X); temperature(gas)
    set(gas, 'T', s.T, 'P', s.P, 'X', s.X);          % 조성을 먼저 맞춘다
    mdot = s.moleFR*meanMolecularWeight(gas);          % [kg/s]
    set(gas, 'H', H/mdot, 'P', s.P);                   % (h [J/kg], P) 로 상태 결정
    T = temperature(gas);
end

function g = g0_gas(gas, name, T, p0)
% 순수 기체의 표준 몰 Gibbs 에너지 g°(T) [J/kmol] (1 bar 순수 성분 상태)
    set(gas, 'T', T, 'P', p0, 'X', [name ':1']);
    g = gibbs_mole(gas);
end

function g = g0_carbon(carbon, T, p0)
% 흑연의 표준 몰 Gibbs 에너지 g°(T) [J/kmol]
    set(carbon, 'T', T, 'P', p0);
    g = gibbs_mole(carbon);
end


%% =====================================================================
%  장치 함수 (규칙 [4]: [출구 스트림(번호 오름차순), Q, W, 상세] = 장치(입구 스트림(번호 오름차순), ...))
%  Q, W 는 수지 부호 [W]: 장치로 들어가면 +
%  =====================================================================
function [s_out, Q, W] = air_compressor(s_in, P_out, Ru, gas)
% 공기 압축기 24 -> 25 : 가역 등온 압축 (25 degC)
%   그대로 : moleFR, X, T (등온)      바뀜 : P (1 bar -> P)
%   식     : 이상기체 h = h(T) 이므로 H25 = H24  ->  Q + W = 0  ->  Q = -W
%            가역 등온이므로 Q = T dS = T (-n R ln(P2/P1))  ->  W = n R T ln(P2/P1)  (> 0, 소비)
    s_out = s_in;  s_out.P = P_out;
    W = s_in.moleFR*Ru*s_in.T*log(P_out/s_in.P);
    Q = H_flow(s_out, gas) - H_flow(s_in, gas) - W;          % = -W (열 방출)
end

function [cold_out, hot_out, Q_transfer, hx] = HEX(cold_in, hot_in, eff, gas)
% 단열 향류 열교환기 (HEX 3: 15, 20 -> 16, 21 /  HEX 4: 25, 28 -> 26, 29)
%   방전에서는 두 열교환기 모두 저온측 입구 번호가 더 작아서 (cold, hot) 순서 = 번호 오름차순.
%   장치 경계의 Q = W = 0 (단열). Q_transfer 는 고온측 -> 저온측 내부 전달열 [W] (> 0).
%   그대로 : 양쪽 모두 moleFR, X, P      바뀜 : T 만
%   식     : Q_max = min( 고온측이 Tc,in 까지 식을 때 내놓는 열 ,
%                         저온측이 Th,in 까지 데워질 때 받는 열 )   (입구 엔탈피 기준)
%            Q = eff * Q_max,  H_c,out = H_c,in + Q,  H_h,out = H_h,in - Q  ->  (h, P, X) 로 출구 T
    assert(hot_in.T > cold_in.T, '열교환기: 고온측 입구가 저온측 입구보다 뜨거워야 합니다.');
    Hh_in = H_flow(hot_in, gas);
    Hc_in = H_flow(cold_in, gas);

    hot_at_Tc  = hot_in;   hot_at_Tc.T  = cold_in.T;
    cold_at_Th = cold_in;  cold_at_Th.T = hot_in.T;
    Qmax_h = Hh_in - H_flow(hot_at_Tc, gas);
    Qmax_c = H_flow(cold_at_Th, gas) - Hc_in;
    Qmax   = min(Qmax_h, Qmax_c);
    Q_transfer = eff*Qmax;

    hot_out  = hot_in;   hot_out.T  = T_from_H(Hh_in - Q_transfer, hot_in, gas);
    cold_out = cold_in;  cold_out.T = T_from_H(Hc_in + Q_transfer, cold_in, gas);

    % 과제: "열이 전 구간에서 고온 -> 저온으로 흐르는지 확인"
    %   저온측 입구 끝에서부터 누적 전달열 q 에 대해, 향류라 같은 위치에서 맞닿는 두 유체 온도를 비교
    Np = 20;  dT = zeros(Np + 1, 1);
    for j = 0:Np
        q = Q_transfer*j/Np;
        Tc = T_from_H(Hc_in + q, cold_in, gas);
        Th = T_from_H(Hh_in - Q_transfer + q, hot_in, gas);
        dT(j + 1) = Th - Tc;
    end

    hx.name = "";  hx.Q = Q_transfer;  hx.Qmax = Qmax;  hx.dTmin = min(dT);
    hx.Th_in = hot_in.T;  hx.Th_out = hot_out.T;  hx.Tc_in = cold_in.T;  hx.Tc_out = cold_out.T;
    if Qmax_c <= Qmax_h, hx.limit = "저온"; else, hx.limit = "고온"; end
end

function [s_out, Q] = heater(s_in, T_out, gas)
% 히터 (H2: 16 -> 17,  H3: 18 -> 19 와 26 -> 27)
%   그대로 : moleFR, X, P      바뀜 : T (지정값)
%   식     : Q = H_out - H_in  (출구 T 가 지정됐으니 Q 가 답)
%   셀 온도가 반응기보다 낮은 조건(예: Tcell 750 degC)에서는 H3 연료측 Q 가 음수(냉각)가 된다.
    s_out = s_in;  s_out.T = T_out;
    Q = H_flow(s_out, gas) - H_flow(s_in, gas);
end

function [s_out, Q] = cooler(s_in, T_out, gas)
% 쿨러 21 -> 22 : 히터와 같은 식, Q < 0 (열 방출)
    [s_out, Q] = heater(s_in, T_out, gas);
end

function s_out = vent_valve(s_in, P_out, gas)
% 벤트 밸브 (HEX 4 고온측 출구 -> stream 29) : Q = W = 0
%   그대로 : moleFR, X, h (등엔탈피)      바뀜 : P (P -> 1 bar)
%   식     : h_out = h_in 으로 (h, P_out, X) 에서 T.  이상기체는 h = h(T) 라 T 도 그대로다.
    H_in  = H_flow(s_in, gas);
    s_out = s_in;  s_out.P = P_out;
    s_out.T = T_from_H(H_in, s_out, gas);
end

function [s_out, Q, gs] = gasifier(s_C, s_gas, T_B, K_B, p0, gas, carbon)
% 가스화기 14 + 17 -> 18 : 등온 T_B, C(s) + CO2 -> 2CO 평형
%   그대로 : P, T (등온)      바뀜 : X, moleFR (CO2 xi 소비, CO 2xi 생성)
%   식     : 평형 K_B = (y_CO2 P/p°)/(y_CO P/p°)^2 로 진행도 xi (흑연 활동도 1)
%            Q = H18 - H17 - H14  (흡열 + 25 degC 탄소를 T_B 까지 데우는 열)
%   루프에서 구한 c 와 여기서 평형으로 구한 xi 가 같아야 한다 (흘려준 탄소가 전부 반응).
    iCO  = speciesIndex(gas, 'CO');   iCO2 = speciesIndex(gas, 'CO2');
    n_in = s_gas.moleFR*s_gas.X;
    nCO = n_in(iCO);  nCO2 = n_in(iCO2);  ntot = s_gas.moleFR;  P = s_gas.P;
    % 평형식  (CO2 - xi)(n + xi)(p°/P) = K_B (CO + 2 xi)^2  를 xi 에 대해 정리하면 2차방정식
    %   A xi^2 + B xi + C = 0,   r = p°/P
    %   A = r + 4K_B,   B = 4K_B CO + r(n - CO2),   C = K_B CO^2 - r CO2 n   (C < 0 이면 양의 근이 하나)
    %   양의 근 xi = -2C / (B + sqrt(B^2 - 4AC))   (분모 유리화 꼴, 뺄셈 오차 방지)
    r  = p0/P;
    Aq = r + 4*K_B;
    Bq = 4*K_B*nCO + r*(ntot - nCO2);
    Cq = K_B*nCO^2 - r*nCO2*ntot;
    assert(Cq < 0, '입구 조성이 이미 평형보다 CO 쪽이라 가스화가 일어나지 않습니다.');
    xi = -2*Cq/(Bq + sqrt(Bq^2 - 4*Aq*Cq));
    assert(xi <= s_C.moleFR + 1e-9, '공급 탄소보다 많이 가스화됩니다.');

    n_out = n_in;  n_out(iCO) = nCO + 2*xi;  n_out(iCO2) = nCO2 - xi;
    s_out = make_gas_stream(T_B, P, n_out);
    Q = H_flow(s_out, gas) - H_flow(s_gas, gas) - H_flow(s_C, gas, carbon);
    gs.xi = xi;                                   % 가스화 진행도 [kmol/s]
end

function [fuel_out, air_out, Q, W, sofc] = SOFC(fuel_in, air_in, U, dV, p0, Ru, F, gas)
% SOFC 19 + 27 -> 20 + 28 : 등온 T_cell
%   그대로 : P, T (등온), 연료측 총 몰수 (CO + O^2- -> CO2 는 1:1)
%   바뀜   : 연료측 X (CO 의 U 만큼 CO2 로), 공기측 O2 가 n_CO,rxn/2 만큼 감소
%   식     : 패러데이  I = 2 F n_CO,rxn                 (CO 1 mol 당 전자 2 mol)
%            네른스트  E_rev = -dG°/(2F) + (RT/2F) ln[ (p_CO/p°)(p_O2/p°)^0.5 / (p_CO2/p°) ]
%                      (revV4: 연료 입구 19, 공기 입구 27 조성 사용)
%            V = E_rev - 0.10 V,  발전 전력 = I V
%            수지 부호 W = -I V (발전이라 음수)
%            에너지수지 Q + W = H_out - H_in  ->  Q = (H20 + H28 - H19 - H27) - W   (보통 음수 = 발열)
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');  iO2 = speciesIndex(gas, 'O2');
    T = fuel_in.T;  P = fuel_in.P;
    nf = fuel_in.moleFR*fuel_in.X;
    na = air_in.moleFR*air_in.X;

    n_rxn = U*nf(iCO);                            % 산화되는 CO [kmol/s]
    nf_out = nf;  nf_out(iCO) = nf(iCO) - n_rxn;  nf_out(iCO2) = nf(iCO2) + n_rxn;
    na_out = na;  na_out(iO2) = na(iO2) - n_rxn/2;
    fuel_out = make_gas_stream(T, P, nf_out);
    air_out  = make_gas_stream(air_in.T, air_in.P, na_out);

    dG0 = (g0_gas(gas, 'CO2', T, p0) - g0_gas(gas, 'CO', T, p0) - 0.5*g0_gas(gas, 'O2', T, p0))/1000; % [J/mol]
    R   = Ru/1000;                                % [J/(mol K)]
    pCO  = fuel_in.X(iCO)*P/p0;                   % stream 19
    pCO2 = fuel_in.X(iCO2)*P/p0;
    pO2  = air_in.X(iO2)*P/p0;                    % stream 27
    sofc.E0    = -dG0/(2*F);
    sofc.E_rev = sofc.E0 + R*T/(2*F)*log(pCO*sqrt(pO2)/pCO2);
    sofc.V     = sofc.E_rev - dV;
    sofc.I     = 2*F*n_rxn*1000;                  % kmol/s -> mol/s  [A]

    W  = -sofc.I*sofc.V;                          % 수지 부호 [W] (발전 -> 음수)
    dH = H_flow(fuel_out, gas) + H_flow(air_out, gas) - H_flow(fuel_in, gas) - H_flow(air_in, gas);
    Q  = dH - W;
    sofc.V_tn = -dH/sofc.I;                       % 열중립 전압: V 가 이보다 낮으면 셀이 발열
end

function [recycle, product, Q, W, sep] = CO2_separator(s_in, n_CO2, Ru, F, gas)
% CO2 분리기 22 -> 15 + 23 : 25 degC 등온 전기화학 CO2 펌프 (출구 번호 오름차순: 15, 23)
%   그대로 : T (등온), P      바뀜 : 둘로 나뉨. 23 = 순수 CO2 n_CO2,  15 = 나머지 (재순환)
%   식     : E_sep = (R T / 2F) ln(1 / y_CO2,15),  I = 2 F n_CO2,  W = I E_sep  (> 0, 소비)
%            이상기체 혼합열 0 -> H22 = H23 + H15  ->  Q = -W (넣은 전력만큼 열로 버림)
%            엔탈피는 안 변하는데 전력이 드는 이유: 섞인 기체를 분리하는 엔트로피 감소 때문
    iCO2 = speciesIndex(gas, 'CO2');
    n_in = s_in.moleFR*s_in.X;
    n_prod = zeros(size(n_in));  n_prod(iCO2) = n_CO2;
    product = make_gas_stream(s_in.T, s_in.P, n_prod);
    recycle = make_gas_stream(s_in.T, s_in.P, n_in - n_prod);

    R = Ru/1000;
    sep.y_CO2 = recycle.X(iCO2);                  % 혼합측 = stream 15 조성
    sep.E = R*s_in.T/(2*F)*log(1/sep.y_CO2);      % 가역 전압 [V]
    sep.I = 2*F*n_CO2*1000;                       % [A]
    W = sep.I*sep.E;
    Q = H_flow(product, gas) + H_flow(recycle, gas) - H_flow(s_in, gas) - W;
end


%% =====================================================================
%  열 정산, 표 만들기
%  =====================================================================
function [units, link] = thermal_link(units, iCell, iRx, cfg)
% 과제 규칙
%   (1) 음(-)의 열부하 장치(donor) -> 양(+)의 열부하 장치(receiver) 로만 전달
%   (2) donor 온도가 receiver 보다 dT_link 이상 높을 때만
%   (3) Q_link = min(f_link x |Q_donor|, Q_receiver)
%   (4) 남은 양(+)의 열부하는 전부 전기 저항 가열 (효율 100 %)
%   (5) 남은 음(-)의 열부하는 전부 방출
    Qc = units(iCell).Q;  Tc = units(iCell).T;
    Qr = units(iRx).Q;    Tr = units(iRx).T;
    link = struct('Q', 0, 'from', 'none', 'to', 'none');
    dQ = zeros(numel(units), 1);                  % link 로 받은 열(+) / 내준 열(-)
    tol = 1e-9;
    if Qc < 0 && Qr > 0 && (Tc - Tr) >= cfg.dT_link - tol
        link.Q = min(cfg.f_link*(-Qc), Qr);
        link.from = char(units(iCell).name);  link.to = char(units(iRx).name);
        dQ(iCell) = -link.Q;  dQ(iRx) = link.Q;
    elseif Qr < 0 && Qc > 0 && (Tr - Tc) >= cfg.dT_link - tol
        link.Q = min(cfg.f_link*(-Qr), Qc);
        link.from = char(units(iRx).name);  link.to = char(units(iCell).name);
        dQ(iRx) = -link.Q;  dQ(iCell) = link.Q;
    end
    for u = 1:numel(units)
        units(u).Qlink = dQ(u);
        units(u).Qel   = max(units(u).Q, 0)  - max(dQ(u), 0);    % 전기 가열 [W]
        units(u).Qrej  = max(-units(u).Q, 0) - max(-dQ(u), 0);   % 방출열 [W]
    end
end

function tab = stream_table(st, nums, desc, gas, carbon, idx)
% 과제 (a) 스트림 표. 충전 쪽 표와 열 이름을 맞춰 main.m 에서 한 표로 합칠 수 있게 했다.
    MWgas = molecularWeights(gas);                % [kg/kmol], NSP x 1
    nr = numel(nums);
    No = nums(:);  Desc = desc(nums);
    T_C = zeros(nr, 1); P_bar = zeros(nr, 1); n_kmol_s = zeros(nr, 1); m_kg_s = zeros(nr, 1);
    x_CO = zeros(nr, 1); x_CO2 = zeros(nr, 1); x_O2 = zeros(nr, 1); x_N2 = zeros(nr, 1); x_C = zeros(nr, 1);
    for k = 1:nr
        s = st{nums(k)};
        T_C(k) = s.T - 273.15;  P_bar(k) = s.P/1e5;  n_kmol_s(k) = s.moleFR;
        if strcmp(s.phase, 'graphite')
            m_kg_s(k) = s.moleFR*meanMolecularWeight(carbon);
            x_C(k) = 1;
        else
            m_kg_s(k) = s.moleFR*(MWgas'*s.X);
            x_CO(k) = s.X(idx(1)); x_CO2(k) = s.X(idx(2)); x_O2(k) = s.X(idx(3)); x_N2(k) = s.X(idx(4));
        end
    end
    tab = table(No, Desc, T_C, P_bar, n_kmol_s, m_kg_s, x_CO, x_CO2, x_O2, x_N2, x_C);
end

function a = atom_flow(s, gas)
% 스트림의 C, O, N 원자 유량 [kmol/s]  (Cantera nAtoms 로 화학종별 원자 수를 읽는다)
    if strcmp(s.phase, 'graphite')
        a = [s.moleFR; 0; 0];  return
    end
    eC = elementIndex(gas, 'C');  eO = elementIndex(gas, 'O');  eN = elementIndex(gas, 'N');
    n = s.moleFR*s.X;
    a = zeros(3, 1);
    for k = find(n' ~= 0)
        a = a + n(k)*[nAtoms(gas, k, eC); nAtoms(gas, k, eO); nAtoms(gas, k, eN)];
    end
end

function tab = balance_table(st, U, gas, carbon)
% 과제 (a) 장치별 / 전체 수지 잔차 (수지 부호)
%   원소 잔차   = sum(원자 유량 in) - sum(원자 유량 out)   [kmol/s]
%   에너지 잔차 = sum(H_in) + Q + W - sum(H_out)            [W]
    nu = size(U, 1);
    Unit = strings(nu, 1);  Q_W = zeros(nu, 1);  W_W = zeros(nu, 1);
    res_C = zeros(nu, 1);  res_O = zeros(nu, 1);  res_N = zeros(nu, 1);  res_E_W = zeros(nu, 1);
    for u = 1:nu
        Unit(u) = U{u, 1};
        atoms = zeros(3, 1);  Hsum = 0;
        for k = U{u, 2}
            atoms = atoms + atom_flow(st{k}, gas);   Hsum = Hsum + H_flow(st{k}, gas, carbon);
        end
        for k = U{u, 3}
            atoms = atoms - atom_flow(st{k}, gas);   Hsum = Hsum - H_flow(st{k}, gas, carbon);
        end
        Q_W(u) = U{u, 4};  W_W(u) = U{u, 5};
        res_C(u) = atoms(1);  res_O(u) = atoms(2);  res_N(u) = atoms(3);
        res_E_W(u) = Hsum + Q_W(u) + W_W(u);
    end
    tab = table(Unit, Q_W, W_W, res_C, res_O, res_N, res_E_W);
end

function h = hex_fields(hx)
% 충전 쪽 R.hex 와 같은 필드 / 순서 (main.m 에서 [ch.hex; dis.hex] 로 합치기 때문)
    h = struct('name', hx.name, 'Q', hx.Q, 'Qmax', hx.Qmax, 'dTmin', hx.dTmin, ...
               'Th_in', hx.Th_in, 'Th_out', hx.Th_out, 'Tc_in', hx.Tc_in, 'Tc_out', hx.Tc_out);
end
