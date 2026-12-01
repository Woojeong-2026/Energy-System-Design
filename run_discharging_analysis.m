function R = run_discharging_analysis(cfg)
% RUN_DISCHARGING_ANALYSIS  방전 모드 (Stream 14~29) 물질수지, 에너지수지, 성능   (팀원 2)
%
%   R = run_discharging_analysis()     : 기준 조건 계산 + 결과 화면 출력 (단독 실행)
%   R = run_discharging_analysis(cfg)  : 조건 cfg 로 계산, 출력 없이 R 반환 (run_roundtrip 이 부름)
%
% 기준 문서: Term_Project_2026_Noon_Energy_revV4.pdf
%   - 18 -> 19 는 Heater H3 (revV4),  SOFC 가역전압은 stream 19, 27 조성 (revV4)
% 스트림 형식, 장치 함수 입출력 순서, 단위, 부호: docs/interface_rules.md (충전 파일과 같음)
%   성능표 부호: R.elec.W_cell (SOFC 발전), W_sep, W_comp, Qel_tot 는 모두 양수 크기, R.P_out > 0 이면 순발전
%
% 계산 순서 (스트림을 "정의한다" = T, P, X, moleFR 을 안다)
%   1단계 : 가스화기(800 degC)와 셀(850 degC)이 등온이라 K_B 가 상수 -> 질량수지 + 평형식으로
%           모든 스트림의 X, moleFR 을 먼저 푼다                                        [Lecture 4, 5]
%   2단계 : 장치 함수를 흐름 순서대로 불러 온도와 Q, W 를 구한다.
%           T 가 지정된 장치(히터, 쿨러, 등온 반응기/셀) -> Q,  단열 장치(HEX) -> 출구 T     [Lecture 3, 4, 7]
%   3단계 : thermal link (SOFC 발열 -> 가스화기 흡열),  4단계 : P_out, eta_dis,  5~6단계 : 표, 잔차

%% 0. 입력 조건과 Cantera 객체 =========================================
if nargin < 1 || isempty(cfg), cfg = noon_config(); end
showResults = (nargin == 0);           % 인자 없이 실행했을 때만 결과 출력

T_amb  = cfg.T0_C + 273.15;            % 주위 / 저장 온도 [K]
P_amb  = cfg.P0_bar*1e5;               % 주위 압력 [Pa] (압축 전 공기, 벤트 후 배기)
P_op   = cfg.P_bar*1e5;                % 시스템 압력 [Pa]
p0     = cfg.p0;                       % 표준압력 p° = 1 bar [Pa]
T_cell = cfg.Tcell_C + 273.15;         % 셀 온도 [K]
T_B    = cfg.TBdis_C + 273.15;         % 방전 Boudouard 반응기(가스화기) 온도 [K]
U_sofc = cfg.U_sofc;                   % SOFC 에서 산화되는 CO 비율 (0.80)
n_sep  = cfg.nC_dis;                   % 분리기가 빼내는 CO2 [kmol/s] (= 탄소 소비량)
Ru     = cfg.Ru;                       % [J/(kmol K)]
F      = cfg.F;                        % [C/mol]

gas    = Solution('gri30.yaml');       % CO, CO2, O2, N2 (이상기체)
carbon = Solution('graphite.yaml');    % 고체 탄소 (흑연, 활동도 1)
NSP  = nSpecies(gas);
iCO  = speciesIndex(gas, 'CO');   iCO2 = speciesIndex(gas, 'CO2');
iO2  = speciesIndex(gas, 'O2');   iN2  = speciesIndex(gas, 'N2');

%% 1단계. 재순환 루프의 조성 / 유량 (미지수 a, b, c) =====================
%  Stream 15 (재순환) : CO = a, CO2 = b.   가스화 진행도 c  (C + CO2 -> 2CO)
%    15 -> 17 : 반응 없음                    CO = a,            CO2 = b
%    18       : 가스화 c 만큼               CO = a + 2c,       CO2 = b - c
%    20 -> 22 : SOFC 에서 CO 의 U 만큼 산화  CO = (1-U)(a+2c),  CO2 = b - c + U(a+2c)
%    15       : 분리기가 CO2 n_sep 제거      CO = (1-U)(a+2c),  CO2 = b - c + U(a+2c) - n_sep
%  식 1 (CO 닫힘)  : a = (1-U)(a+2c)
%  식 2 (CO2 닫힘) : b = b - c + U(a+2c) - n_sep   ->  c = n_sep (탄소수지),  a = 2c(1-U)/U
%  식 3 (평형, stream 18) : K_B = (y_CO2 P/p°)/(y_CO P/p°)^2     [Lecture 5]
%    18 번 CO = m (= a + 2c), CO2 = x 라 두면  x(m + x)(p°/P) = K_B m^2
%    ->  x^2 + m x - K' m^2 = 0,  K' = K_B P/p°  ->  x = 2K' m/(1 + sqrt(1 + 4K'))  ->  b = x + c
dG_B = g0_carbon(carbon, T_B, p0) + g0_gas(gas, 'CO2', T_B, p0) - 2*g0_gas(gas, 'CO', T_B, p0); % [J/kmol]
K_B  = exp(-dG_B/(Ru*T_B));            % 석출 방향 2CO -> C + CO2 (충전과 같은 정의)

nC = cfg.nC_dis;                       % 탄소 소비량 [kmol/s] (= stream 14)
c  = n_sep;                            % 식 1, 2 -> 탄소수지
a  = 2*c*(1 - U_sofc)/U_sofc;          % 식 1
m  = a + 2*c;                          % stream 18 CO
Kp = K_B*(P_op/p0);                    % K' = K_B (P/p°)
x  = 2*Kp*m/(1 + sqrt(1 + 4*Kp));      % stream 18 CO2 (식 3)
b  = x + c;                            % stream 15 CO2
assert(a > 0 && b > c && c > 0, '루프 해가 물리적으로 맞지 않습니다 (음의 유량).');

%  공기측: SOFC 반응 CO + 1/2 O2 -> CO2,  공급 O2 = 양론 O2 x lambda_O2,  공기 = O2 / 0.21  [Lecture 4]
n_COrxn    = U_sofc*(a + 2*c);         % SOFC 에서 산화되는 CO [kmol/s]
nO2_stoich = n_COrxn/2;                % 양론 O2 [kmol/s]
nO2_air    = cfg.lambda_O2*nO2_stoich; % 공급 O2 [kmol/s]
n_air      = nO2_air/cfg.xO2_air;      % 공급 공기 [kmol/s]
nN2_air    = n_air*cfg.xN2_air;        % 공급 N2 [kmol/s]

% 1단계 결과로 미리 정해지는 스트림 (20, 28 은 셀 출구라 T = T_cell, HEX 3/4 의 고온측 입구)
stream14 = make_carbon_stream(T_amb, P_op, nC, NSP);               % 저장 탄소 (25 degC)
n15 = zeros(NSP, 1);  n15(iCO) = a;  n15(iCO2) = b;
stream15 = make_gas_stream(T_amb, P_op, n15);                       % 재순환 (25 degC)
n20 = zeros(NSP, 1);  n20(iCO) = (1 - U_sofc)*m;  n20(iCO2) = (b - c) + U_sofc*m;
stream20 = make_gas_stream(T_cell, P_op, n20);                      % SOFC 연료극 출구
n24 = zeros(NSP, 1);  n24(iO2) = nO2_air;  n24(iN2) = nN2_air;
stream24 = make_gas_stream(T_amb, P_amb, n24);                      % 주위 공기 (1 bar)
n28 = zeros(NSP, 1);  n28(iO2) = nO2_air - nO2_stoich;  n28(iN2) = nN2_air;
stream28 = make_gas_stream(T_cell, P_op, n28);                      % SOFC 공기극 출구

%% 2단계. 장치 함수를 흐름 순서대로 호출 =================================
[stream25, Q_comp, W_comp]         = air_compressor(stream24, P_op, Ru, gas);
[stream16, stream21, Q_HEX3, hx3]  = HEX(stream15, stream20, cfg.eff_hex, gas);
[stream17, Q_H2]                   = heater(stream16, T_B, gas);
[stream18, Q_gas, xi]              = gasifier(stream14, stream17, T_B, K_B, p0, gas, carbon);
[stream19, Q_H3fuel]               = heater(stream18, T_cell, gas);        % revV4: Heater H3
[stream26, stream28b, Q_HEX4, hx4] = HEX(stream25, stream28, cfg.eff_hex, gas);   % 28b = 밸브 전
[stream27, Q_H3air]                = heater(stream26, T_cell, gas);
[stream20c, stream28c, Q_SOFC, W_SOFC, sofc] = SOFC(stream19, stream27, U_sofc, cfg.dV_loss, p0, Ru, F, gas);
[stream22, Q_cool]                 = heater(stream21, T_amb, gas);         % 쿨러 (Q < 0)
[stream15c, stream23, Q_sep, W_sep, sep] = CO2_separator(stream22, n_sep, Ru, F, gas);
[stream29]                         = vent_valve(stream28b, P_amb, gas);
hx3.name = "HEX 3";  hx4.name = "HEX 4";
W_cell_gen = -W_SOFC;                  % SOFC 발전 전력 [W] (성능표 부호, > 0)

% 루프 닫힘 확인: 미리 정한 20, 28, 15 번과 장치 함수가 계산한 값이 같아야 한다
res_loop = max([max(abs(stream20c.moleFR*stream20c.X - stream20.moleFR*stream20.X)), ...
                max(abs(stream28c.moleFR*stream28c.X - stream28.moleFR*stream28.X)), ...
                max(abs(stream15c.moleFR*stream15c.X - stream15.moleFR*stream15.X))]);
res_lnK  = log((stream18.X(iCO2)*P_op/p0)/(stream18.X(iCO)*P_op/p0)^2) - log(K_B);   % 평형 잔차
assert(res_loop < 1e-7, '재순환 루프가 닫히지 않았습니다.');
assert(abs(xi - nC) < 1e-9, '가스화기 평형 진행도가 지정 탄소 공급량과 다릅니다.');
assert(abs(res_lnK) < 1e-8, 'stream 18 이 Boudouard 평형을 만족하지 않습니다.');
assert(hx3.dTmin > 0 && hx4.dTmin > 0, '열교환기 내부에서 고온측/저온측 온도가 역전됩니다.');

%% 3단계. Thermal link 와 전기 가열 / 방출열 ============================
unitNames = ["Heater H2"; "Carbon gasifier"; "Heater H3 (fuel 18-19)"; "SOFC"; ...
             "Heater H3 (air 26-27)"; "Cooler 21-22"; "CO2 separator"; "Air compressor"];
unitQ = [Q_H2; Q_gas; Q_H3fuel; Q_SOFC; Q_H3air; Q_cool; Q_sep; Q_comp];
unitT = [NaN; T_B; NaN; T_cell; NaN; NaN; T_amb; T_amb];   % 등온 장치만 온도 표기
units = struct('name', num2cell(unitNames), 'Q', num2cell(unitQ), 'T', num2cell(unitT));
[units, link] = thermal_link(units, 4, 2, cfg);             % SOFC = 4, 가스화기 = 2
Qel_tot  = sum([units.Qel]);                                % 전기 저항 가열 합 [W]
Qrej_tot = sum([units.Qrej]);                               % 방출열 합 [W]

%% 4단계. 방전 순출력과 효율 ============================================
P_out   = W_cell_gen - W_sep - W_comp - Qel_tot;            % 발전 - 분리기 - 압축 - 전기 가열
eta_dis = P_out/(nC*cfg.LHV_C);                             % eta_dis = E_out / (N_C LHV_C)
s29_amb = stream29;  s29_amb.T = T_amb;                     % 배기(29)가 25 degC 보다 뜨겁게 버리는 현열
Q_exhaust = H_flow(stream29, gas) - H_flow(s29_amb, gas);   % (손실 내역용) [W]

%% 5단계. 스트림 표 (과제 a) ===========================================
st = cell(29, 1);
st(14:29) = {stream14; stream15; stream16; stream17; stream18; stream19; stream20; stream21; ...
             stream22; stream23; stream24; stream25; stream26; stream27; stream28; stream29};
desc = strings(29, 1);
desc(14:29) = ["Stored carbon"; "Recycle CO/CO2"; "After HEX 3 (cold)"; "After H2 (reactor in)"; ...
               "Gasifier outlet"; "After H3 (SOFC fuel in)"; "SOFC fuel outlet"; "After HEX 3 (hot)"; ...
               "After cooler"; "Pure CO2 to storage"; "Ambient air"; "Compressed air"; ...
               "After HEX 4 (cold)"; "After H3 (SOFC air in)"; "SOFC air outlet"; "Vented exhaust"];
streams = stream_table(st, 14:29, desc, gas, carbon, [iCO iCO2 iO2 iN2]);

%% 6단계. 장치별 / 전체 원소수지와 에너지수지 (과제 a) =================
%  {장치, 입구 번호, 출구 번호, Q [W], W [W]}  (수지 부호: 들어오면 +)
U = {"HEX 3",              [15 20], [16 21], 0,         0; ...
     "Heater H2",          16,      17,      Q_H2,      0; ...
     "Carbon gasifier",    [14 17], 18,      Q_gas,     0; ...
     "Heater H3 (fuel)",   18,      19,      Q_H3fuel,  0; ...
     "SOFC",               [19 27], [20 28], Q_SOFC,    W_SOFC; ...
     "Cooler 21-22",       21,      22,      Q_cool,    0; ...
     "CO2 separator",      22,      [15 23], Q_sep,     W_sep; ...
     "Air compressor",     24,      25,      Q_comp,    W_comp; ...
     "HEX 4 + vent valve", [25 28], [26 29], 0,         0; ...
     "Heater H3 (air)",    26,      27,      Q_H3air,   0; ...
     "DISCHARGING SYSTEM", [14 24], [23 29], -Qrej_tot, -P_out};   % 전체: 방출열 나감, 순출력 나감
balance = balance_table(st, U, gas, carbon);
res_atm = max(abs([balance.res_C; balance.res_O; balance.res_N]));
res_E   = max(abs(balance.res_E_W));
tol_atm = 1e-8*max(1, max(cellfun(@(s) s.moleFR, st(14:29))));
tol_E   = 0.1 + 1e-8*abs(P_out);
assert(res_atm <= tol_atm, '원소수지 잔차가 허용오차를 넘습니다 (%.2e kmol/s).', res_atm);
assert(res_E   <= tol_E,   '에너지수지 잔차가 허용오차를 넘습니다 (%.2e W).', res_E);

%% 7단계. 결과 구조체 (run_roundtrip / main 이 읽는 이름, 연결 규칙 [6]) ==
heat = table(unitNames, [units.T]' - 273.15, [units.Q]'*1e-6, [units.Qlink]'*1e-6, ...
             [units.Qel]'*1e-6, [units.Qrej]'*1e-6, ...
             'VariableNames', {'Unit', 'T_C', 'Q_MW', 'Qlink_MW', 'Qel_MW', 'Qrej_MW'});
R.mode = 'discharging';  R.cfg = cfg;  R.st = st;
R.streams = streams;  R.balance = balance;
R.units = units;  R.heat = heat;  R.link = link;  R.hex = [hx3; hx4];
R.eq   = struct('T_C', cfg.TBdis_C, 'K_B', K_B, 'yCO', stream18.X(iCO), 'res_lnK', res_lnK, ...
                'n_recycle', stream15.moleFR, 'n_cell_in', stream19.moleFR, 'res_loop', res_loop);
R.cell = struct('E0', sofc.E0, 'E_rev', sofc.E_rev, 'V', sofc.V, 'V_tn', sofc.V_tn, ...
                'I', sofc.I, 'W', W_cell_gen);
R.sep  = struct('xCO2_15', sep.y_CO2, 'V', sep.E, 'I', sep.I, 'W', W_sep);
R.elec = struct('W_cell', W_cell_gen, 'Qel_tot', Qel_tot, 'W_sep', W_sep, 'W_comp', W_comp);
R.Qel_tot = Qel_tot;  R.Qrej_tot = Qrej_tot;  R.Q_exhaust = Q_exhaust;
R.P_out = P_out;  R.nC = nC;  R.eta_dis = eta_dis;

%% 8단계. 단독 실행 시 결과 출력 =======================================
if showResults
    MW = 1e-6;
    fprintf('\n=========== DISCHARGING (P = %g bar, Tcell = %g degC, TB,dis = %g degC) ===========\n', ...
            cfg.P_bar, cfg.Tcell_C, cfg.TBdis_C);
    fprintf('[1단계] K_B = %.5f, a(CO) = %.4f, b(CO2) = %.4f, c = %.4f kmol/s, y_CO(18) = %.4f\n', ...
            K_B, a, b, c, stream18.X(iCO));
    H_MW = cellfun(@(s) H_flow(s, gas, carbon), st(14:29))*MW;     % 엔탈피 유량 [MW]
    fprintf('\n[스트림 14~29] (H_MW = 엔탈피 유량)\n');  disp([streams, table(H_MW)]);
    for h = [hx3 hx4]
        fprintf('[%s] Q = %.3f MW (Q_max = %.3f MW), 고온측 %.1f -> %.1f, 저온측 %.1f -> %.1f degC, 최소 온도차 %.1f K\n', ...
                h.name, h.Q*MW, h.Qmax*MW, h.Th_in-273.15, h.Th_out-273.15, h.Tc_in-273.15, h.Tc_out-273.15, h.dTmin);
    end
    fprintf('[SOFC, stream 19/27 조성] E° = %.4f, E_rev = %.4f, V = %.4f, V_tn = %.4f V, I = %.4e A\n', ...
            sofc.E0, sofc.E_rev, sofc.V, sofc.V_tn, sofc.I);
    fprintf('[CO2 분리기] y_CO2,15 = %.4f, E_sep = %.5f V, W_sep = %.3f MW\n', sep.y_CO2, sep.E, W_sep*MW);
    fprintf('\n[열부하 / link / 전기 가열 / 방출열] [MW]\n');  disp(heat);
    fprintf('  thermal link = %.3f MW (%s -> %s)\n', link.Q*MW, link.from, link.to);
    fprintf('\n[방전 순출력] SOFC %+.3f, 분리기 %+.3f, 압축 %+.3f, 전기 가열 %+.3f -> P_out %.3f MW\n', ...
            W_cell_gen*MW, -W_sep*MW, -W_comp*MW, -Qel_tot*MW, P_out*MW);
    fprintf('  eta_dis = %.2f %%,  방출열 %.3f MW,  배기(29) 현열 %.3f MW\n', 100*eta_dis, Qrej_tot*MW, Q_exhaust*MW);
    fprintf('\n[장치별 / 전체 수지 잔차]\n');  disp(balance);
    fprintf('  최대 원소 %.2e kmol/s, 최대 에너지 %.2e W, 평형 lnK %.1e, 루프 %.1e kmol/s\n', ...
            res_atm, res_E, res_lnK, res_loop);
end
end


%% =====================================================================
%  장치 함수 (Q, W 는 수지 부호 [W]: 장치로 들어가면 +)
%  =====================================================================
function [s_out, Q, W] = air_compressor(s_in, P_out, Ru, gas)
% 공기 압축기 24 -> 25 : 가역 등온 압축 (25 degC)   [Lecture 3 (ds = -R dP/P), Lecture 4]
%   이상기체 h = h(T) -> H25 = H24 -> Q = -W
%   가역 등온 -> Q = T dS = -n R T ln(P2/P1)  ->  W = n R T ln(P2/P1) (> 0, 소비)
    s_out = s_in;  s_out.P = P_out;
    W = s_in.moleFR*Ru*s_in.T*log(P_out/s_in.P);
    Q = H_flow(s_out, gas) - H_flow(s_in, gas) - W;          % = -W (열 방출)
end

function [s_out, Q] = heater(s_in, T_out, gas)
% 히터 / 쿨러 (H2 16->17, H3 18->19, 26->27, 쿨러 21->22)   [Lecture 4]
%   X, moleFR, P 는 그대로, T 만 지정값.  Q = H_out - H_in  (냉각이면 Q < 0)
    s_out = s_in;  s_out.T = T_out;
    Q = H_flow(s_out, gas) - H_flow(s_in, gas);
end

function s_out = vent_valve(s_in, P_out, gas)
% 벤트 밸브 (HEX 4 고온측 출구 -> stream 29) : Q = W = 0, 등엔탈피
%   이상기체는 h = h(T) 이므로 T 도 그대로 (조성, h 고정에서 P 만 1 bar 로)
    H_in  = H_flow(s_in, gas);
    s_out = s_in;  s_out.P = P_out;
    s_out.T = T_from_H(H_in, s_out, gas);
end

function [s_out, Q, xi] = gasifier(s_C, s_gas, T_B, K_B, p0, gas, carbon)
% 가스화기 14 + 17 -> 18 : 등온 T_B, C(s) + CO2 -> 2CO 평형   [Lecture 5, 6 (gasification)]
%   평형식 (CO2 - xi)(n + xi)(p°/P) = K_B (CO + 2xi)^2  ->  A xi^2 + B xi + C = 0
%     A = r + 4K_B,  B = 4K_B CO + r(n - CO2),  C = K_B CO^2 - r CO2 n,  r = p°/P
%   양의 근 xi = -2C/(B + sqrt(B^2 - 4AC))  (근의 공식에서 분모를 유리화한 꼴)
%   Q = H18 - H17 - H14  (흡열 반응 + 25 degC 탄소를 T_B 까지 데우는 열)
    iCO  = speciesIndex(gas, 'CO');   iCO2 = speciesIndex(gas, 'CO2');
    n_in = s_gas.moleFR*s_gas.X;
    nCO = n_in(iCO);  nCO2 = n_in(iCO2);  ntot = s_gas.moleFR;
    r  = p0/s_gas.P;
    Aq = r + 4*K_B;
    Bq = 4*K_B*nCO + r*(ntot - nCO2);
    Cq = K_B*nCO^2 - r*nCO2*ntot;
    assert(Cq < 0, '입구 조성이 이미 평형보다 CO 쪽이라 가스화가 일어나지 않습니다.');
    xi = -2*Cq/(Bq + sqrt(Bq^2 - 4*Aq*Cq));
    assert(xi <= s_C.moleFR + 1e-9, '공급 탄소보다 많이 가스화됩니다.');
    n_out = n_in;  n_out(iCO) = nCO + 2*xi;  n_out(iCO2) = nCO2 - xi;
    s_out = make_gas_stream(T_B, s_gas.P, n_out);
    Q = H_flow(s_out, gas) - H_flow(s_gas, gas) - H_flow(s_C, gas, carbon);
end

function [fuel_out, air_out, Q, W, sofc] = SOFC(fuel_in, air_in, U, dV, p0, Ru, F, gas)
% SOFC 19 + 27 -> 20 + 28 : 등온, CO + 1/2 O2 -> CO2 (입구 CO 의 U 만큼)   [Lecture 7, 9]
%   패러데이 : I = 2F n_CO,rxn  (kmol/s -> mol/s 로 x1000)
%   네른스트 : E_rev = -dG°/(2F) + (RT/2F) ln[(p_CO/p°)(p_O2/p°)^0.5/(p_CO2/p°)]  (stream 19, 27 조성)
%   운전전압 : V = E_rev - 0.10 V,  발전 전력 = I V,  수지 부호 W = -I V
%   에너지수지: Q = (H20 + H28 - H19 - H27) - W   (보통 음수 = 발열)
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');  iO2 = speciesIndex(gas, 'O2');
    T = fuel_in.T;  P = fuel_in.P;
    nf = fuel_in.moleFR*fuel_in.X;
    na = air_in.moleFR*air_in.X;
    n_rxn  = U*nf(iCO);                           % 산화되는 CO [kmol/s]
    nf_out = nf;  nf_out(iCO) = nf(iCO) - n_rxn;  nf_out(iCO2) = nf(iCO2) + n_rxn;
    na_out = na;  na_out(iO2) = na(iO2) - n_rxn/2;
    fuel_out = make_gas_stream(T, P, nf_out);
    air_out  = make_gas_stream(air_in.T, air_in.P, na_out);

    dG0  = (g0_gas(gas, 'CO2', T, p0) - g0_gas(gas, 'CO', T, p0) - 0.5*g0_gas(gas, 'O2', T, p0))/1000; % [J/mol]
    R    = Ru/1000;                               % [J/(mol K)]
    pCO  = fuel_in.X(iCO)*P/p0;                   % stream 19
    pCO2 = fuel_in.X(iCO2)*P/p0;
    pO2  = air_in.X(iO2)*P/p0;                    % stream 27
    sofc.E0    = -dG0/(2*F);
    sofc.E_rev = sofc.E0 + R*T/(2*F)*log(pCO*sqrt(pO2)/pCO2);
    sofc.V     = sofc.E_rev - dV;
    sofc.I     = 2*F*n_rxn*1000;                  % [A]
    W  = -sofc.I*sofc.V;                          % 수지 부호 (발전 -> 음수)
    dH = H_flow(fuel_out, gas) + H_flow(air_out, gas) - H_flow(fuel_in, gas) - H_flow(air_in, gas);
    Q  = dH - W;
    sofc.V_tn = -dH/sofc.I;                       % 열중립 전압: V 가 이보다 낮으면 발열
end

function [recycle, product, Q, W, sep] = CO2_separator(s_in, n_CO2, Ru, F, gas)
% CO2 분리기 22 -> 15 + 23 : 25 degC 등온 전기화학 CO2 펌프   [과제 식, Lecture 3 혼합 엔트로피, Lecture 7]
%   23 = 순수 CO2 n_CO2,  15 = 나머지 (재순환)
%   E_sep = (R T/2F) ln(1/y_CO2,15),  I = 2F n_CO2,  W = I E_sep (> 0, 소비)
%   이상기체 혼합열 0 -> H22 = H23 + H15 -> Q = -W (넣은 전력만큼 열로 버림)
    iCO2 = speciesIndex(gas, 'CO2');
    n_in   = s_in.moleFR*s_in.X;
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

function [cold_out, hot_out, Q_transfer, hx] = HEX(cold_in, hot_in, eff, gas)
% 단열 향류 열교환기 (HEX 3: 15, 20 -> 16, 21 / HEX 4: 25, 28 -> 26, 29)   [과제 가정, Lecture 10 재생]
%   Q_max = min(고온측이 Tc,in 까지 식을 때 내놓는 열, 저온측이 Th,in 까지 데워질 때 받는 열)  (입구 엔탈피 기준)
%   Q = eff Q_max,  H_c,out = H_c,in + Q,  H_h,out = H_h,in - Q  ->  (h, P, X) 로 출구 T
    assert(hot_in.T > cold_in.T, '열교환기: 고온측 입구가 저온측 입구보다 뜨거워야 합니다.');
    Hh_in = H_flow(hot_in, gas);
    Hc_in = H_flow(cold_in, gas);
    hot_at_Tc  = hot_in;   hot_at_Tc.T  = cold_in.T;
    cold_at_Th = cold_in;  cold_at_Th.T = hot_in.T;
    Qmax = min(Hh_in - H_flow(hot_at_Tc, gas), H_flow(cold_at_Th, gas) - Hc_in);
    Q_transfer = eff*Qmax;
    hot_out  = hot_in;   hot_out.T  = T_from_H(Hh_in - Q_transfer, hot_in, gas);
    cold_out = cold_in;  cold_out.T = T_from_H(Hc_in + Q_transfer, cold_in, gas);

    % 과제: "열이 전 구간에서 고온 -> 저온으로 흐르는지 확인" (21 점에서 향류 온도차)
    dT = zeros(21, 1);
    for j = 0:20
        q = Q_transfer*j/20;
        dT(j + 1) = T_from_H(Hh_in - Q_transfer + q, hot_in, gas) - T_from_H(Hc_in + q, cold_in, gas);
    end
    hx = struct('name', "", 'Q', Q_transfer, 'Qmax', Qmax, 'dTmin', min(dT), ...
                'Th_in', hot_in.T, 'Th_out', hot_out.T, 'Tc_in', cold_in.T, 'Tc_out', cold_out.T);
end

function [units, link] = thermal_link(units, iCell, iRx, cfg)
% 과제의 thermal link 규칙 (충전 파일과 같은 함수)
%   (1) donor(Q < 0) -> receiver(Q > 0),  (2) donor 온도 >= receiver + dT_link,
%   (3) Q_link = min(f_link |Q_donor|, Q_receiver),  (4) 남은 가열 = 전기,  (5) 남은 냉각 = 방출
    Qc = units(iCell).Q;  Tc = units(iCell).T;
    Qr = units(iRx).Q;    Tr = units(iRx).T;
    link = struct('Q', 0, 'from', 'none', 'to', 'none');
    dQ  = zeros(numel(units), 1);
    tol = 1e-9;
    if Qc < 0 && Qr > 0 && (Tc - Tr) >= cfg.dT_link - tol          % 셀 -> 반응기
        link.Q = min(cfg.f_link*(-Qc), Qr);
        link.from = char(units(iCell).name);  link.to = char(units(iRx).name);
        dQ(iCell) = -link.Q;  dQ(iRx) = link.Q;
    elseif Qr < 0 && Qc > 0 && (Tr - Tc) >= cfg.dT_link - tol      % 반응기 -> 셀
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


%% =====================================================================
%  스트림 만들기 / 물성 (Cantera set -> get)   [Lecture 3 Cantera tutorial, Cantera session]
%  =====================================================================
function s = make_gas_stream(T, P, n)
% 성분별 몰유량 벡터 n (NSP x 1) [kmol/s] -> 기체 스트림
    s.T = T;  s.P = P;  s.X = n/sum(n);  s.moleFR = sum(n);  s.phase = 'gas';
end

function s = make_carbon_stream(T, P, nC, NSP)
% 고체 탄소 스트림 (기체 조성이 없으므로 X = 0 벡터)
    s.T = T;  s.P = P;  s.X = zeros(NSP, 1);  s.moleFR = nC;  s.phase = 'graphite';
end

function H = H_flow(s, gas, carbon)
% 엔탈피 유량 H = mdot h_mass [W].  Cantera 엔탈피는 생성엔탈피 포함   [Lecture 4]
    if strcmp(s.phase, 'graphite')
        set(carbon, 'T', s.T, 'P', s.P);
        H = s.moleFR*meanMolecularWeight(carbon)*enthalpy_mass(carbon);
    else
        set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
        H = s.moleFR*meanMolecularWeight(gas)*enthalpy_mass(gas);
    end
end

function T = T_from_H(H, s, gas)
% 엔탈피 유량 H [W] -> 온도 [K]  (조성을 먼저 맞추고 (h [J/kg], P) 로 setState_HP)
    set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
    mdot = s.moleFR*meanMolecularWeight(gas);          % [kg/s]
    set(gas, 'H', H/mdot, 'P', s.P);
    T = temperature(gas);
end

function g = g0_gas(gas, name, T, p0)
% 순수 기체의 표준 몰 Gibbs 에너지 g°(T) [J/kmol] (p° = 1 bar)
    set(gas, 'T', T, 'P', p0, 'X', [name ':1']);
    g = gibbs_mole(gas);
end

function g = g0_carbon(carbon, T, p0)
% 흑연의 표준 몰 Gibbs 에너지 g°(T) [J/kmol]
    set(carbon, 'T', T, 'P', p0);
    g = gibbs_mole(carbon);
end


%% =====================================================================
%  표 / 검산 (과제 a)  - 충전 파일과 같은 함수
%  =====================================================================
function tab = stream_table(st, nums, desc, gas, carbon, idx)
    MWgas = molecularWeights(gas);                     % [kg/kmol]
    nr = numel(nums);  No = nums(:);  Desc = desc(nums);
    T_C = zeros(nr, 1); P_bar = zeros(nr, 1); n_kmol_s = zeros(nr, 1); m_kg_s = zeros(nr, 1);
    x_CO = zeros(nr, 1); x_CO2 = zeros(nr, 1); x_O2 = zeros(nr, 1); x_N2 = zeros(nr, 1); x_C = zeros(nr, 1);
    for k = 1:nr
        s = st{nums(k)};
        T_C(k) = s.T - 273.15;  P_bar(k) = s.P/1e5;  n_kmol_s(k) = s.moleFR;
        if strcmp(s.phase, 'graphite')
            m_kg_s(k) = s.moleFR*meanMolecularWeight(carbon);  x_C(k) = 1;
        else
            m_kg_s(k) = s.moleFR*(MWgas'*s.X);
            x_CO(k) = s.X(idx(1)); x_CO2(k) = s.X(idx(2)); x_O2(k) = s.X(idx(3)); x_N2(k) = s.X(idx(4));
        end
    end
    tab = table(No, Desc, T_C, P_bar, n_kmol_s, m_kg_s, x_CO, x_CO2, x_O2, x_N2, x_C);
end

function a = atom_flow(s, gas)
% 스트림의 [C; O; N] 원자 유량 [kmol/s] (화학종은 CO, CO2, O2, N2, C(gr) 뿐)
    if strcmp(s.phase, 'graphite'), a = [s.moleFR; 0; 0]; return; end
    n = s.moleFR*s.X;
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');
    iO2 = speciesIndex(gas, 'O2');  iN2  = speciesIndex(gas, 'N2');
    a = [n(iCO) + n(iCO2);                   % C
         2*n(iO2) + n(iCO) + 2*n(iCO2);      % O
         2*n(iN2)];                          % N
end

function tab = balance_table(st, U, gas, carbon)
% 원소 잔차 = sum(in) - sum(out) [kmol/s],  에너지 잔차 = sum(H_in) + Q + W - sum(H_out) [W]
    nu = size(U, 1);
    Unit = strings(nu, 1);  Q_W = zeros(nu, 1);  W_W = zeros(nu, 1);
    res_C = zeros(nu, 1);  res_O = zeros(nu, 1);  res_N = zeros(nu, 1);  res_E_W = zeros(nu, 1);
    for u = 1:nu
        atoms = zeros(3, 1);  Hsum = 0;
        for k = U{u, 2}, atoms = atoms + atom_flow(st{k}, gas);  Hsum = Hsum + H_flow(st{k}, gas, carbon); end
        for k = U{u, 3}, atoms = atoms - atom_flow(st{k}, gas);  Hsum = Hsum - H_flow(st{k}, gas, carbon); end
        Unit(u) = U{u, 1};  Q_W(u) = U{u, 4};  W_W(u) = U{u, 5};
        res_C(u) = atoms(1);  res_O(u) = atoms(2);  res_N(u) = atoms(3);
        res_E_W(u) = Hsum + Q_W(u) + W_W(u);
    end
    tab = table(Unit, Q_W, W_W, res_C, res_O, res_N, res_E_W);
end
