function R = run_charging_analysis(cfg)
% RUN_CHARGING_ANALYSIS  충전 모드 (Stream 1~13) 물질수지, 에너지수지, 성능   (팀원 1)
%
%   R = run_charging_analysis()     : 기준 조건 계산 + 결과 화면 출력 (단독 실행)
%   R = run_charging_analysis(cfg)  : 조건 cfg 로 계산, 출력 없이 R 반환 (run_roundtrip 이 부름)
%
% 기준 문서: Term_Project_2026_Noon_Energy_revV4.pdf
% 스트림 형식 (수업 방식 구조체, 팀 연결 규칙 docs/interface_rules.md [3])
%   stream.T [K], stream.P [Pa], stream.X (gri30 순서 NSP x 1 몰분율), stream.moleFR [kmol/s],
%   stream.phase = 'gas' 또는 'graphite' (흑연은 X = 0 벡터, 물성은 graphite.yaml 객체로)
% 부호: Q, W 는 장치로 들어가면 +.  에너지수지 Q + W = sum(H_out) - sum(H_in)
%
% 계산 순서
%   1단계 : 재순환 루프의 조성 / 유량을 질량수지 + Boudouard 평형식으로 먼저 푼다  [Lecture 4, 5]
%   2단계 : 장치 함수를 공정도 순서대로 불러 온도와 Q, W 를 구한다             [Lecture 3, 4, 7]
%   3단계 : thermal link -> 남은 가열은 전기, 남은 냉각은 방출                   [과제 규칙]
%   4단계 : P_in, eta_ch,  5~6단계: 스트림 표, 원소/에너지수지 잔차               [과제 (a)~(c)]

%% 0. 입력 조건과 Cantera 객체 =========================================
if nargin < 1 || isempty(cfg), cfg = noon_config(); end
showResults = (nargin == 0);                  % 인자 없이 실행했을 때만 결과 출력

T_amb  = cfg.T0_C + 273.15;                   % 주위 / 저장 온도 [K]
P_op   = cfg.P_bar*1e5;                       % 시스템 압력 [Pa]
T_cell = cfg.Tcell_C + 273.15;                % 셀 온도 [K]
T_B    = cfg.TBch_C + 273.15;                 % 충전 Boudouard 반응기 온도 [K]
p0 = cfg.p0;  Ru = cfg.Ru;  F = cfg.F;        % 표준압력 [Pa], 기체상수 [J/(kmol K)], 패러데이 [C/mol]
f      = cfg.nCO2_feed;                       % 신선 CO2 공급 (stream 1) [kmol/s]
U_soec = cfg.X_soec;                          % SOEC 입구 CO2 의 CO 전환율 (0.70)

gas    = Solution('gri30.yaml');              % CO, CO2, O2, N2 (이상기체)
carbon = Solution('graphite.yaml');           % 고체 탄소 (과제 지정)
NSP  = nSpecies(gas);
iCO  = speciesIndex(gas, 'CO');   iCO2 = speciesIndex(gas, 'CO2');
iO2  = speciesIndex(gas, 'O2');   iN2  = speciesIndex(gas, 'N2');

%% 1단계. 재순환 루프의 조성 / 유량 ====================================
% stream 9 (재순환): CO = a, CO2 = b.  탄소 석출량 = c [kmol/s]
%   2~4 : CO = a,               CO2 = f + b
%   5~6 : CO = a + U(f+b),      CO2 = (1-U)(f+b)            (SOEC: CO2 -> CO + 1/2 O2)
%   7   : CO = a + U(f+b) - 2c, CO2 = (1-U)(f+b) + c        (반응기: 2CO -> C(s) + CO2)
%   7 -> 8 -> 9 는 반응 없이 전량 재순환
% 식 1 (CO 닫힘)  : a = a + U(f+b) - 2c
% 식 2 (CO2 닫힘) : b = (1-U)(f+b) + c          -> c = f,  b = 2f/U - f
% 식 3 (평형)     : K_B = (y_CO2 P/p°)/(y_CO P/p°)^2,  흑연 활동도 1  [Lecture 5]
%   y_CO2 = 1 - y_CO 를 넣으면  K_B (P/p°) y^2 + y - 1 = 0
%   양의 근 y_CO = 2/(1 + sqrt(1 + 4 K_B P/p°))  (근의 공식에서 분모를 유리화한 꼴)  -> a = b y/(1-y)
dG_B = g0_carbon(carbon, T_B, p0) + g0_gas(gas, 'CO2', T_B, p0) ...
     - 2*g0_gas(gas, 'CO', T_B, p0);          % dG°_B = g°_C + g°_CO2 - 2 g°_CO [J/kmol]
K_B  = exp(-dG_B/(Ru*T_B));                   % 석출 방향 2CO -> C + CO2
y_CO = 2/(1 + sqrt(1 + 4*K_B*P_op/p0));       % stream 7 의 CO 몰분율
c = f;  b = 2*f/U_soec - f;  a = b*y_CO/(1 - y_CO);

% 1단계 결과로 미리 정해지는 스트림 (교수님 코드에서 HEX1 의 stream7 을 미리 알고 있던 것과 같은 구조)
n1 = zeros(NSP, 1);  n1(iCO2) = f;
stream1 = make_gas_stream(T_amb, P_op, n1);   % 저장 CO2 (25 degC)
n7 = zeros(NSP, 1);  n7(iCO) = a;  n7(iCO2) = b;
stream7 = make_gas_stream(T_B, P_op, n7);     % 반응기 기체 출구 (T_B)
stream9 = make_gas_stream(T_amb, P_op, n7);   % 재순환 (25 degC)

%% 2단계. 공정도 순서로 장치 연결 ======================================
% 반환 순서: [출구 스트림(번호 순), Q, W, 상세] = 장치(입구 스트림(번호 순), 조건, Cantera 객체)
[stream2]                               = mixer(stream1, stream9, gas);
[stream3, stream8, Q_HEX1, hx1]         = HEX(stream2, stream7, cfg.eff_hex, gas);
[stream4, Q_H1]                         = heater(stream3, T_cell, gas);
[stream5, stream12, Q_SOEC, W_SOEC, soec] = SOEC(stream4, U_soec, cfg.dV_loss, p0, Ru, F, gas);
[stream6, Q_trim]                       = heater(stream5, T_B, gas);   % 5 -> 6 반응기 온도로 조절
[stream7c, stream10, Q_reactor, xi]     = carbon_reactor(stream6, T_B, K_B, p0, gas, carbon);
[stream9c, Q_recycle]                   = heater(stream8, T_amb, gas);           % 냉각 (Q < 0)
[stream11, Q_carbon]                    = heater(stream10, T_amb, gas, carbon);  % 탄소 냉각
[stream13, Q_oxygen]                    = heater(stream12, T_amb, gas);          % 산소 냉각 (벤트 전)
hx1.name = "HEX 1";

% 루프 닫힘 확인: 미리 정한 7, 9 번과 장치 함수가 계산한 7, 9 번이 같아야 한다
res_loop = max([max(abs(stream7c.moleFR*stream7c.X - stream7.moleFR*stream7.X)), ...
                max(abs(stream9c.moleFR*stream9c.X - stream9.moleFR*stream9.X))]);
stream7 = stream7c;  stream9 = stream9c;      % 이후 표/수지는 장치가 계산한 값 사용
res_lnK = log((stream7.X(iCO2)*P_op/p0)/(stream7.X(iCO)*P_op/p0)^2) - log(K_B);   % 평형 잔차
assert(res_loop < 1e-7, '재순환 루프가 닫히지 않습니다.');
assert(abs(res_lnK) < 1e-8, 'stream 7 이 Boudouard 평형을 만족하지 않습니다.');
assert(hx1.dTmin > 0, 'HEX 1 내부에서 고온측/저온측 온도가 역전됩니다.');

%% 3단계. Thermal link / 전기 가열 / 방출열 ============================
% Q 에는 생성엔탈피가 이미 들어 있으므로 반응열을 따로 더하지 않는다. [Lecture 4]
unitNames = ["Heater H1"; "SOEC"; "Trim 5-6"; "Carbon reactor"; ...
             "Recycle cooler"; "Carbon cooler"; "Oxygen cooler"];
unitQ = [Q_H1; Q_SOEC; Q_trim; Q_reactor; Q_recycle; Q_carbon; Q_oxygen];
unitT = [NaN; T_cell; NaN; T_B; NaN; NaN; NaN];          % link 대상(등온 장치)만 온도 표기
units = struct('name', num2cell(unitNames), 'Q', num2cell(unitQ), 'T', num2cell(unitT));
[units, link] = thermal_link(units, 2, 4, cfg);           % SOEC = 2, 탄소 반응기 = 4
Qel_tot  = sum([units.Qel]);                              % 전기 저항 가열 합 [W]
Qrej_tot = sum([units.Qrej]);                             % 방출열 합 [W]
% 기준: 반응기 650 degC 는 셀 850 degC 보다 차가워 열을 줄 수 없다 -> link = 0
% HEX 회수열은 stream 3 의 온도에 이미 들어 있으므로 전력에서 또 빼지 않는다.

%% 4단계. 충전 입력과 효율 =============================================
P_in   = W_SOEC + Qel_tot;                     % SOEC 전력 + 남은 전기 가열 [W]
nC     = stream11.moleFR;                      % 저장 탄소 [kmol/s]
eta_ch = nC*cfg.LHV_C/P_in;                    % eta_ch = N_C LHV_C / E_in (산소, 방출열 credit 없음)

%% 5단계. 스트림 표 (과제 a) ===========================================
st = cell(29, 1);                              % st{스트림 번호}
st(1:13) = {stream1; stream2; stream3; stream4; stream5; stream6; stream7; ...
            stream8; stream9; stream10; stream11; stream12; stream13};
desc = strings(29, 1);
desc(1:13) = ["CO2 feed"; "Mixer outlet"; "HEX cold outlet"; "SOEC inlet"; ...
    "SOEC fuel outlet"; "Reactor inlet"; "Reactor gas outlet"; "HEX hot outlet"; ...
    "Recycle"; "Deposited carbon"; "Stored carbon"; "SOEC oxygen"; "O2 before vent valve"];
streams = stream_table(st, 1:13, desc, gas, carbon, [iCO iCO2 iO2 iN2]);

%% 6단계. 장치별 / 전체 원소수지와 에너지수지 (과제 a) =================
% {장치, 입구 번호, 출구 번호, Q [W], W [W]}.  HEX 내부 전달열은 외부 Q 가 아니므로 0.
U = {"Mixer",           [1 9],  2,       0,         0; ...
     "HEX 1",           [2 7],  [3 8],   0,         0; ...
     "Heater H1",       3,      4,       Q_H1,      0; ...
     "SOEC",            4,      [5 12],  Q_SOEC,    W_SOEC; ...
     "Trim 5-6",        5,      6,       Q_trim,    0; ...
     "Carbon reactor",  6,      [7 10],  Q_reactor, 0; ...
     "Recycle cooler",  8,      9,       Q_recycle, 0; ...
     "Carbon cooler",   10,     11,      Q_carbon,  0; ...
     "Oxygen cooler",   12,     13,      Q_oxygen,  0; ...
     "CHARGING SYSTEM", 1,      [11 13], -Qrej_tot, P_in};   % 전체: 방출열 나감, 전력 들어옴
balance = balance_table(st, U, gas, carbon);
res_atm = max(abs([balance.res_C; balance.res_O; balance.res_N]));
res_E   = max(abs(balance.res_E_W));
tol_atm = 1e-8*max(1, max(cellfun(@(s) s.moleFR, st(1:13))));
tol_E   = 0.1 + 1e-8*P_in;
assert(res_atm <= tol_atm, '원소수지 잔차가 큽니다: %.3e kmol/s.', res_atm);
assert(res_E   <= tol_E,   '에너지수지 잔차가 큽니다: %.3e W.', res_E);

%% 7단계. 결과 구조체 (run_roundtrip / main 이 읽는 이름, 연결 규칙 [6]) ==
heat = table(unitNames, [units.T]' - 273.15, [units.Q]'*1e-6, [units.Qlink]'*1e-6, ...
             [units.Qel]'*1e-6, [units.Qrej]'*1e-6, ...
             'VariableNames', {'Unit', 'T_C', 'Q_MW', 'Qlink_MW', 'Qel_MW', 'Qrej_MW'});
R.mode = 'charging';  R.cfg = cfg;  R.st = st;
R.streams = streams;  R.balance = balance;
R.units = units;  R.heat = heat;  R.link = link;  R.hex = hx1;
R.eq   = struct('T_C', cfg.TBch_C, 'K_B', K_B, 'yCO', stream7.X(iCO), 'res_lnK', res_lnK, ...
                'n_recycle', stream9.moleFR, 'n_cell_in', stream4.moleFR, 'res_loop', res_loop);
R.cell = struct('E0', soec.E0, 'E_rev', soec.E_rev, 'V', soec.V, 'V_tn', soec.V_tn, ...
                'I', soec.I, 'W', W_SOEC);
R.elec = struct('W_cell', W_SOEC, 'Qel_tot', Qel_tot, 'W_sep', 0, 'W_comp', 0);
R.Qel_tot = Qel_tot;  R.Qrej_tot = Qrej_tot;  R.P_in = P_in;
R.nC = nC;  R.eta_ch = eta_ch;

%% 8단계. 단독 실행 시 결과 출력 =======================================
if showResults
    MW = 1e-6;
    fprintf('\n=========== CHARGING (P = %g bar, Tcell = %g degC, TB,ch = %g degC) ===========\n', ...
            cfg.P_bar, cfg.Tcell_C, cfg.TBch_C);
    fprintf('[1단계] K_B = %.5f, a(CO) = %.4f, b(CO2) = %.4f, c(C) = %.4f kmol/s, y_CO(7) = %.4f\n', ...
            K_B, a, b, xi, stream7.X(iCO));
    H_MW = cellfun(@(s) H_flow(s, gas, carbon), st(1:13))*MW;      % 엔탈피 유량 [MW]
    fprintf('\n[스트림 1~13] (H_MW = 엔탈피 유량)\n');  disp([streams, table(H_MW)]);
    fprintf('[HEX 1] Q = %.3f MW (Q_max = %.3f MW), 최소 온도차 %.1f K\n', Q_HEX1*MW, hx1.Qmax*MW, hx1.dTmin);
    fprintf('[SOEC, stream 4/12 조성] E° = %.4f, E_rev = %.4f, V = %.4f, V_tn = %.4f V, I = %.4e A\n', ...
            soec.E0, soec.E_rev, soec.V, soec.V_tn, soec.I);
    fprintf('\n[열부하 / link / 전기 가열 / 방출열] [MW]\n');  disp(heat);
    fprintf('  thermal link = %.3f MW (%s -> %s)\n', link.Q*MW, link.from, link.to);
    fprintf('\n[전력] SOEC %.3f + 전기 가열 %.3f = P_in %.3f MW,  eta_ch = %.2f %%\n', ...
            W_SOEC*MW, Qel_tot*MW, P_in*MW, 100*eta_ch);
    fprintf('\n[장치별 / 전체 수지 잔차]\n');  disp(balance);
    fprintf('  최대 원소 %.2e kmol/s, 최대 에너지 %.2e W, 평형 lnK %.1e, 루프 %.1e kmol/s\n', ...
            res_atm, res_E, res_lnK, res_loop);
end
end


%% =====================================================================
%  장치 함수 (입력 스트림 -> 출구 스트림, Q, W)
%  =====================================================================
function out = mixer(in1, in9, gas)
% 단열 혼합기 1 + 9 -> 2   [Lecture 3: 이상기체 혼합물, Lecture 4: 에너지수지]
%   성분 유량은 더하고 (무반응), 압력은 그대로, H2 = H1 + H9 -> (h, P, X) 로 T2 역산
    n   = in1.moleFR*in1.X + in9.moleFR*in9.X;
    out = make_gas_stream(in1.T, in1.P, n);
    out.T = T_from_H(H_flow(in1, gas) + H_flow(in9, gas), out, gas);
end

function [out, Q] = heater(in, T_out, gas, carbon)
% 히터 / 쿨러 (H1 3->4, Trim 5->6, 냉각 8->9, 10->11, 12->13)   [Lecture 4]
%   X, moleFR, P 는 그대로, T 만 지정값.  Q = H_out - H_in  (냉각이면 Q < 0)
%   흑연 스트림(10->11)도 같은 식을 쓰므로 carbon 을 선택 인자로 받는다.
    if nargin < 4, carbon = []; end
    out = in;  out.T = T_out;
    Q = H_flow(out, gas, carbon) - H_flow(in, gas, carbon);
end

function [fuel_out, oxygen_out, Q, W, soec] = SOEC(fuel_in, U, dV, p0, Ru, F, gas)
% SOEC 4 -> 5 + 12 : 등온, CO2 -> CO + 1/2 O2 (입구 CO2 의 U 만큼)   [Lecture 7]
%   패러데이 : I = 2F n_rxn       (CO 1 mol 당 전자 2 mol, kmol/s -> mol/s 로 x1000)
%   네른스트 : E_rev = -dG°/(2F) + (RT/2F) ln[(p_CO/p°)(p_O2/p°)^0.5/(p_CO2/p°)]  (stream 4, 12 조성)
%   운전전압 : V = E_rev + 0.10 V,  W = I V (> 0, 전력 투입)
%   에너지수지: Q = H5 + H12 - H4 - W   (V < V_tn 이면 Q > 0, 열이 더 필요)
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');  iO2 = speciesIndex(gas, 'O2');
    T = fuel_in.T;  P = fuel_in.P;
    nf    = fuel_in.moleFR*fuel_in.X;
    n_rxn = U*nf(iCO2);                        % 전해되는 CO2 [kmol/s]
    nf_out = nf;  nf_out(iCO) = nf(iCO) + n_rxn;  nf_out(iCO2) = nf(iCO2) - n_rxn;
    no = zeros(size(nf));  no(iO2) = n_rxn/2;
    fuel_out   = make_gas_stream(T, P, nf_out);
    oxygen_out = make_gas_stream(T, P, no);     % 순수 O2

    dG0  = (g0_gas(gas, 'CO2', T, p0) - g0_gas(gas, 'CO', T, p0) - 0.5*g0_gas(gas, 'O2', T, p0))/1000; % [J/mol]
    R    = Ru/1000;                             % [J/(mol K)]
    pCO  = fuel_in.X(iCO)*P/p0;                 % stream 4
    pCO2 = fuel_in.X(iCO2)*P/p0;
    pO2  = oxygen_out.X(iO2)*P/p0;              % stream 12 (순수 O2 -> P/p°)
    soec.E0    = -dG0/(2*F);
    soec.E_rev = soec.E0 + R*T/(2*F)*log(pCO*sqrt(pO2)/pCO2);
    soec.V     = soec.E_rev + dV;
    soec.I     = 2*F*n_rxn*1000;                % [A]
    W  = soec.I*soec.V;                         % [W]
    dH = H_flow(fuel_out, gas) + H_flow(oxygen_out, gas) - H_flow(fuel_in, gas);
    Q  = dH - W;
    soec.V_tn = dH/soec.I;                      % 열중립 전압
end

function [gas_out, carbon_out, Q, xi] = carbon_reactor(in, T_B, K_B, p0, gas, carbon)
% 탄소 반응기 + 완전 고체 분리 6 -> 7 + 10 : 등온 T_B, 2CO -> C(s) + CO2 평형   [Lecture 5, 6]
%   입구 CO = m, CO2 = n, 총유량 N.  진행도 xi 이면 출구 CO = m - 2xi, CO2 = n + xi, 총유량 N - xi
%   평형식 (n + xi)(N - xi)(p°/P) = K_B (m - 2xi)^2  ->  A xi^2 - B xi + C = 0
%      A = r + 4K_B,  B = r(N - n) + 4K_B m,  C = K_B m^2 - r n N,   r = p°/P
%   작은 양의 근 xi = 2C/(B + sqrt(B^2 - 4AC))   (근의 공식에서 분모를 유리화한 꼴)
%   Q = H7 + H10 - H6  (생성엔탈피 포함, 반응열 따로 더하지 않음)
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');
    rates = in.moleFR*in.X;  m = rates(iCO);  n = rates(iCO2);  N = in.moleFR;
    r  = p0/in.P;
    Aq = r + 4*K_B;  Bq = r*(N - n) + 4*K_B*m;  Cq = K_B*m^2 - r*n*N;
    assert(Cq > 0 && Bq^2 - 4*Aq*Cq >= 0, '이 입구 조건에서는 탄소가 석출되지 않습니다.');
    xi = 2*Cq/(Bq + sqrt(Bq^2 - 4*Aq*Cq));
    assert(xi > 0 && xi < m/2, '탄소 석출 진행도가 물리적이지 않습니다.');
    rates(iCO) = m - 2*xi;  rates(iCO2) = n + xi;
    gas_out    = make_gas_stream(T_B, in.P, rates);
    carbon_out = make_carbon_stream(T_B, in.P, xi, numel(in.X));
    Q = H_flow(gas_out, gas) + H_flow(carbon_out, gas, carbon) - H_flow(in, gas);
end

function [cold_out, hot_out, Q_transfer, hx] = HEX(cold_in, hot_in, eff, gas)
% 단열 향류 열교환기 (충전 HEX 1: 2, 7 -> 3, 8)   [과제 가정, Lecture 10 재생(regeneration)]
%   Q_max = min(고온측이 Tc,in 까지 식을 때 내놓는 열, 저온측이 Th,in 까지 데워질 때 받는 열)  (입구 엔탈피 기준)
%   Q = eff Q_max,  H_c,out = H_c,in + Q,  H_h,out = H_h,in - Q  ->  (h, P, X) 로 출구 T
%   장치 경계는 단열이므로 수지표의 Q = W = 0. Q_transfer 는 내부 전달열.
    assert(hot_in.T > cold_in.T, '열교환기: 고온측 입구가 저온측 입구보다 뜨거워야 합니다.');
    Hh_in = H_flow(hot_in, gas);
    Hc_in = H_flow(cold_in, gas);
    hot_at_Tc  = hot_in;   hot_at_Tc.T  = cold_in.T;
    cold_at_Th = cold_in;  cold_at_Th.T = hot_in.T;
    Qmax = min(Hh_in - H_flow(hot_at_Tc, gas), H_flow(cold_at_Th, gas) - Hc_in);
    Q_transfer = eff*Qmax;
    hot_out  = hot_in;   hot_out.T  = T_from_H(Hh_in - Q_transfer, hot_in, gas);
    cold_out = cold_in;  cold_out.T = T_from_H(Hc_in + Q_transfer, cold_in, gas);

    % 과제: "열이 전 구간에서 고온 -> 저온으로 흐르는지 확인"
    %   누적 전달열 q 를 21 점으로 나눠, 향류에서 같은 위치에 맞닿는 두 유체의 온도차를 본다
    dT = zeros(21, 1);
    for j = 0:20
        q = Q_transfer*j/20;
        dT(j + 1) = T_from_H(Hh_in - Q_transfer + q, hot_in, gas) - T_from_H(Hc_in + q, cold_in, gas);
    end
    hx = struct('name', "", 'Q', Q_transfer, 'Qmax', Qmax, 'dTmin', min(dT), ...
                'Th_in', hot_in.T, 'Th_out', hot_out.T, 'Tc_in', cold_in.T, 'Tc_out', cold_out.T);
end

function [units, link] = thermal_link(units, iCell, iRx, cfg)
% 과제의 thermal link 규칙 (셀 <-> Boudouard 반응기, 같은 모드 안에서만)
%   (1) 음(-)의 열부하 장치(donor) -> 양(+)의 열부하 장치(receiver)
%   (2) donor 온도 >= receiver 온도 + dT_link (20 K)
%   (3) Q_link = min(f_link |Q_donor|, Q_receiver)
%   (4) 남은 양의 열부하 = 전기 저항 가열 (효율 100 %),  (5) 남은 음의 열부하 = 방출
    Qc = units(iCell).Q;  Tc = units(iCell).T;
    Qr = units(iRx).Q;    Tr = units(iRx).T;
    link = struct('Q', 0, 'from', 'none', 'to', 'none');
    dQ  = zeros(numel(units), 1);               % link 로 받은 열(+) / 내준 열(-)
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
% 엔탈피 유량 H = mdot h_mass [W].  Cantera 엔탈피는 생성엔탈피 포함(298.15 K 원소 기준)  [Lecture 4]
    if strcmp(s.phase, 'graphite')
        set(carbon, 'T', s.T, 'P', s.P);
        H = s.moleFR*meanMolecularWeight(carbon)*enthalpy_mass(carbon);
    else
        set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
        H = s.moleFR*meanMolecularWeight(gas)*enthalpy_mass(gas);
    end
end

function T = T_from_H(H, s, gas)
% 엔탈피 유량 H [W] -> 온도 [K]  (Cantera session HW#2-(3) 단열화염온도와 같은 방법)
%   조성을 먼저 맞추고, h = H/mdot [J/kg] 와 P 로 상태를 정한 뒤 temperature 로 꺼낸다.
    set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
    mdot = s.moleFR*meanMolecularWeight(gas);          % [kg/s]
    set(gas, 'H', H/mdot, 'P', s.P);                   % setState_HP
    T = temperature(gas);
end

function g = g0_gas(gas, name, T, p0)
% 순수 기체의 표준 몰 Gibbs 에너지 g°(T) [J/kmol] (p° = 1 bar)   [Cantera session HW#2-(5)]
    set(gas, 'T', T, 'P', p0, 'X', [name ':1']);
    g = gibbs_mole(gas);
end

function g = g0_carbon(carbon, T, p0)
% 흑연의 표준 몰 Gibbs 에너지 g°(T) [J/kmol]
    set(carbon, 'T', T, 'P', p0);
    g = gibbs_mole(carbon);
end


%% =====================================================================
%  표 / 검산 (과제 a)
%  =====================================================================
function tab = stream_table(st, nums, desc, gas, carbon, idx)
% 스트림 번호별 T, P, 몰유량, 질량유량, 조성 표 (충전 / 방전 같은 열 이름)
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
% 스트림의 [C; O; N] 원자 유량 [kmol/s]
%   이 모델의 화학종은 CO, CO2, O2, N2, C(gr) 뿐이다 (과제: 지정된 반응만 일어남).
    if strcmp(s.phase, 'graphite'), a = [s.moleFR; 0; 0]; return; end
    n = s.moleFR*s.X;                                  % 성분별 몰유량
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');
    iO2 = speciesIndex(gas, 'O2');  iN2  = speciesIndex(gas, 'N2');
    a = [n(iCO) + n(iCO2);                   % C : CO 1개, CO2 1개
         2*n(iO2) + n(iCO) + 2*n(iCO2);      % O : O2 2개, CO 1개, CO2 2개
         2*n(iN2)];                          % N : N2 2개
end

function tab = balance_table(st, U, gas, carbon)
% 장치별 / 전체 수지 잔차 (과제 a)
%   원소 잔차   = sum(원자 유량 in) - sum(원자 유량 out)   [kmol/s]
%   에너지 잔차 = sum(H_in) + Q + W - sum(H_out)            [W]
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
