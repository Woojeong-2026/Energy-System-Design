%% main.m
%  Energy System Design (38609) 2026 Fall - Term Project
%  Carbon Oxygen Energy Storage Inspired by Noon Energy
%
%  팀원 3 (통합 담당): 물성 계산 규칙 / 팀 연결 규칙 + 전체 시스템 통합 + 민감도 분석
%
%  팀원 (이름 / 학번)
%    팀원 1 (충전 모드, Stream 1~13)   : 조수빈 / 2495028
%    팀원 2 (방전 모드, Stream 14~29)  : 김유정 / 2372010
%    팀원 3 (물성·통합·분석)           : 정우정 / 2470040
%
%  기준 문서: Term_Project_2026_Noon_Energy_revV4.pdf
%
%  이 스크립트 하나로 보고서의 모든 결과를 재현한다 (과제: "single main MATLAB script").
%    [1] 기준 조건 (P = 5 bar, Tcell = 850 degC)
%        (a) Stream 1~29 표, 원소/에너지수지 잔차
%        (b) 충전 입력 전력, 방전 순출력, 열부하/회수열/방출열
%        (c) 충전/방전/왕복 효율, 운전 시간 맞추기
%    [2] (d) 압력 스윕     P = 1, 2, 5, 10 bar
%    [3] (e) 셀 온도 스윕  Tcell = 750, 800, 850, 900 degC
%    [4] (f) 손실 내역과 민감도 분석 (효율 개선 방향)
%    [5] (f) 개선안 계산 (system/run_improvement_analysis.m)
%        과제 가정 안의 누적 개선안 ①~⑤, 동일 압력 스캔(①②③⑤), thermal link 경계값 점검,
%        cf. 과제 가정 밖 설계 제안: 충전·방전 압력 분리 (CO2 재압축 일 포함)
%    [6] 그림
%  결과 CSV/PNG 는 results/ 폴더에 저장된다.
%
%  필요: MATLAB R2026a, Cantera 3.0.0 MATLAB toolbox (경로 등록)
%
%  폴더 구성
%    noon_config.m              : 과제 지정 조건 (모든 입력값)                       (팀원 3)
%    run_charging_analysis.m    : 충전 모드 Stream 1~13                             (팀원 1)
%    run_discharging_analysis.m : 방전 모드 Stream 14~29                            (팀원 2)
%      두 파일 모두 R = run_xxx_analysis(cfg) 로 부르면 화면 출력 없이 결과만 돌려준다.
%      인자 없이 단독 실행하면 각 모드만 따로 분석한다.
%    system/run_roundtrip.m     : 충전 + 방전 실행, 운전 시간 맞추기, 왕복 효율, 손실 내역 (팀원 3)
%    system/check_mode_result.m : 두 모드 결과가 연결 규칙(이름, 단위, 부호)을 지키는지 검사 (팀원 3)
%    system/run_improvement_analysis.m : (f) 개선안 누적 계산, 경계값 점검, cf. 압력 분리 (팀원 3)
%    docs/interface_rules.md    : 팀 연결 규칙 전문 (스트림 형식, 장치 함수 입출력, 단위, 부호, 결과 필드)
%
%  물성 계산 (연결 규칙 [2])
%    각 모드 파일이 Cantera 를 직접 set/get 한다 (수업 방식, 별도 물성 도우미 함수 없음).
%      기체: Solution('gri30.yaml'),  흑연: Solution('graphite.yaml') (과제 지정)
%      예) set(gas, 'T', T, 'P', P, 'X', X);  h = enthalpy_mole(gas);      % [J/kmol]
%          set(gas, 'H', h_mass, 'P', P);     T = temperature(gas);        % h_mass [J/kg]
%    장치 함수 구조(혼합기, HEX, 히터, 셀 ...)는 그대로 두고, 그 안의 물성 계산만 set/get 으로 쓴다.
%
%  부호 규약 (전체 공통, 연결 규칙 [5])
%    수지 부호  : Q > 0 장치로 들어가는 열 (가열 필요),  W > 0 장치로 들어가는 전력
%                 에너지수지 Q + W = sum(H_out) - sum(H_in)   (발전하는 SOFC 의 W 는 음수)
%    성능표 부호: P_in (충전 입력), P_out (방전 순출력), 셀 전력, 분리기·압축 전력, 전기 가열은 양수 크기로 표기
%    단위       : 계산은 SI (kmol/s, K, Pa, W). 표에서만 MW, degC, bar 로 바꾼다.

clear; clc; close all;

here = fileparts(mfilename('fullpath'));         % 이 스크립트가 있는 폴더
if isempty(here), here = pwd; end                % 섹션 단위로 실행할 때는 현재 폴더 사용
addpath(here, fullfile(here, 'system'));         % 최상위(모드 파일, noon_config) + 통합 함수 폴더

outdir = fullfile(here, 'results');              % 결과 저장 폴더
if ~exist(outdir, 'dir'), mkdir(outdir); end

cfg = noon_config();                             % 과제 기준 조건
MW  = 1e-6;                                      % W -> MW 환산 계수

%% [1] 기준 조건 ------------------------------------------------------------
fprintf('\n================ [1] 기준 조건: P = %g bar, Tcell = %g degC ================\n', ...
        cfg.P_bar, cfg.Tcell_C);
B   = run_roundtrip(cfg);                        % 충전 + 방전 + 왕복 효율 (+ 연결 규칙 검사)
ch  = B.ch;                                      % 충전 모드 결과 (Stream 1~13)
dis = B.dis;                                     % 방전 모드 결과 (Stream 14~29)

% ---- 물성 확인: Cantera 의 h, s, g 관계 (과제: enthalpy, entropy, standard Gibbs energy) ----
%   두 모드 파일은 평형상수 K_B 와 E° 계산에 gibbs_mole (순수 성분, p° = 1 bar) 을 쓴다.
%   같은 상태에서 g° = h° - T s° 로 따로 계산해 같은 값인지 확인한다. [J/kmol]
gas_chk = Solution('gri30.yaml');  c_chk = Solution('graphite.yaml');
T_chk = [cfg.TBch_C, cfg.TBdis_C, cfg.Tcell_C] + 273.15;     % 반응기·셀 온도 [K]
fprintf('\n--- 물성 확인: g° = h° - T s° (Cantera, p° = 1 bar) ---\n');
for T = T_chk
    for sp = ["CO", "CO2", "O2", "N2", "C(gr)"]                      % 과제 지정 물질 5개
        if sp == "C(gr)"
            ph = c_chk;  set(ph, 'T', T, 'P', cfg.p0);
        else
            ph = gas_chk;  set(ph, 'T', T, 'P', cfg.p0, 'X', char(sp + ":1"));
        end
        g_direct = gibbs_mole(ph);                                   % [J/kmol]
        g_hs     = enthalpy_mole(ph) - T*entropy_mole(ph);           % h - T s [J/kmol]
        fprintf('  T = %6.1f K  %-6s  h = %9.2f MJ/kmol  s = %7.2f kJ/(kmol K)  g = %9.2f MJ/kmol  |g - (h - Ts)| = %.1e J/kmol\n', ...
                T, sp, enthalpy_mole(ph)*1e-6, entropy_mole(ph)*1e-3, g_direct*1e-6, abs(g_direct - g_hs));
    end
end

% ---- 물성 출처 확인: 298.15 K 생성엔탈피를 NIST-JANAF 표 값과 비교 [MJ/kmol] ----
%   Cantera 엔탈피는 298.15 K 원소 기준이므로 298.15 K 값이 곧 표준 생성엔탈피다.
fprintf('--- 물성 확인: 298.15 K 생성엔탈피, Cantera vs NIST-JANAF [MJ/kmol] ---\n');
sp_ref = ["CO", "CO2", "O2", "N2", "C(gr)"];
h_ref  = [-110.53, -393.52, 0, 0, 0];                            % NIST-JANAF 표 값
for k = 1:numel(sp_ref)
    if sp_ref(k) == "C(gr)"
        set(c_chk, 'T', 298.15, 'P', cfg.p0);  h_ct = enthalpy_mole(c_chk);
    else
        set(gas_chk, 'T', 298.15, 'P', cfg.p0, 'X', char(sp_ref(k) + ":1"));  h_ct = enthalpy_mole(gas_chk);
    end
    fprintf('  %-6s  Cantera %9.3f   NIST-JANAF %9.3f   차이 %7.3f\n', ...
            sp_ref(k), h_ct*1e-6, h_ref(k), h_ct*1e-6 - h_ref(k));
end

% ---- (a) 스트림 표: 몰유량, 질량유량, 조성, 온도, 압력 ----
streams = [ch.streams; dis.streams];             % Stream 1~29 를 한 표로
fprintf('\n--- (a) Stream 1~29 ---\n');
disp(streams);
writetable(streams, fullfile(outdir, 'base_streams.csv'));

% ---- (a) 원소수지 / 에너지수지 잔차 (장치별 + 전체 시스템) ----
balance = [ch.balance; dis.balance];
fprintf('--- (a) 원소수지 [kmol/s] / 에너지수지 [W] 잔차 ---\n');
disp(balance);
writetable(balance, fullfile(outdir, 'base_balance.csv'));
fprintf('  최대 원소 잔차   = %.2e kmol/s\n', ...
        max(abs([balance.res_C; balance.res_O; balance.res_N])));
fprintf('  최대 에너지 잔차 = %.2e W  (충전 입력 전력 대비 %.1e)\n', ...
        max(abs(balance.res_E_W)), max(abs(balance.res_E_W))/ch.P_in);

% ---- 화학평형 / 재순환 ----
fprintf('\n--- Boudouard 평형 (K_B = (p_CO2/p°)/(p_CO/p°)^2) 과 순환량 ---\n');
fprintf('  충전 %g degC: K_B = %.4f, y_CO(7)  = %.4f, 셀 입구 n4  = %.4f kmol/s, 잔차 %.1e\n', ...
        ch.eq.T_C, ch.eq.K_B, ch.eq.yCO, ch.eq.n_cell_in, ch.eq.res_lnK);
fprintf('  방전 %g degC: K_B = %.4f, y_CO(18) = %.4f, 셀 입구 n19 = %.4f kmol/s, 잔차 %.1e\n', ...
        dis.eq.T_C, dis.eq.K_B, dis.eq.yCO, dis.eq.n_cell_in, dis.eq.res_lnK);

% ---- 셀 / 분리기 전기화학 ----
fprintf('\n--- 셀 전압 ---\n');
fprintf('  SOEC: E° = %.4f V, E_rev = %.4f V, V_ch  = %.4f V, V_tn = %.4f V, I = %.4e A\n', ...
        ch.cell.E0, ch.cell.E_rev, ch.cell.V, ch.cell.V_tn, ch.cell.I);
fprintf('  SOFC: E° = %.4f V, E_rev = %.4f V, V_dis = %.4f V, V_tn = %.4f V, I = %.4e A\n', ...
        dis.cell.E0, dis.cell.E_rev, dis.cell.V, dis.cell.V_tn, dis.cell.I);
fprintf('  CO2 분리기: x_CO2,15 = %.4f, V_sep,rev = %.5f V, I_sep = %.4e A\n', ...
        dis.sep.xCO2_15, dis.sep.V, dis.sep.I);

% ---- (b) 열부하 / thermal link / 전기 가열 / 방출열 ----
fprintf('\n--- (b) 충전 모드 열부하 [MW] ---\n');   disp(ch.heat);
fprintf('--- (b) 방전 모드 열부하 [MW] ---\n');     disp(dis.heat);
writetable(ch.heat,  fullfile(outdir, 'base_heat_charging.csv'));
writetable(dis.heat, fullfile(outdir, 'base_heat_discharging.csv'));

fprintf('--- (b) thermal link ---\n');
fprintf('  충전: %.3f MW (%s -> %s)\n', ch.link.Q*MW,  ch.link.from,  ch.link.to);
fprintf('  방전: %.3f MW (%s -> %s)\n', dis.link.Q*MW, dis.link.from, dis.link.to);

fprintf('--- (b) 열교환기 (recuperator) ---\n');
hexAll = [ch.hex; dis.hex];
for k = 1:numel(hexAll)
    h = hexAll(k);
    fprintf('  %s: Q = %8.3f MW (Q_max = %8.3f MW), 고온측 %.1f -> %.1f degC, 저온측 %.1f -> %.1f degC, 최소 온도차 %.1f K\n', ...
            h.name, h.Q*MW, h.Qmax*MW, h.Th_in - 273.15, h.Th_out - 273.15, ...
            h.Tc_in - 273.15, h.Tc_out - 273.15, h.dTmin);
    if h.dTmin <= 0                              % 열이 고온 -> 저온으로 흐르는지 확인
        warning('%s 내부에서 온도가 역전됩니다 (최소 온도차 %.2f K).', h.name, h.dTmin);
    end
end

% ---- (b) 전력 내역 ----
fprintf('\n--- (b) 충전 입력 전력 [MW] ---\n');
fprintf('  셀 전력 W_cell         : %9.3f\n', ch.elec.W_cell*MW);
fprintf('  전기 가열 합계         : %9.3f\n', ch.elec.Qel_tot*MW);
fprintf('  P_in                   : %9.3f\n', ch.P_in*MW);
fprintf('--- (b) 방전 순출력 [MW] ---\n');
fprintf('  셀 전력 W_cell         : %9.3f\n', dis.elec.W_cell*MW);
fprintf('  CO2 분리기 W_sep       : %9.3f\n', -dis.elec.W_sep*MW);
fprintf('  공기 압축 W_comp       : %9.3f\n', -dis.elec.W_comp*MW);
fprintf('  전기 가열 합계         : %9.3f\n', -dis.elec.Qel_tot*MW);
fprintf('  P_out                  : %9.3f\n', dis.P_out*MW);
fprintf('  방출열 합계: 충전 %.3f MW, 방전 %.3f MW, 배기(29) 현열 %.3f MW\n', ...
        ch.Qrej_tot*MW, dis.Qrej_tot*MW, dis.Q_exhaust*MW);

% ---- (c) 효율 ----
% 같은 탄소 재고 N_C 로 맞춘다: N_C = nC_ch t_ch = nC_dis t_dis
%   eta_ch  = N_C LHV_C / E_in  = nC_ch LHV_C / P_in
%   eta_dis = E_out / (N_C LHV_C) = P_out / (nC_dis LHV_C)
%   eta_RT  = E_out / E_in = eta_ch eta_dis
fprintf('\n--- (c) 효율 (LHV_C = %.1f kJ/mol) ---\n', cfg.LHV_C*1e-6);
fprintf('  운전 시간 비 t_dis/t_ch = %.4f  (N_C,stored = N_C,consumed)\n', B.t_ratio);
fprintf('  eta_ch  = %.4f (%.2f %%)\n', B.eta_ch,  100*B.eta_ch);
fprintf('  eta_dis = %.4f (%.2f %%)\n', B.eta_dis, 100*B.eta_dis);
fprintf('  eta_RT  = %.4f (%.2f %%)   [E_out/E_in 직접 계산: %.4f]\n', ...
        B.eta_RT, 100*B.eta_RT, B.eta_RT_energy);

% ---- (c) 맞추지 않은 전력의 비가 왕복 효율이 아닌 이유 (수치 예) ----
% 방전 탄소 소비 속도만 2 kmol/s 로 바꾸면 P_out 이 2배가 되어 P_out/P_in 도 2배가 된다.
% 그러나 같은 탄소 재고는 절반 시간에 소진되므로(t_dis = t_ch/2) 에너지 비 E_out/E_in 은 그대로다.
% 즉 전력의 비는 두 모드의 탄소 처리 속도를 어떻게 잡느냐에 따라 달라지는 값이고,
% 왕복 효율은 같은 N_C 에 대한 에너지의 비로만 정의된다.
B2 = run_roundtrip(noon_config('nC_dis', 2.0));
fprintf('  [예] 방전 속도 2 kmol/s: P_out/P_in = %.4f (전력 비),  t_dis/t_ch = %.2f,  E_out/E_in = %.4f (왕복 효율)\n', ...
        B2.dis.P_out/B2.ch.P_in, B2.t_ratio, B2.eta_RT_energy);

%% [2] (d) 압력 스윕 --------------------------------------------------------
P_list = [1 2 5 10];                             % 시스템 압력 [bar]
sweepP = table();
for k = 1:numel(P_list)
    C = run_roundtrip(noon_config('P_bar', P_list(k)));
    sweepP = [sweepP; summary_row(C)];                                   %#ok<AGROW>
    save_case(C, outdir, sprintf('P%gbar', P_list(k)));                  % (a)~(c) 표 저장
end
fprintf('\n================ [2] (d) 압력 스윕 (Tcell = %g degC) ================\n', cfg.Tcell_C);
disp(sweepP);
writetable(sweepP, fullfile(outdir, 'sweep_pressure.csv'));

%% [3] (e) 셀 온도 스윕 (반응기 온도는 그대로) ------------------------------
T_list = [750 800 850 900];                      % 셀 온도 [degC]
sweepT = table();
for k = 1:numel(T_list)
    C = run_roundtrip(noon_config('Tcell_C', T_list(k)));
    sweepT = [sweepT; summary_row(C)];                                   %#ok<AGROW>
    save_case(C, outdir, sprintf('Tcell%gC', T_list(k)));
end
fprintf('\n================ [3] (e) 셀 온도 스윕 (P = %g bar) ================\n', cfg.P_bar);
disp(sweepT);
writetable(sweepT, fullfile(outdir, 'sweep_Tcell.csv'));
% 셀 온도가 방전 반응기 온도(800 degC) + 20 K 보다 낮으면 thermal link 가 끊겨
% 가스화 열을 전부 전기로 공급해야 하므로 방전 순출력이 음수가 될 수 있다.
if any(sweepT.P_out_MW <= 0)
    fprintf('  주의: P_out <= 0 인 조건이 있습니다 (순발전 불가). Qlink_dis_MW 열을 확인하세요.\n');
end

%% [4] (f) 손실 내역과 민감도 분석 ------------------------------------------
fprintf('\n================ [4] (f) 손실 내역과 민감도 ================\n');

% ---- 손실 내역: 충전 입력 전기 1 단위가 어디로 사라지는가 (탄소 1 kmol 기준) ----
%   e_in - e_out = sum(방출열) + 배기 현열
fprintf('--- 기준 조건 손실 내역 (e_in = %.2f, e_out = %.2f MJ/kmol-C) ---\n', ...
        B.e_in*MW, B.e_out*MW);
disp(B.loss);
fprintf('  사이클 에너지 닫힘 잔차 = %.2e J/kmol-C\n', B.closure);
writetable(B.loss, fullfile(outdir, 'base_loss_breakdown.csv'));

% ---- 참고: 가역전압을 셀 출구 조성으로 계산했다면 (revV4 는 입구 4/12, 19/27 조성 사용) ----
%   셀 전류 I 와 손실 0.10 V 는 그대로, E_rev 만 출구 조성(5/12, 20/28)으로 바꾼 비교.
%   충전: V < V_tn 이므로 늘어난 셀 전력만큼 SOEC 흡열(전기 가열)이 줄어 P_in 은 그대로.
%   방전: 줄어든 발전만큼 SOFC 발열이 늘지만 link 는 이미 가스화기 흡열(받는 쪽)로 제한되어
%         늘어난 열은 전부 방출 -> P_out 은 I*dE 만큼 감소.
iCO = speciesIndex(gas_chk, 'CO');  iCO2 = speciesIndex(gas_chk, 'CO2');  iO2 = speciesIndex(gas_chk, 'O2');
Tc  = cfg.Tcell_C + 273.15;  Pp = cfg.P_bar*1e5/cfg.p0;           % 셀 온도 [K], P/p° [-]
Rm  = cfg.Ru/1000;                                                % [J/(mol K)]
Erev = @(E0, sf, so) E0 + Rm*Tc/(2*cfg.F)*log((sf.X(iCO)*Pp)*sqrt(so.X(iO2)*Pp)/(sf.X(iCO2)*Pp));
E_ch_out  = Erev(ch.cell.E0,  ch.st{5},   ch.st{12});             % 출구 5, 12
E_dis_out = Erev(dis.cell.E0, dis.st{20}, dis.st{28});            % 출구 20, 28
P_out_ref = dis.P_out - dis.cell.I*(dis.cell.E_rev - E_dis_out);
assert(E_ch_out + cfg.dV_loss < ch.cell.V_tn, '출구 조성 기준에서도 V < V_tn 이어야 합니다.');
assert(dis.link.Q < cfg.f_link*abs(dis.units(string({dis.units.name}) == "SOFC").Q), ...
       'link 가 가스화기 흡열로 제한되는 경우에만 이 비교가 성립합니다.');
fprintf('--- 참고: 가역전압 조성 비교 (revV4 = 입구 조성) ---\n');
fprintf('  SOEC E_rev: 입구 4/12 %.4f V, 출구 5/12 %.4f V -> 셀 전력 %+.2f MW, 전기 가열 %+.2f MW, P_in 그대로\n', ...
        ch.cell.E_rev, E_ch_out, ch.cell.I*(E_ch_out - ch.cell.E_rev)*MW, -ch.cell.I*(E_ch_out - ch.cell.E_rev)*MW);
fprintf('  SOFC E_rev: 입구 19/27 %.4f V, 출구 20/28 %.4f V -> P_out %.2f -> %.2f MW, eta_RT %.2f -> %.2f %%\n', ...
        dis.cell.E_rev, E_dis_out, dis.P_out*MW, P_out_ref*MW, 100*B.eta_RT, 100*(P_out_ref/dis.nC)/(ch.P_in/ch.nC));

% ---- 민감도: 한 번에 변수 하나만 바꾼다 (나머지는 기준 조건) ----
%   {설정 이름, 시험 값들}
sens_def = { ...
    'eff_hex',   [0.75 0.95];   ...  % 열교환기 유용도
    'lambda_O2', [2 4];         ...  % 공기 과잉률 (양론 대비 O2 배수)
    'dV_loss',   [0.05 0.15];   ...  % 셀 전압 손실 [V]
    'U_sofc',    [0.6 0.9];     ...  % SOFC 연료 이용률
    'X_soec',    [0.5 0.9];     ...  % SOEC CO2 전환율
    'TBdis_C',   [750 830];     ...  % 방전 반응기 온도 [degC]
    'TBch_C',    [600 700 870]; ...  % 충전 반응기 온도 [degC] (870 = Tcell + 20 K, link 작동)
    'f_link',    [0.70 1.00]};       % thermal link 회수 비율
Parameter = strings(0, 1);  Value = zeros(0, 1);
eta_ch_pct = zeros(0, 1);  eta_dis_pct = zeros(0, 1);  eta_RT_pct = zeros(0, 1);
d_eta_RT_pt = zeros(0, 1);
for i = 1:size(sens_def, 1)
    for v = sens_def{i, 2}
        C = run_roundtrip(noon_config(sens_def{i, 1}, v));
        Parameter(end + 1, 1)   = sens_def{i, 1};                        %#ok<SAGROW>
        Value(end + 1, 1)       = v;                                     %#ok<SAGROW>
        eta_ch_pct(end + 1, 1)  = 100*C.eta_ch;                          %#ok<SAGROW>
        eta_dis_pct(end + 1, 1) = 100*C.eta_dis;                         %#ok<SAGROW>
        eta_RT_pct(end + 1, 1)  = 100*C.eta_RT;                          %#ok<SAGROW>
        d_eta_RT_pt(end + 1, 1) = 100*(C.eta_RT - B.eta_RT);             %#ok<SAGROW> % 기준 대비 변화 [%p]
    end
end
sens = table(Parameter, Value, eta_ch_pct, eta_dis_pct, eta_RT_pct, d_eta_RT_pt);
fprintf('--- 민감도 (기준 eta_RT = %.2f %%) ---\n', 100*B.eta_RT);
disp(sens);
writetable(sens, fullfile(outdir, 'sensitivity.csv'));

%% [5] (f) 개선안 계산 ------------------------------------------------------
%   A. 과제 가정 안: ①+②+③ (eff_hex 0.95, lambda_O2 2, TB,ch 870) 에 ④ P 1 bar, ⑤ TB,dis 830 을 누적
%      + 제안 운전점 ①~⑤ (P 2 bar), D. 동일 압력 스캔 P = 1~10 bar (①②③⑤ 설정)
%   B. thermal link 경계값(20 K) 점검: TB,ch 869/870/880, TB,dis 830/831, Tcell 820/819
%   C. cf. 과제 가정 밖: 충전·방전 압력 분리 (revV4 는 같은 압력 P 로 CO2 저장)
fprintf('\n================ [5] (f) 개선안 ================\n');
IMP = run_improvement_analysis(B, outdir);

%% [6] 그림 -----------------------------------------------------------------
% (d) 압력 영향: 평형, 순환량, 셀 전압, 압축 전력, 효율
figure('Name', '(d) Pressure sweep', 'Color', 'w', 'Position', [100 100 1100 650]);
subplot(2, 3, 1);
plot(sweepP.P_bar, sweepP.yCO_ch, 'o-', sweepP.P_bar, sweepP.yCO_dis, 's-', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('y_{CO} at reactor outlet [-]'); title('Boudouard equilibrium');
legend('charging (650 °C)', 'discharging (800 °C)', 'Location', 'best');
subplot(2, 3, 2);
plot(sweepP.P_bar, sweepP.n_cell_ch, 'o-', sweepP.P_bar, sweepP.n_cell_dis, 's-', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('Cell fuel inlet flow [kmol/s]'); title('Circulation rate');
legend('stream 4', 'stream 19', 'Location', 'best');
subplot(2, 3, 3);
plot(sweepP.P_bar, sweepP.V_ch, 'o-', sweepP.P_bar, sweepP.V_dis, 's-', ...
     sweepP.P_bar, sweepP.Erev_ch, 'o--', sweepP.P_bar, sweepP.Erev_dis, 's--', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('Voltage [V]'); title('Cell voltage');
legend('V_{ch}', 'V_{dis}', 'E_{rev,ch}', 'E_{rev,dis}', 'Location', 'best');
subplot(2, 3, 4);
plot(sweepP.P_bar, sweepP.Wcomp_MW, 'o-', sweepP.P_bar, sweepP.Wsep_MW, 's-', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('Power [MW]'); title('Compression / separation power');
legend('air compressor', 'CO_2 separator', 'Location', 'best');
subplot(2, 3, 5);
plot(sweepP.P_bar, sweepP.P_in_MW, 'o-', sweepP.P_bar, sweepP.P_out_MW, 's-', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('Power [MW]'); title('Charge input / discharge net output');
legend('P_{in}', 'P_{out}', 'Location', 'best');
subplot(2, 3, 6);
plot(sweepP.P_bar, sweepP.eta_ch_pct, 'o-', sweepP.P_bar, sweepP.eta_dis_pct, 's-', ...
     sweepP.P_bar, sweepP.eta_RT_pct, '^-', 'LineWidth', 1.5); grid on;
xlabel('P [bar]'); ylabel('Efficiency [%]'); title('Efficiency');
legend('\eta_{ch}', '\eta_{dis}', '\eta_{RT}', 'Location', 'best');
saveas(gcf, fullfile(outdir, 'fig_sweep_pressure.png'));

% (e) 셀 온도 영향: 전압, 전기 가열, thermal link, 효율
figure('Name', '(e) Cell temperature sweep', 'Color', 'w', 'Position', [120 120 1100 650]);
% 방전 thermal link 경계: Tcell = TB,dis + dT_link (= 820 degC). 그 아래에서는 link 0 (계단 변화)
T_link = cfg.TBdis_C + cfg.dT_link;
subplot(2, 2, 1);
plot(sweepT.Tcell_C, sweepT.V_ch, 'o-', sweepT.Tcell_C, sweepT.V_dis, 's-', ...
     sweepT.Tcell_C, sweepT.Erev_ch, 'o--', sweepT.Tcell_C, sweepT.Erev_dis, 's--', 'LineWidth', 1.5); grid on;
xlabel('T_{cell} [°C]'); ylabel('Voltage [V]'); title('Cell voltage');
legend('V_{ch}', 'V_{dis}', 'E_{rev,ch}', 'E_{rev,dis}', 'Location', 'best');
xline(T_link, ':', 'HandleVisibility', 'off');
subplot(2, 2, 2);
plot(sweepT.Tcell_C, sweepT.Qel_ch_MW, 'o-', sweepT.Tcell_C, sweepT.Qel_dis_MW, 's-', ...
     sweepT.Tcell_C, sweepT.Qlink_dis_MW, '^-', 'LineWidth', 1.5); grid on;
xlabel('T_{cell} [°C]'); ylabel('Heat [MW]'); title('Electric heating and thermal link');
legend('Q_{el} charging', 'Q_{el} discharging', 'thermal link (discharging)', 'Location', 'best');
xline(T_link, ':', 'HandleVisibility', 'off');
subplot(2, 2, 3);
plot(sweepT.Tcell_C, sweepT.P_in_MW, 'o-', sweepT.Tcell_C, sweepT.P_out_MW, 's-', 'LineWidth', 1.5); grid on;
xlabel('T_{cell} [°C]'); ylabel('Power [MW]'); title('Charge input / discharge net output');
legend('P_{in}', 'P_{out}', 'Location', 'best');
xline(T_link, ':', 'HandleVisibility', 'off');
subplot(2, 2, 4);
plot(sweepT.Tcell_C, sweepT.eta_ch_pct, 'o-', sweepT.Tcell_C, sweepT.eta_dis_pct, 's-', ...
     sweepT.Tcell_C, sweepT.eta_RT_pct, '^-', 'LineWidth', 1.5); grid on;
xlabel('T_{cell} [°C]'); ylabel('Efficiency [%]'); title('Efficiency');
legend('\eta_{ch}', '\eta_{dis}', '\eta_{RT}', 'Location', 'best');
xline(T_link, ':', 'link 경계 820 °C', 'HandleVisibility', 'off', 'LabelOrientation', 'horizontal', ...
      'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
saveas(gcf, fullfile(outdir, 'fig_sweep_Tcell.png'));

% (f) 손실 내역 (기준 조건): 충전 입력 전기 대비 비율
figure('Name', '(f) Loss breakdown', 'Color', 'w', 'Position', [140 140 900 500]);
barh(B.loss.Share_of_Ein_pct); grid on;
set(gca, 'YTick', 1:height(B.loss), 'YTickLabel', B.loss.Item + " [" + B.loss.Mode + "]", ...
         'YDir', 'reverse');
xlabel('Loss / charge input electricity [%]');
title(sprintf('Loss breakdown at base case (\\eta_{RT} = %.1f %%)', 100*B.eta_RT));
saveas(gcf, fullfile(outdir, 'fig_loss_breakdown.png'));

% (f) 민감도: 기준 대비 왕복 효율 변화 [%p]
figure('Name', '(f) Sensitivity', 'Color', 'w', 'Position', [160 160 900 600]);
barh(sens.d_eta_RT_pt); grid on;
set(gca, 'YTick', 1:height(sens), 'YTickLabel', sens.Parameter + " = " + string(sens.Value), ...
         'YDir', 'reverse', 'TickLabelInterpreter', 'none');
xlabel('\Delta\eta_{RT} from base case [%-point]');
title(sprintf('One-at-a-time sensitivity (base \\eta_{RT} = %.1f %%)', 100*B.eta_RT));
saveas(gcf, fullfile(outdir, 'fig_sensitivity.png'));

fprintf('\n완료: 결과 파일은 "%s" 폴더에 저장되었습니다.\n', outdir);

%% 로컬 함수 ----------------------------------------------------------------
function row = summary_row(C)
% 한 조건의 핵심 결과를 한 행짜리 표로 만든다 (스윕 요약표용).
%   과제 (d) 가 묻는 항목: Boudouard 평형, 순환량, 셀 전압, 압축 전력, 효율
    ch = C.ch;  dis = C.dis;
    s.P_bar        = C.cfg.P_bar;                % 압력 [bar]
    s.Tcell_C      = C.cfg.Tcell_C;              % 셀 온도 [degC]
    s.K_ch         = ch.eq.K_B;                  % 충전 반응기 평형상수
    s.yCO_ch       = ch.eq.yCO;                  % Stream 7 CO 몰분율
    s.n_cell_ch    = ch.eq.n_cell_in;            % Stream 4 유량 [kmol/s]
    s.Erev_ch      = ch.cell.E_rev;              % SOEC 가역전압 [V]
    s.V_ch         = ch.cell.V;                  % SOEC 운전전압 [V]
    s.Wcell_ch_MW  = ch.elec.W_cell*1e-6;        % SOEC 전력 [MW]
    s.Qel_ch_MW    = ch.Qel_tot*1e-6;            % 충전 전기 가열 [MW]
    s.Qlink_ch_MW  = ch.link.Q*1e-6;             % 충전 thermal link [MW]
    s.P_in_MW      = ch.P_in*1e-6;               % 충전 입력 전력 [MW]
    s.K_dis        = dis.eq.K_B;                 % 방전 반응기 평형상수
    s.yCO_dis      = dis.eq.yCO;                 % Stream 18 CO 몰분율
    s.n_cell_dis   = dis.eq.n_cell_in;           % Stream 19 유량 [kmol/s]
    s.Erev_dis     = dis.cell.E_rev;             % SOFC 가역전압 [V]
    s.V_dis        = dis.cell.V;                 % SOFC 운전전압 [V]
    s.Wcell_dis_MW = dis.elec.W_cell*1e-6;       % SOFC 전력 [MW]
    s.Wcomp_MW     = dis.elec.W_comp*1e-6;       % 공기 압축 전력 [MW]
    s.Wsep_MW      = dis.elec.W_sep*1e-6;        % CO2 분리기 전력 [MW]
    s.Qel_dis_MW   = dis.Qel_tot*1e-6;           % 방전 전기 가열 [MW]
    s.Qlink_dis_MW = dis.link.Q*1e-6;            % 방전 thermal link [MW]
    s.P_out_MW     = dis.P_out*1e-6;             % 방전 순출력 [MW]
    s.eta_ch_pct   = 100*C.eta_ch;               % 충전 효율 [%]
    s.eta_dis_pct  = 100*C.eta_dis;              % 방전 효율 [%]
    s.eta_RT_pct   = 100*C.eta_RT;               % 왕복 효율 [%]
    % 수지 잔차 (모든 조건에서 닫히는지 확인)
    bal = [ch.balance; dis.balance];
    s.max_res_atom = max(abs([bal.res_C; bal.res_O; bal.res_N]));   % [kmol/s]
    s.max_res_E_W  = max(abs(bal.res_E_W));                         % [W]
    row = struct2table(s);
end

function save_case(C, outdir, tag)
% 한 조건의 (a)~(c) 표를 CSV 로 저장한다 (과제 (d), (e): "Repeat parts (a)-(c)").
    writetable([C.ch.streams; C.dis.streams], fullfile(outdir, ['streams_' tag '.csv']));
    writetable([C.ch.balance; C.dis.balance], fullfile(outdir, ['balance_' tag '.csv']));
    writetable([C.ch.heat; C.dis.heat],       fullfile(outdir, ['heat_' tag '.csv']));
    writetable(C.loss,                        fullfile(outdir, ['loss_' tag '.csv']));
    % 열교환기 HEX 1, 3, 4: 전달열·최대 전달열 [W], 최소 온도차 [K], 입출구 온도 [K]
    hexTab = struct2table([C.ch.hex; C.dis.hex]);
    hexTab.name = string(hexTab.name);           % 두 모드의 이름 형식(char/string) 통일
    writetable(hexTab, fullfile(outdir, ['hex_' tag '.csv']));
end
