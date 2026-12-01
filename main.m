%% main.m
%  Energy System Design (38609) 2026 Fall - Term Project
%  Carbon Oxygen Energy Storage Inspired by Noon Energy
%
%  팀원 (이름 / 학번)
%    팀원 1 (충전 모드, Stream 1~13)   : 조수빈 / 2495028
%    팀원 2 (방전 모드, Stream 14~29)  : 김유정 / 2372010
%    팀원 3 (물성·통합·분석)           : 정우정 / 2470040
%
%  기준 문서: Term_Project_2026_Noon_Energy_revV4.pdf
%  이 스크립트 하나로 보고서의 모든 결과를 재현한다 (과제: "single main MATLAB script").
%    [1] 기준 조건 (P = 5 bar, Tcell = 850 degC): (a) 스트림 / 수지 잔차, (b) 전력 / 열부하, (c) 효율
%    [2] (d) 압력 스윕     P = 1, 2, 5, 10 bar
%    [3] (e) 셀 온도 스윕  Tcell = 750, 800, 850, 900 degC
%    [4] (f) 손실 위치 -> 원인 -> 개선 (P, Tcell 은 (d), (e) 에서 다뤘으므로 여기서는 바꾸지 않는다)
%    [5] 그림
%    [6] 부록: 검산 / 확장 개념 (질의응답 대비, verification/ 와 extended/ 폴더)
%  결과 CSV / PNG 는 results/ 폴더에 저장된다.
%  필요: MATLAB R2026a, Cantera 3.0.0 MATLAB toolbox (경로 등록)
%
%  폴더 구성
%    noon_config.m              : 과제 지정 조건 (모든 입력값)                 (팀원 3)
%    run_charging_analysis.m    : 충전 모드 Stream 1~13                       (팀원 1)
%    run_discharging_analysis.m : 방전 모드 Stream 14~29                      (팀원 2)
%    system/run_roundtrip.m     : 충전 + 방전, 운전 시간 맞추기, 효율, 손실 내역 (팀원 3)
%    verification/              : 검산 (연결 규칙 검사, 물성 확인, 손계산 확인)
%    extended/                  : 과제 가정 밖 확장 개념 (엑서지, 추가 열회수) - 발표 본문과 구분
%
%  물성: 각 모드 파일이 Cantera 를 직접 set/get 한다 (수업 방식).
%    기체 Solution('gri30.yaml'),  흑연 Solution('graphite.yaml') (과제 지정)
%    set(gas,'T',T,'P',P,'X',X); h = enthalpy_mole(gas);   set(gas,'H',h_mass,'P',P); T = temperature(gas);
%  솔버: 재순환 루프는 질량수지 + 평형식이 2차방정식으로 정리되어 해석해로 푼다 (fzero / syms 불필요).
%  부호: 수지 부호 Q > 0, W > 0 은 장치로 들어가는 열 / 전력.  Q + W = sum(H_out) - sum(H_in)
%        성능표 부호: P_in, P_out, 셀 전력, 분리기·압축 전력, 전기 가열은 양수 크기
%  단위: 계산은 SI (kmol/s, K, Pa, W). 표에서만 MW, degC, bar.

clear; clc; close all;

here = fileparts(mfilename('fullpath'));                 % 이 스크립트가 있는 폴더
if isempty(here), here = pwd; end                        % 섹션 단위로 실행할 때
addpath(here, fullfile(here, 'system'), fullfile(here, 'verification'), fullfile(here, 'extended'));
outdir = fullfile(here, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

cfg = noon_config();                                     % 과제 기준 조건
MW  = 1e-6;                                              % W -> MW

%% [1] 기준 조건 ------------------------------------------------------------
fprintf('\n================ [1] 기준 조건: P = %g bar, Tcell = %g degC ================\n', ...
        cfg.P_bar, cfg.Tcell_C);
B   = run_roundtrip(cfg);                                % 충전 + 방전 + 효율
ch  = B.ch;                                              % 충전 결과 (Stream 1~13)
dis = B.dis;                                             % 방전 결과 (Stream 14~29)

% ---- (a) 스트림 표: 몰유량, 질량유량, 조성, 온도, 압력 ----
streams = [ch.streams; dis.streams];
fprintf('\n--- (a) Stream 1~29 ---\n');  disp(streams);
writetable(streams, fullfile(outdir, 'base_streams.csv'));

% ---- (a) 원소수지 / 에너지수지 잔차 (장치별 + 전체 시스템) ----
balance = [ch.balance; dis.balance];
fprintf('--- (a) 원소수지 [kmol/s] / 에너지수지 [W] 잔차 ---\n');  disp(balance);
writetable(balance, fullfile(outdir, 'base_balance.csv'));
fprintf('  최대 원소 잔차   = %.2e kmol/s\n', max(abs([balance.res_C; balance.res_O; balance.res_N])));
fprintf('  최대 에너지 잔차 = %.2e W  (충전 입력 전력 대비 %.1e)\n', ...
        max(abs(balance.res_E_W)), max(abs(balance.res_E_W))/ch.P_in);

% ---- 화학평형 / 재순환 ----
fprintf('\n--- Boudouard 평형 (K_B = (p_CO2/p°)/(p_CO/p°)^2) 과 순환량 ---\n');
fprintf('  충전 %g degC: K_B = %.4f, y_CO(7)  = %.4f, 셀 입구 n4  = %.4f kmol/s, lnK 잔차 %.1e\n', ...
        ch.eq.T_C, ch.eq.K_B, ch.eq.yCO, ch.eq.n_cell_in, ch.eq.res_lnK);
fprintf('  방전 %g degC: K_B = %.4f, y_CO(18) = %.4f, 셀 입구 n19 = %.4f kmol/s, lnK 잔차 %.1e\n', ...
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
fprintf('\n--- (b) 충전 모드 열부하 [MW] ---\n');  disp(ch.heat);
fprintf('--- (b) 방전 모드 열부하 [MW] ---\n');    disp(dis.heat);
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
end

% ---- (b) 전력 내역 ----
fprintf('\n--- (b) 충전 입력 전력 [MW] ---\n');
fprintf('  셀 전력 W_cell         : %9.3f\n', ch.elec.W_cell*MW);
fprintf('  전기 가열 합계         : %9.3f\n', ch.elec.Qel_tot*MW);
fprintf('  P_in                   : %9.3f\n', ch.P_in*MW);
fprintf('--- (b) 방전 순출력 [MW] ---\n');
fprintf('  셀 전력 W_cell         : %9.3f\n',  dis.elec.W_cell*MW);
fprintf('  CO2 분리기 W_sep       : %9.3f\n', -dis.elec.W_sep*MW);
fprintf('  공기 압축 W_comp       : %9.3f\n', -dis.elec.W_comp*MW);
fprintf('  전기 가열 합계         : %9.3f\n', -dis.elec.Qel_tot*MW);
fprintf('  P_out                  : %9.3f\n',  dis.P_out*MW);
fprintf('  방출열 합계: 충전 %.3f MW, 방전 %.3f MW, 배기(29) 현열 %.3f MW\n', ...
        ch.Qrej_tot*MW, dis.Qrej_tot*MW, dis.Q_exhaust*MW);

% ---- (c) 효율 ----
%   같은 탄소 재고 N_C = nC_ch t_ch = nC_dis t_dis 로 맞춘다
%   eta_ch = nC_ch LHV_C / P_in,  eta_dis = P_out / (nC_dis LHV_C),  eta_RT = E_out/E_in = eta_ch eta_dis
fprintf('\n--- (c) 효율 (LHV_C = %.1f kJ/mol) ---\n', cfg.LHV_C*1e-6);
fprintf('  운전 시간 비 t_dis/t_ch = %.4f  (N_C,stored = N_C,consumed)\n', B.t_ratio);
fprintf('  eta_ch  = %.4f (%.2f %%)\n', B.eta_ch,  100*B.eta_ch);
fprintf('  eta_dis = %.4f (%.2f %%)\n', B.eta_dis, 100*B.eta_dis);
fprintf('  eta_RT  = %.4f (%.2f %%)   [E_out/E_in 직접 계산: %.4f]\n', B.eta_RT, 100*B.eta_RT, B.eta_RT_energy);

% ---- (c) 맞추지 않은 전력의 비가 왕복 효율이 아닌 이유 (수치 예) ----
%   방전 탄소 소비 속도만 2 kmol/s 로 바꾸면 P_out 이 2배 -> P_out/P_in 도 2배.
%   그러나 같은 탄소 재고는 절반 시간에 소진되므로(t_dis = t_ch/2) E_out/E_in 은 그대로다.
B2 = run_roundtrip(noon_config('nC_dis', 2.0));
fprintf('  [예] 방전 속도 2 kmol/s: P_out/P_in = %.4f (전력 비),  t_dis/t_ch = %.2f,  E_out/E_in = %.4f (왕복 효율)\n', ...
        B2.dis.P_out/B2.ch.P_in, B2.t_ratio, B2.eta_RT_energy);

%% [2] (d) 압력 스윕 --------------------------------------------------------
P_list = [1 2 5 10];                                     % [bar]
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
T_list = [750 800 850 900];                              % [degC]
sweepT = table();
for k = 1:numel(T_list)
    C = run_roundtrip(noon_config('Tcell_C', T_list(k)));
    sweepT = [sweepT; summary_row(C)];                                   %#ok<AGROW>
    save_case(C, outdir, sprintf('Tcell%gC', T_list(k)));
end
fprintf('\n================ [3] (e) 셀 온도 스윕 (P = %g bar) ================\n', cfg.P_bar);
disp(sweepT);
writetable(sweepT, fullfile(outdir, 'sweep_Tcell.csv'));
% 셀 온도 < 방전 반응기 온도(800) + 20 K 이면 thermal link 가 끊겨 가스화 열을 전부 전기로 공급한다.

%% [4] (f) 손실 위치 -> 원인 -> 개선 ------------------------------------------
%  전기 -> 전기 저장이므로 사이클 한 바퀴의 에너지수지는
%      e_in - e_out = (충전 + 방전 방출열) + 배기(29) 현열       [탄소 1 kmol 기준]
%  즉 "손실" = 시스템 밖으로 버려지는 열이다. 어느 장치에서 얼마나 버리는지 보고,
%  큰 손실부터 원인을 찾아 그 원인을 줄이는 설계 변수를 바꾼다.
%  P 와 Tcell 은 (d), (e) 에서 다뤘으므로 (f) 에서는 바꾸지 않는다 (P = 5 bar, Tcell = 850 degC 고정).
fprintf('\n================ [4] (f) 손실 위치 -> 원인 -> 개선 ================\n');

% ---- 4-1. 손실 위치 (기준 조건) ----
fprintf('--- 4-1. 기준 조건 손실 내역 (e_in = %.1f, e_out = %.1f MJ/kmol-C) ---\n', B.e_in*MW, B.e_out*MW);
disp(B.loss);
fprintf('  사이클 에너지 닫힘 잔차 = %.2e J/kmol-C\n', B.closure);
writetable(B.loss, fullfile(outdir, 'f_loss_base.csv'));

% ---- 4-2. 손실 항목별 원인과 개선 수단 (한 번에 하나만 변경, 나머지는 기준) ----
%  {설정 이름, 값, 겨냥한 손실 항목(B.loss.Item 이름), 원인 설명}
lev = { ...
 'TBch_C',    870,  ["Carbon reactor"], ...
     "충전 반응기 발열(650 degC)이 셀(850 degC)보다 차가워 link 불가 -> 870 degC (= Tcell + 20 K) 로 올려 SOEC 흡열에 공급";
 'TBch_C',    869,  ["Carbon reactor"], ...
     "(경계 확인) 869 degC 는 온도차 19 K 라 link 불가 -> 손실은 그대로, 석출만 불리";
 'lambda_O2', 2,    ["Air compressor"; "Exhaust (stream 29) sensible heat"], ...
     "과잉 공기(양론의 3배)를 압축·가열·배기 -> 2배로 줄임";
 'eff_hex',   0.95, ["Cooler 21-22"; "Exhaust (stream 29) sensible heat"; "Recycle cooler"], ...
     "열교환기가 남긴 열(Q_max 의 15 %)이 쿨러와 배기로 버려짐 -> 유용도 0.95";
 'TBdis_C',   830,  ["SOFC"; "Cooler 21-22"], ...
     "가스화 평형이 CO 쪽으로 -> SOFC 연료 희석 감소(전압 상승), 재순환 감소. 830 = Tcell - 20 K (link 유지)";
 'dV_loss',   0.05, ["SOFC"], ...
     "(셀 성능) 과전압 손실 I*dV 가 SOFC 방출열이 됨 -> 0.05 V. 충전은 V < V_tn 이라 이득 없음";
 'f_link',    1.00, ["SOFC"], ...
     "(확인) link 는 받는 쪽(가스화기 흡열)으로 제한되어 회수율을 올려도 효과 없음"};
nL = size(lev, 1);
Lever = strings(nL, 1);  Value = zeros(nL, 1);  Target = strings(nL, 1);
Target_before_MJ = zeros(nL, 1);  Target_after_MJ = zeros(nL, 1);
eta_ch_pct = zeros(nL, 1);  eta_dis_pct = zeros(nL, 1);  eta_RT_pct = zeros(nL, 1);  d_eta_RT_pt = zeros(nL, 1);
for i = 1:nL
    C = run_roundtrip(noon_config(lev{i, 1}, lev{i, 2}));
    Lever(i) = lev{i, 1};  Value(i) = lev{i, 2};  Target(i) = strjoin(lev{i, 3}, " + ");
    Target_before_MJ(i) = loss_of(B.loss, lev{i, 3});          % 겨냥한 손실: 바꾸기 전
    Target_after_MJ(i)  = loss_of(C.loss, lev{i, 3});          %              바꾼 후
    eta_ch_pct(i) = 100*C.eta_ch;  eta_dis_pct(i) = 100*C.eta_dis;  eta_RT_pct(i) = 100*C.eta_RT;
    d_eta_RT_pt(i) = 100*(C.eta_RT - B.eta_RT);                % 기준 대비 [%p]
end
levTab = table(Lever, Value, Target, Target_before_MJ, Target_after_MJ, ...
               eta_ch_pct, eta_dis_pct, eta_RT_pct, d_eta_RT_pt);
fprintf('--- 4-2. 손실 항목별 개선 수단 (한 번에 하나, 기준 eta_RT = %.2f %%) ---\n', 100*B.eta_RT);
disp(levTab);
for i = 1:nL, fprintf('  %-9s = %-5g : %s\n', lev{i, 1}, lev{i, 2}, lev{i, 4}); end
writetable(levTab, fullfile(outdir, 'f_levers.csv'));

% ---- 4-3. 큰 손실부터 차례로 고치기 (누적) ----
%  ① 충전 반응기 방출열 (가장 큰 손실) -> ② 공기 계통 -> ③ 열교환기 잔여 열 -> ④ SOFC 연료 희석
steps = { ...
    "기준 (revV4)",            {}; ...
    "① TB,ch 870",            {'TBch_C', 870}; ...
    "①+② lambda 2",          {'TBch_C', 870, 'lambda_O2', 2}; ...
    "①+②+③ eff_hex 0.95",   {'TBch_C', 870, 'lambda_O2', 2, 'eff_hex', 0.95}; ...
    "①~④ TB,dis 830",        {'TBch_C', 870, 'lambda_O2', 2, 'eff_hex', 0.95, 'TBdis_C', 830}};
Step = strings(0, 1);  stepTab = table();
for k = 1:size(steps, 1)
    C = run_roundtrip(noon_config(steps{k, 2}{:}));
    stepTab = [stepTab; summary_row(C)];                                 %#ok<AGROW>
    Step(k, 1) = steps{k, 1};
end
stepTab = [table(Step), stepTab(:, {'P_in_MW', 'P_out_MW', 'Qlink_ch_MW', 'Qlink_dis_MW', ...
           'n_recycle_ch', 'eta_ch_pct', 'eta_dis_pct', 'eta_RT_pct'})];
BI = C;                                                  % 마지막 단계 (①~④) 결과
fprintf('--- 4-3. 누적 개선 (P = %g bar, Tcell = %g degC 고정) ---\n', cfg.P_bar, cfg.Tcell_C);
disp(stepTab);
fprintf('  주의: ① 에서 충전 재순환량이 %.1f -> %.1f kmol/s 로 늘어난다 (과제 가정상 송풍기 일 무시).\n', ...
        stepTab.n_recycle_ch(1), stepTab.n_recycle_ch(2));
fprintf('--- 4-3. 개선 후 남은 손실 (e_in = %.1f, e_out = %.1f MJ/kmol-C) ---\n', BI.e_in*MW, BI.e_out*MW);
disp(BI.loss);
writetable(stepTab, fullfile(outdir, 'f_steps.csv'));
writetable(BI.loss, fullfile(outdir, 'f_loss_improved.csv'));
save_case(BI, outdir, 'improved');                       % 개선 조건의 (a)~(c) 표

%% [5] 그림 -----------------------------------------------------------------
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
T_link = cfg.TBdis_C + cfg.dT_link;                      % 방전 link 경계 (820 degC)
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

% (f) 손실 위치: 기준 vs 개선 (①~④), 충전 입력 전기 1 kmol-C 당 [MJ]
keyB = B.loss.Item  + " [" + B.loss.Mode  + "]";
keyI = BI.loss.Item + " [" + BI.loss.Mode + "]";
keyAll = unique([keyB; keyI], 'stable');
Lb = zeros(numel(keyAll), 1);  Li = Lb;
[~, loc] = ismember(keyB, keyAll);  Lb(loc) = B.loss.Loss_MJ_per_kmolC;
[~, loc] = ismember(keyI, keyAll);  Li(loc) = BI.loss.Loss_MJ_per_kmolC;
figure('Name', '(f) Loss breakdown', 'Color', 'w', 'Position', [140 140 950 520]);
barh([Lb Li]); grid on;
set(gca, 'YTick', 1:numel(keyAll), 'YTickLabel', keyAll, 'YDir', 'reverse', 'TickLabelInterpreter', 'none');
xlabel('Rejected heat [MJ/kmol-C]');
legend(sprintf('base (\\eta_{RT} = %.1f %%)', 100*B.eta_RT), ...
       sprintf('improved ①~④ (\\eta_{RT} = %.1f %%)', 100*BI.eta_RT), 'Location', 'southeast');
title('Where the energy is lost (P = 5 bar, T_{cell} = 850 °C)');
saveas(gcf, fullfile(outdir, 'fig_f_loss_breakdown.png'));

% (f) 개선 수단별 효과 (한 번에 하나) + 누적
figure('Name', '(f) Levers and steps', 'Color', 'w', 'Position', [160 160 1100 450]);
subplot(1, 2, 1);
barh(levTab.d_eta_RT_pt); grid on;
set(gca, 'YTick', 1:nL, 'YTickLabel', levTab.Lever + " = " + string(levTab.Value), ...
         'YDir', 'reverse', 'TickLabelInterpreter', 'none');
xlabel('\Delta\eta_{RT} from base [%-point]');  title('One lever at a time');
subplot(1, 2, 2);
bar(stepTab.eta_RT_pct); grid on;
text(1:height(stepTab), stepTab.eta_RT_pct, compose('%.1f', stepTab.eta_RT_pct), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(gca, 'XTick', 1:height(stepTab), 'XTickLabel', stepTab.Step, 'TickLabelInterpreter', 'none');
ylabel('\eta_{RT} [%]');  title('Fix the largest loss first (cumulative)');
saveas(gcf, fullfile(outdir, 'fig_f_levers_steps.png'));

%% [6] 부록: 검산 / 확장 개념 (질의응답 대비) ---------------------------------
%  verification/ : 결과가 맞는지 다른 방법으로 확인 (발표 본문 결과는 바뀌지 않음)
%  extended/     : 과제 가정 밖의 확장 개념. 발표에서는 "cf." 로 본문과 구분한다.
RUN_APPENDIX = true;
if RUN_APPENDIX
    fprintf('\n================ [6] 부록: 검산 ================\n');
    verify_properties(cfg);                  % Cantera 물성: g = h - Ts, NIST 생성엔탈피, K_B 와 E° 를 dH, dS 로
    verify_hand_calcs(B);                    % 손계산: 루프 해, 패러데이, 압축/분리 일, 에너지 닫힘
    verify_voltage_composition(B);           % 가역전압을 입구(revV4) 대신 출구(revV3) 조성으로 계산하면?
    fprintf('\n================ [6] 부록: 확장 개념 (cf., 과제 가정 밖) ================\n');
    ext_exergy_of_losses(B, BI);             % Lecture 8: 버리는 열의 "질" (엑서지)
    ext_heat_integration(B, BI);             % 추가 열회수 (O2 회수, 반응기 잉여열 -> H1), 송풍기 일 추정
end
fprintf('\n완료: 결과 파일은 "%s" 폴더에 저장되었습니다.\n', outdir);

%% 로컬 함수 ----------------------------------------------------------------
function row = summary_row(C)
% 한 조건의 핵심 결과를 한 행 표로 (스윕 / 개선 요약표용)
    ch = C.ch;  dis = C.dis;
    s.P_bar        = C.cfg.P_bar;                % [bar]
    s.Tcell_C      = C.cfg.Tcell_C;              % [degC]
    s.K_ch         = ch.eq.K_B;                  % 충전 반응기 평형상수
    s.yCO_ch       = ch.eq.yCO;                  % Stream 7 CO 몰분율
    s.n_cell_ch    = ch.eq.n_cell_in;            % Stream 4 [kmol/s]
    s.n_recycle_ch = ch.eq.n_recycle;            % Stream 9 [kmol/s]
    s.Erev_ch      = ch.cell.E_rev;              % SOEC 가역전압 [V]
    s.V_ch         = ch.cell.V;                  % SOEC 운전전압 [V]
    s.Wcell_ch_MW  = ch.elec.W_cell*1e-6;        % SOEC 전력 [MW]
    s.Qel_ch_MW    = ch.Qel_tot*1e-6;            % 충전 전기 가열 [MW]
    s.Qlink_ch_MW  = ch.link.Q*1e-6;             % 충전 thermal link [MW]
    s.P_in_MW      = ch.P_in*1e-6;               % 충전 입력 [MW]
    s.K_dis        = dis.eq.K_B;                 % 방전 반응기 평형상수
    s.yCO_dis      = dis.eq.yCO;                 % Stream 18 CO 몰분율
    s.n_cell_dis   = dis.eq.n_cell_in;           % Stream 19 [kmol/s]
    s.Erev_dis     = dis.cell.E_rev;             % SOFC 가역전압 [V]
    s.V_dis        = dis.cell.V;                 % SOFC 운전전압 [V]
    s.Wcell_dis_MW = dis.elec.W_cell*1e-6;       % SOFC 전력 [MW]
    s.Wcomp_MW     = dis.elec.W_comp*1e-6;       % 공기 압축 [MW]
    s.Wsep_MW      = dis.elec.W_sep*1e-6;        % CO2 분리기 [MW]
    s.Qel_dis_MW   = dis.Qel_tot*1e-6;           % 방전 전기 가열 [MW]
    s.Qlink_dis_MW = dis.link.Q*1e-6;            % 방전 thermal link [MW]
    s.P_out_MW     = dis.P_out*1e-6;             % 방전 순출력 [MW]
    s.eta_ch_pct   = 100*C.eta_ch;
    s.eta_dis_pct  = 100*C.eta_dis;
    s.eta_RT_pct   = 100*C.eta_RT;
    bal = [ch.balance; dis.balance];             % 모든 조건에서 수지가 닫히는지
    s.max_res_atom = max(abs([bal.res_C; bal.res_O; bal.res_N]));   % [kmol/s]
    s.max_res_E_W  = max(abs(bal.res_E_W));                         % [W]
    row = struct2table(s);
end

function save_case(C, outdir, tag)
% 한 조건의 (a)~(c) 표를 CSV 로 저장 (과제 (d), (e): "Repeat parts (a)-(c)")
    writetable([C.ch.streams; C.dis.streams], fullfile(outdir, ['streams_' tag '.csv']));
    writetable([C.ch.balance; C.dis.balance], fullfile(outdir, ['balance_' tag '.csv']));
    writetable([C.ch.heat; C.dis.heat],       fullfile(outdir, ['heat_' tag '.csv']));
    writetable(C.loss,                        fullfile(outdir, ['loss_' tag '.csv']));
    hexTab = struct2table([C.ch.hex; C.dis.hex]);
    writetable(hexTab, fullfile(outdir, ['hex_' tag '.csv']));
end

function L = loss_of(lossTab, items)
% 손실 내역표에서 지정한 항목들의 합 [MJ/kmol-C] (항목이 없으면 0)
    L = sum(lossTab.Loss_MJ_per_kmolC(ismember(lossTab.Item, items)));
end
