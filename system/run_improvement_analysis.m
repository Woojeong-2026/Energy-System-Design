function IMP = run_improvement_analysis(B, outdir)
% RUN_IMPROVEMENT_ANALYSIS  과제 (f) 효율 개선안 계산 (main.m [5] 에서 호출)
%
%   IMP = run_improvement_analysis(B, outdir)
%     B      : 기준 조건 결과 run_roundtrip(noon_config())
%     outdir : 결과 저장 폴더 (CSV, 그림)
%
% 기준: Term_Project_2026_Noon_Energy_revV4.pdf
%
% A. 과제 가정 안의 개선안 (충전·방전이 같은 압력 P, CO2 를 같은 압력 P 로 저장)
%    한 단계씩 누적 적용한다. 모든 값은 noon_config 의 설정만 바꿔 계산한다.
%    (①+② 단계와 ①+②+③ 단계를 거쳐 ④, ⑤ 를 더한다)
%    ④ 는 기준 조건 하나만 바꾸면 1 bar 가 가장 좋지만, ①②③⑤ 와 함께 쓰면 충전 석출이 불리해져
%    최적 압력이 1~2 bar 사이로 올라간다 (D 의 동일 압력 스캔). 그래서 마지막 단계는 P = 2 bar 로 둔다.
%      ①  열교환기 유용도 eff_hex  0.85 -> 0.95
%      ②  공기 과잉률 lambda_O2    3    -> 2
%      ③  충전 반응기 TB,ch        650  -> 870 degC  (= Tcell + 20 K: 반응기 발열 -> SOEC 흡열 thermal link 작동)
%      ④  시스템 압력 P            5    -> 1 bar     (방전 공기 압축 일 제거, 방전 평형이 CO 쪽으로)
%      ⑤  방전 반응기 TB,dis       800  -> 830 degC  (= Tcell - 20 K: CO 수율 증가, SOFC -> 가스화기 link 유지)
%
% B. 경계값 점검
%    ③ 과 ⑤ 는 thermal link 최소 온도차 dT_link = 20 K 에 딱 걸친 값이다.
%    1 K 만 벗어나도 link 가 끊기므로, 경계 바로 옆 값을 함께 계산해 "경계에서의 이론적 최대"임을 보인다.
%    같은 이유로 셀 온도 820 / 819 degC (방전 link 경계 = TB,dis + 20 K) 도 계산한다.
%
% C. cf. 과제 가정 밖의 설계 제안: 충전·방전 압력 분리
%    revV4 는 "CO2 is stored at 25 degC and the same pressure P" 로 두 모드가 같은 압력을 쓴다.
%    여기서는 이 가정을 의도적으로 바꿔 충전 압력 P_ch, 방전 압력 P_dis 를 따로 정한다.
%    방전에서 P_dis 로 나온 CO2 를 충전 압력 P_ch 까지 다시 올리는 일(가역 등온, 최소값)을 뺀다.
%      w_rc = Ru T0 ln(P_ch / P_dis)   [J/kmol-CO2]   (P_ch > P_dis 일 때만, 반대 경우 팽창 회수는 넣지 않음)
%      eta_RT = (e_out - w_rc) / e_in,  e = 탄소 1 kmol 당 전기 에너지
%    한계: 실제 압축기 효율, 모드 전환 손실, 두 압력 모두에 맞춘 장치 설계는 고려하지 않았다.
%
% D. 동일 압력 스캔 (과제 가정 안): ①②③⑤ 설정에서 P = 1, 1.5, 2, 2.5, 3, 5, 10 bar
%
% 블로어 일은 과제 가정대로 무시한다. 단 ③, ④ 에서는 충전 재순환량이 크게 늘어나므로
% (n_recycle_ch 열) 발표에서 이 가정의 영향을 함께 언급한다.

    MW = 1e-6;
    imp123 = {'eff_hex', 0.95, 'lambda_O2', 2, 'TBch_C', 870};   % 기존 개선안 ①+②+③

    %% A. 과제 가정 안: 누적 적용 ------------------------------------------
    steps = { ...
        "기준",                    "revV4 기준 조건",                       {}; ...
        "①+②",                    "eff_hex 0.95, lambda_O2 2",             imp123(1:4); ...
        "①+②+③",                 "+ TB,ch 870 degC",                      imp123; ...
        "①+②+③+④",               "+ P = 1 bar",                           [imp123, {'P_bar', 1}]; ...
        "①+②+③+④+⑤",             "+ P = 1 bar, TB,dis 830 degC",          [imp123, {'P_bar', 1, 'TBdis_C', 830}]; ...
        "①~⑤ (P 2 bar)",          "④ 를 2 bar 로 (동일 압력 스캔 참고)",     [imp123, {'P_bar', 2, 'TBdis_C', 830}]};
    sel_name = "①~⑤ (P 2 bar)";                                 % 제안 운전점 (표·CSV 저장)
    stepTab = table();
    for k = 1:size(steps, 1)
        C = run_roundtrip(noon_config(steps{k, 3}{:}));
        stepTab = [stepTab; case_row(steps{k, 1}, steps{k, 2}, C.ch, C.dis, 0)];   %#ok<AGROW>
        if steps{k, 1} == sel_name, sel_case = C; end
    end
    fprintf('--- (f) 개선안 누적 적용 (과제 가정 안) ---\n');
    disp(stepTab(:, {'Case', 'Change', 'P_in_MW', 'P_out_MW', 'eta_ch_pct', 'eta_dis_pct', 'eta_RT_pct', ...
                     'V_dis', 'n_recycle_ch', 'n_recycle_dis'}));
    writetable(stepTab, fullfile(outdir, 'improvement_steps.csv'));
    save_tables(sel_case, outdir, 'improved_selected_P2bar');   % 제안 운전점의 (a)~(c) 표

    %% B. 경계값 점검 (기준 조건에서 한 항목만 변경) ------------------------
    bnd = { ...
        "TB,ch 869 degC", {'TBch_C', 869}; ...
        "TB,ch 870 degC", {'TBch_C', 870}; ...
        "TB,ch 880 degC", {'TBch_C', 880}; ...
        "TB,dis 830 degC", {'TBdis_C', 830}; ...
        "TB,dis 831 degC", {'TBdis_C', 831}; ...
        "Tcell 820 degC", {'Tcell_C', 820}; ...
        "Tcell 819 degC", {'Tcell_C', 819}};
    bndTab = table();
    for k = 1:size(bnd, 1)
        C = run_roundtrip(noon_config(bnd{k, 2}{:}));
        bndTab = [bndTab; case_row(bnd{k, 1}, "기준 + 한 항목", C.ch, C.dis, 0)];   %#ok<AGROW>
    end
    fprintf('--- (f) thermal link 경계값 점검 (dT_link = %g K, 기준 eta_RT = %.2f %%) ---\n', ...
            B.cfg.dT_link, 100*B.eta_RT);
    disp(bndTab(:, {'Case', 'Qlink_ch_MW', 'Qlink_dis_MW', 'n_recycle_ch', 'eta_RT_pct'}));
    writetable(bndTab, fullfile(outdir, 'improvement_boundary.csv'));

    %% D. 동일 압력 스캔 (과제 가정 안, ①②③⑤ 설정) -----------------------
    imp1235 = [imp123, {'TBdis_C', 830}];        % ①+②+③+⑤ (④ 압력은 스캔 변수)
    P_scan  = [1 1.5 2 2.5 3 5 10];
    scanTab = table();
    for k = 1:numel(P_scan)
        C = run_roundtrip(noon_config(imp1235{:}, 'P_bar', P_scan(k)));
        scanTab = [scanTab; case_row(sprintf("①②③⑤, P %g bar", P_scan(k)), "동일 압력", C.ch, C.dis, 0)];   %#ok<AGROW>
    end
    [~, iMax] = max(scanTab.eta_RT_pct);
    fprintf('--- (f) 동일 압력 스캔 (①②③⑤ 설정, 과제 가정 안) ---\n');
    disp(scanTab(:, {'Case', 'P_in_MW', 'P_out_MW', 'eta_ch_pct', 'eta_dis_pct', 'eta_RT_pct', 'n_recycle_ch'}));
    fprintf('  스캔 중 최대: P = %g bar, eta_RT = %.2f %%  (2 bar: %.2f %%, 1 bar: %.2f %%)\n', ...
            P_scan(iMax), scanTab.eta_RT_pct(iMax), scanTab.eta_RT_pct(P_scan == 2), scanTab.eta_RT_pct(P_scan == 1));
    writetable(scanTab, fullfile(outdir, 'improvement_same_pressure_scan.csv'));

    %% C. cf. 과제 가정 밖: 충전·방전 압력 분리 ----------------------------
    P_list = [1 2 5 10];
    gridImp  = split_grid(imp1235, P_list);      % ①~⑤ 설정
    gridBase = split_grid({}, P_list);           % 기준 설정
    [eta_cf, ch_cf, dis_cf, w_cf] = split_case(imp1235, 10, 1);   % 최고 조합
    cfRow = case_row("cf. ①~⑤, P_ch 10 / P_dis 1 bar", "과제 가정 밖 (압력 분리)", ch_cf, dis_cf, w_cf);

    fprintf('--- cf. 충전·방전 압력 분리 (과제 가정 밖: revV4 는 같은 압력 P 로 CO2 저장) ---\n');
    fprintf('  eta_RT [%%], ①~⑤ 설정 (행: P_ch, 열: P_dis, CO2 재압축 일 반영, 대각선 = 과제 가정)\n');
    disp(grid_table(gridImp, P_list));
    fprintf('  기준 설정에서는 최대 %.2f %% (둘 다 1 bar: %.2f %%) 로 이득이 거의 없다.\n', ...
            100*max(gridBase(:)), 100*gridBase(1, 1));
    fprintf('  cf. ①~⑤ + P_ch 10 / P_dis 1 bar: eta_RT = %.2f %%  (재압축 %.2f MW 포함)\n', ...
            100*eta_cf, w_cf*MW);
    writetable(grid_table(gridImp, P_list),  fullfile(outdir, 'cf_pressure_split_imp12345.csv'), 'WriteRowNames', true);
    writetable(grid_table(gridBase, P_list), fullfile(outdir, 'cf_pressure_split_base.csv'),     'WriteRowNames', true);
    writetable(cfRow, fullfile(outdir, 'cf_pressure_split_best.csv'));
    [dmax, idmax] = max(diag(gridImp));          % 대각선 = 충전·방전 같은 압력 (과제 가정 안)
    fprintf('  대각선(같은 압력) 중 최대: P = %g bar, eta_RT = %.2f %%\n', P_list(idmax), 100*dmax);

    %% 그림 ----------------------------------------------------------------
    % 누적 막대: 과제 가정 안 개선안 + cf (다른 색)
    figure('Name', '(f) Improvement steps', 'Color', 'w', 'Position', [180 180 900 480]);
    vals = [stepTab.eta_RT_pct; cfRow.eta_RT_pct];
    hb = bar(vals, 'FaceColor', 'flat');  grid on;
    hb.CData = repmat([0.23 0.44 0.85], numel(vals), 1);
    hb.CData(end, :) = [0.65 0.65 0.65];                         % cf 는 회색
    text(1:numel(vals), vals, compose('%.2f', vals), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom');
    set(gca, 'XTick', 1:numel(vals), 'XTickLabel', [stepTab.Case; "cf. 압력 분리"], ...
             'TickLabelInterpreter', 'none');
    ylabel('\eta_{RT} [%]');
    title('Round-trip efficiency improvement (grey: outside revV4 assumption)');
    saveas(gcf, fullfile(outdir, 'fig_improvement_steps.png'));

    % 압력 분리 히트맵
    figure('Name', 'cf. Pressure split', 'Color', 'w', 'Position', [200 200 560 460]);
    h = heatmap(string(P_list), string(P_list), round(100*gridImp, 2));
    h.XLabel = 'P_{dis} [bar]';  h.YLabel = 'P_{ch} [bar]';
    h.Title  = {'cf. \eta_{RT} [%] with (1)~(5), CO_2 recompression included', ...
                'diagonal = same pressure (revV4 assumption)'};
    saveas(gcf, fullfile(outdir, 'fig_cf_pressure_split.png'));

    %% 반환 ----------------------------------------------------------------
    IMP.steps     = stepTab;
    IMP.same_P    = scanTab;
    IMP.boundary  = bndTab;
    IMP.cf_grid   = gridImp;        % eta_RT [-], 행 P_ch, 열 P_dis
    IMP.cf_base   = gridBase;
    IMP.cf_best   = cfRow;
    IMP.P_list    = P_list;
end

%% 로컬 함수 ----------------------------------------------------------------
function G = split_grid(args, P_list)
% 충전 압력(행) x 방전 압력(열) 왕복 효율 표 [-]
    n = numel(P_list);
    G = zeros(n);
    dis = cell(1, n);                            % 방전 결과는 압력마다 한 번만 계산
    for j = 1:n
        dis{j} = run_discharging_analysis(noon_config(args{:}, 'P_bar', P_list(j)));
        check_mode_result(dis{j}, 'discharging');
    end
    for i = 1:n
        ch = run_charging_analysis(noon_config(args{:}, 'P_bar', P_list(i)));
        check_mode_result(ch, 'charging');
        for j = 1:n
            G(i, j) = split_eta(ch, dis{j});
        end
    end
end

function [eta, ch, dis, W_rc] = split_case(args, P_ch, P_dis)
    ch  = run_charging_analysis(noon_config(args{:}, 'P_bar', P_ch));
    dis = run_discharging_analysis(noon_config(args{:}, 'P_bar', P_dis));
    check_mode_result(ch, 'charging');
    check_mode_result(dis, 'discharging');
    [eta, W_rc] = split_eta(ch, dis);
end

function [eta, W_rc] = split_eta(ch, dis)
% 압력 분리 시 왕복 효율 (탄소 1 kmol 기준, 같은 탄소 재고)
%   w_rc = Ru T0 ln(P_ch/P_dis) : 방전 CO2(P_dis)를 충전 압력(P_ch)까지 가역 등온 압축 [J/kmol]
    cfg = ch.cfg;
    T0  = cfg.T0_C + 273.15;
    w_rc = 0;
    if ch.cfg.P_bar > dis.cfg.P_bar
        w_rc = cfg.Ru*T0*log(ch.cfg.P_bar/dis.cfg.P_bar);
    end
    e_in  = ch.P_in/ch.nC;                       % [J/kmol-C]
    e_out = dis.P_out/dis.nC - w_rc;             % 재압축 일을 방전 순출력에서 뺀다
    eta   = e_out/e_in;
    W_rc  = w_rc*dis.nC;                         % 방전 탄소 속도 기준 재압축 전력 [W]
end

function T = grid_table(G, P_list)
    T = array2table(round(100*G, 2), 'VariableNames', compose('Pdis_%gbar', P_list), ...
                    'RowNames', compose('Pch_%gbar', P_list));
end

function row = case_row(name, change, ch, dis, W_rc)
% 개선안 한 줄 요약 (W_rc: 압력 분리 시 재압축 전력 [W], 그 외 0)
    s.Case          = string(name);
    s.Change        = string(change);
    s.P_ch_bar      = ch.cfg.P_bar;
    s.P_dis_bar     = dis.cfg.P_bar;
    s.P_in_MW       = ch.P_in*1e-6;
    s.P_out_MW      = (dis.P_out - W_rc)*1e-6;   % 순출력 (압력 분리 시 CO2 재압축 전력 차감 후)
    s.P_out_dis_MW  = dis.P_out*1e-6;            % 방전 모드 자체 순출력 (재압축 차감 전)
    s.W_recomp_MW   = W_rc*1e-6;                 % CO2 재압축 전력 (같은 압력이면 0)
    s.Qel_ch_MW     = ch.Qel_tot*1e-6;
    s.Qel_dis_MW    = dis.Qel_tot*1e-6;
    s.Qlink_ch_MW   = ch.link.Q*1e-6;
    s.Qlink_dis_MW  = dis.link.Q*1e-6;
    s.V_ch          = ch.cell.V;
    s.V_dis         = dis.cell.V;
    s.n_recycle_ch  = ch.eq.n_recycle;           % Stream 9 [kmol/s]
    s.n_recycle_dis = dis.eq.n_recycle;          % Stream 15 [kmol/s]
    e_in  = ch.P_in/ch.nC;
    e_out = (dis.P_out - W_rc)/dis.nC;
    s.eta_ch_pct    = 100*ch.cfg.LHV_C/e_in;
    s.eta_dis_pct   = 100*e_out/dis.cfg.LHV_C;
    s.eta_RT_pct    = 100*e_out/e_in;
    row = struct2table(s);
end

function save_tables(C, outdir, tag)
    writetable([C.ch.streams; C.dis.streams], fullfile(outdir, ['streams_' tag '.csv']));
    writetable([C.ch.balance; C.dis.balance], fullfile(outdir, ['balance_' tag '.csv']));
    writetable([C.ch.heat; C.dis.heat],       fullfile(outdir, ['heat_' tag '.csv']));
end
