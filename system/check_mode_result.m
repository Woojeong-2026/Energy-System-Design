function check_mode_result(R, mode)
% CHECK_MODE_RESULT  모드 결과 R 이 팀 연결 규칙 [6] (통합 결과 형식)을 지키는지 확인한다.
%
%   check_mode_result(R, 'charging')      % R = run_charging_analysis(cfg)
%   check_mode_result(R, 'discharging')   % R = run_discharging_analysis(cfg)
%
% run_roundtrip.m / main.m 이 실제로 읽는 이름, 단위, 부호만 검사한다.
% 각 모드 파일의 내부 계산 방법(해석식 / fzero, 변수 이름, 장치 함수 구성)은 검사하지 않는다.
% 규칙 전문: docs/interface_rules.md
%
% 단위 착오를 잡는 방법 (각자 계산은 맞아도 연결할 때 틀리는 경우)
%   - nC 는 [kmol/s] 이므로 noon_config 의 값과 같아야 한다 (mol/s 로 넘기면 1000 배 차이)
%   - 셀 전류 I [A] = 4 F nC x 1000 : 탄소 1 mol 당 전자 4 mol (과제 본문), kmol/s -> mol/s
%   - 셀 전력 W_cell [W] = I [A] x V [V] : MW 로 넘기면 1e6 배 차이
%   - 온도는 [K] : 열교환기 저온측 입구(25 degC)가 200 보다 작으면 degC 로 넘긴 것

    who = sprintf('[%s 결과] ', mode);

    %% 1. 이름 (main.m 이 [ch.x; dis.x] 로 합치는 항목은 열 / 필드 순서까지 같아야 한다)
    switch mode
        case 'charging'
            nos = 1:13;   extra = {'P_in', 'eta_ch'};
        case 'discharging'
            nos = 14:29;  extra = {'P_out', 'eta_dis', 'Q_exhaust', 'sep'};
        otherwise
            error('check_mode_result:mode', 'mode 는 ''charging'' 또는 ''discharging'' 이어야 합니다.');
    end
    top = [{'mode', 'cfg', 'streams', 'balance', 'heat', 'units', 'link', 'hex', ...
            'eq', 'cell', 'elec', 'Qel_tot', 'Qrej_tot', 'nC'}, extra];
    need_fields(R, top, 'R', who);
    assert(strcmp(R.mode, mode), 'check_mode_result:mode', '%sR.mode 가 ''%s'' 가 아닙니다.', who, mode);

    need_fields(R.units, {'name', 'Q', 'T', 'Qlink', 'Qel', 'Qrej'}, 'R.units', who);
    need_fields(R.link,  {'Q', 'from', 'to'}, 'R.link', who);
    need_fields(R.eq,    {'T_C', 'K_B', 'yCO', 'n_cell_in', 'res_lnK'}, 'R.eq', who);
    need_fields(R.cell,  {'E0', 'E_rev', 'V', 'V_tn', 'I', 'W'}, 'R.cell', who);
    need_fields(R.elec,  {'W_cell', 'Qel_tot', 'W_sep', 'W_comp'}, 'R.elec', who);
    if strcmp(mode, 'discharging')
        need_fields(R.sep, {'xCO2_15', 'V', 'I'}, 'R.sep', who);
    end
    hexFields = {'name', 'Q', 'Qmax', 'dTmin', 'Th_in', 'Th_out', 'Tc_in', 'Tc_out'};
    assert(isequal(fieldnames(R.hex)', hexFields), 'check_mode_result:hex', ...
        '%sR.hex 필드와 순서는 {%s} 이어야 합니다.', who, strjoin(hexFields, ', '));

    same_columns(R.streams, {'No', 'Desc', 'T_C', 'P_bar', 'n_kmol_s', 'm_kg_s', ...
                             'x_CO', 'x_CO2', 'x_O2', 'x_N2', 'x_C'}, 'R.streams', who);
    same_columns(R.balance, {'Unit', 'Q_W', 'W_W', 'res_C', 'res_O', 'res_N', 'res_E_W'}, 'R.balance', who);
    same_columns(R.heat,    {'Unit', 'T_C', 'Q_MW', 'Qlink_MW', 'Qel_MW', 'Qrej_MW'}, 'R.heat', who);
    assert(isequal(sort(R.streams.No(:))', nos), 'check_mode_result:streams', ...
        '%s스트림 표의 번호가 %d~%d 가 아닙니다.', who, nos(1), nos(end));

    %% 2. 단위 (유량 kmol/s, 전력·열 W, 온도 K)
    cfg = R.cfg;
    if strcmp(mode, 'charging'), nC_cfg = cfg.nCO2_feed; else, nC_cfg = cfg.nC_dis; end
    assert(abs(R.nC - nC_cfg) <= 1e-12*max(1, nC_cfg), 'check_mode_result:unit_n', ...
        '%sR.nC = %g 가 noon_config 의 %g kmol/s 와 다릅니다 (mol/s 로 넘기지 않았는지 확인).', who, R.nC, nC_cfg);
    I_expect = 4*cfg.F*R.nC*1000;                         % 탄소 1 mol 당 전자 4 mol [A]
    assert(abs(R.cell.I - I_expect) <= 1e-6*I_expect, 'check_mode_result:unit_I', ...
        '%s셀 전류 %.4e A 가 4 F nC = %.4e A 와 다릅니다 (kmol/s -> mol/s 환산 확인).', who, R.cell.I, I_expect);
    assert(abs(R.cell.W - R.cell.I*R.cell.V) <= 1e-6*abs(R.cell.I*R.cell.V), 'check_mode_result:unit_W', ...
        '%sR.cell.W 가 I x V [W] 와 다릅니다 (MW 로 넘기지 않았는지 확인).', who);
    hexT = [[R.hex.Th_in], [R.hex.Th_out], [R.hex.Tc_in], [R.hex.Tc_out]];
    assert(all(hexT > 200), 'check_mode_result:unit_T', '%s열교환기 온도는 K 로 넘겨야 합니다.', who);

    %% 3. 부호 (성능표 부호: 소비 / 발전 모두 양수 크기)
    tolW = 1e-6*max(1, abs(R.cell.W));
    assert(R.cell.W > 0 && R.elec.W_cell > 0 && abs(R.elec.W_cell - R.cell.W) <= tolW, ...
        'check_mode_result:sign', '%s셀 전력 W_cell 은 양수 크기로, R.cell.W 와 같게 보고해야 합니다.', who);
    assert(R.elec.W_sep >= 0 && R.elec.W_comp >= 0 && R.Qel_tot >= 0 && R.Qrej_tot >= 0 && R.link.Q >= 0, ...
        'check_mode_result:sign', '%sW_sep, W_comp, Qel_tot, Qrej_tot, link.Q 는 0 이상이어야 합니다.', who);
    assert(all([R.units.Qel] >= -tolW) && all([R.units.Qrej] >= -tolW), 'check_mode_result:sign', ...
        '%s장치별 Qel, Qrej 는 0 이상이어야 합니다.', who);
    assert(abs(sum([R.units.Qel]) - R.Qel_tot) <= tolW && abs(sum([R.units.Qrej]) - R.Qrej_tot) <= tolW, ...
        'check_mode_result:sum', '%s장치별 Qel / Qrej 합이 Qel_tot / Qrej_tot 과 다릅니다.', who);

    E_C = R.nC*cfg.LHV_C;                                % 탄소의 LHV 에너지 유량 [W]
    if strcmp(mode, 'charging')
        assert(abs(R.P_in - (R.elec.W_cell + R.Qel_tot)) <= tolW, 'check_mode_result:power', ...
            '%sP_in = 셀 전력 + 전기 가열 이어야 합니다.', who);
        assert(R.P_in > 0 && abs(R.eta_ch - E_C/R.P_in) <= 1e-9 && R.eta_ch <= 1, 'check_mode_result:eta', ...
            '%seta_ch = nC LHV_C / P_in 이 (0, 1] 범위가 아닙니다.', who);
    else
        P_sum = R.elec.W_cell - R.elec.W_sep - R.elec.W_comp - R.Qel_tot;
        assert(abs(R.P_out - P_sum) <= tolW, 'check_mode_result:power', ...
            '%sP_out = 셀 발전 - 분리기 - 압축 - 전기 가열 이어야 합니다.', who);
        assert(abs(R.eta_dis - R.P_out/E_C) <= 1e-9 && R.eta_dis < 1, 'check_mode_result:eta', ...
            '%seta_dis = P_out / (nC LHV_C) 가 맞지 않습니다.', who);
        assert(R.Q_exhaust >= -tolW, 'check_mode_result:sign', '%sQ_exhaust 는 0 이상이어야 합니다.', who);
    end

    %% 4. 수지 잔차 (각 모드 파일이 이미 검사하지만, 통합 단계에서 한 번 더)
    resAtom = max(abs([R.balance.res_C; R.balance.res_O; R.balance.res_N]));
    resE    = max(abs(R.balance.res_E_W));
    assert(resAtom <= 1e-6, 'check_mode_result:balance', '%s원소수지 잔차 %.2e kmol/s', who, resAtom);
    assert(resE <= 1 + 1e-8*E_C, 'check_mode_result:balance', '%s에너지수지 잔차 %.2e W', who, resE);
end

function need_fields(s, names, label, who)
    miss = names(~isfield(s, names));
    assert(isempty(miss), 'check_mode_result:field', '%s%s 에 필드가 없습니다: %s (docs/interface_rules.md 규칙 [6])', ...
        who, label, strjoin(miss, ', '));
end

function same_columns(t, names, label, who)
    assert(istable(t) && isequal(t.Properties.VariableNames, names), 'check_mode_result:table', ...
        '%s%s 의 열 이름/순서는 {%s} 이어야 합니다.', who, label, strjoin(names, ', '));
end
