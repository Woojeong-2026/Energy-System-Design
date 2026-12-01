function check_mode_result(R, mode)
% CHECK_MODE_RESULT  모드 결과 R 이 팀 연결 규칙(단위, 부호, 수지)을 지키는지 확인   (팀원 3, 검산)
%
%   check_mode_result(R, 'charging')      % R = run_charging_analysis(cfg)
%   check_mode_result(R, 'discharging')   % R = run_discharging_analysis(cfg)
%
% run_roundtrip 이 매 조건마다 부른다. 통과하면 아무것도 출력하지 않는다.
% 필드 이름이 틀리면 MATLAB 이 접근할 때 바로 오류를 내므로, 여기서는 "값은 맞게 계산했는데
% 연결할 때 틀리는" 단위 착오와 부호 착오만 잡는다.
%   - nC 는 [kmol/s]: noon_config 값과 같아야 한다 (mol/s 로 넘기면 1000 배)
%   - 셀 전류 I = 4 F nC x 1000 [A]: 탄소 1 mol 당 전자 4 mol (과제 본문)
%   - 셀 전력 W = I V [W]: MW 로 넘기면 1e6 배 차이
%   - 온도는 [K]: 열교환기 저온측 입구(25 degC)가 200 보다 작으면 degC 로 넘긴 것

    who = sprintf('[%s 결과] ', mode);
    cfg = R.cfg;
    assert(strcmp(R.mode, mode), '%sR.mode 가 ''%s'' 가 아닙니다.', who, mode);

    %% 1. 단위
    if strcmp(mode, 'charging'), nC_cfg = cfg.nCO2_feed; else, nC_cfg = cfg.nC_dis; end
    assert(abs(R.nC - nC_cfg) <= 1e-12*max(1, nC_cfg), '%sR.nC 가 noon_config 의 kmol/s 값과 다릅니다.', who);
    I_expect = 4*cfg.F*R.nC*1000;
    assert(abs(R.cell.I - I_expect) <= 1e-6*I_expect, '%s셀 전류가 4 F nC 와 다릅니다.', who);
    assert(abs(R.cell.W - R.cell.I*R.cell.V) <= 1e-6*abs(R.cell.I*R.cell.V), '%sR.cell.W 가 I V [W] 와 다릅니다.', who);
    assert(all([[R.hex.Th_in], [R.hex.Th_out], [R.hex.Tc_in], [R.hex.Tc_out]] > 200), '%s온도는 K 로 넘겨야 합니다.', who);

    %% 2. 부호 (성능표 부호: 소비 / 발전 모두 양수 크기)
    tolW = 1e-6*max(1, abs(R.cell.W));
    assert(R.cell.W > 0 && abs(R.elec.W_cell - R.cell.W) <= tolW, '%s셀 전력은 양수 크기로 보고해야 합니다.', who);
    assert(R.elec.W_sep >= 0 && R.elec.W_comp >= 0 && R.Qel_tot >= 0 && R.Qrej_tot >= 0 && R.link.Q >= 0, ...
           '%sW_sep, W_comp, Qel_tot, Qrej_tot, link.Q 는 0 이상이어야 합니다.', who);

    %% 3. 전력 합과 효율 정의
    E_C = R.nC*cfg.LHV_C;                                % 탄소 LHV 에너지 유량 [W]
    if strcmp(mode, 'charging')
        assert(abs(R.P_in - (R.elec.W_cell + R.Qel_tot)) <= tolW, '%sP_in = 셀 전력 + 전기 가열 이어야 합니다.', who);
        assert(R.P_in > 0 && abs(R.eta_ch - E_C/R.P_in) <= 1e-9 && R.eta_ch <= 1, '%seta_ch 정의가 맞지 않습니다.', who);
    else
        P_sum = R.elec.W_cell - R.elec.W_sep - R.elec.W_comp - R.Qel_tot;
        assert(abs(R.P_out - P_sum) <= tolW, '%sP_out = 발전 - 분리기 - 압축 - 전기 가열 이어야 합니다.', who);
        assert(abs(R.eta_dis - R.P_out/E_C) <= 1e-9 && R.eta_dis < 1, '%seta_dis 정의가 맞지 않습니다.', who);
        assert(R.Q_exhaust >= -tolW, '%sQ_exhaust 는 0 이상이어야 합니다.', who);
    end

    %% 4. 수지 잔차 (모드 파일이 이미 검사하지만 통합 단계에서 한 번 더)
    resAtom = max(abs([R.balance.res_C; R.balance.res_O; R.balance.res_N]));
    resE    = max(abs(R.balance.res_E_W));
    assert(resAtom <= 1e-6, '%s원소수지 잔차 %.2e kmol/s', who, resAtom);
    assert(resE <= 1 + 1e-8*E_C, '%s에너지수지 잔차 %.2e W', who, resE);
end
