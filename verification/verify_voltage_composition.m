function verify_voltage_composition(B)
% VERIFY_VOLTAGE_COMPOSITION  가역전압을 셀 "출구" 조성으로 계산했다면?   (검산 / 질의응답 대비)
%
%   revV4 는 셀 입구 조성(충전 4/12, 방전 19/27)으로 E_rev 를 계산한다 (revV3 는 출구 5/12, 20/28).
%   셀 전류 I 와 손실 0.10 V 는 그대로 두고 E_rev 만 출구 조성으로 바꿔 차이를 본다.
%     충전: V < V_tn 이므로 늘어난 셀 전력만큼 SOEC 흡열(전기 가열)이 줄어 P_in 은 그대로
%     방전: 줄어든 발전만큼 SOFC 발열이 늘지만, link 는 이미 가스화기 흡열(받는 쪽)로 제한되어
%           늘어난 열은 전부 방출 -> P_out 은 I dE 만큼 감소
%   네른스트 식: E_rev = E° + (RT/2F) ln[(p_CO/p°)(p_O2/p°)^0.5/(p_CO2/p°)]   [Lecture 7]

    if nargin < 1, B = run_roundtrip(noon_config()); end
    cfg = B.cfg;  ch = B.ch;  dis = B.dis;
    gas = Solution('gri30.yaml');
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');  iO2 = speciesIndex(gas, 'O2');
    Tc = cfg.Tcell_C + 273.15;  Pp = cfg.P_bar*1e5/cfg.p0;      % 셀 온도 [K], P/p° [-]
    Rm = cfg.Ru/1000;                                           % [J/(mol K)]
    Erev = @(E0, sf, so) E0 + Rm*Tc/(2*cfg.F)*log((sf.X(iCO)*Pp)*sqrt(so.X(iO2)*Pp)/(sf.X(iCO2)*Pp));

    E_ch_out  = Erev(ch.cell.E0,  ch.st{5},   ch.st{12});       % 출구 5, 12
    E_dis_out = Erev(dis.cell.E0, dis.st{20}, dis.st{28});      % 출구 20, 28
    P_out_ref = dis.P_out - dis.cell.I*(dis.cell.E_rev - E_dis_out);
    Q_SOFC = dis.units([dis.units.name] == "SOFC").Q;
    assert(E_ch_out + cfg.dV_loss < ch.cell.V_tn, '출구 조성 기준에서도 V < V_tn 이어야 이 비교가 성립합니다.');
    assert(dis.link.Q < cfg.f_link*abs(Q_SOFC), 'link 가 가스화기 흡열로 제한되는 경우에만 이 비교가 성립합니다.');

    fprintf('--- 검산: 가역전압 조성 비교 (revV4 = 입구 조성) ---\n');
    fprintf('  SOEC E_rev: 입구 4/12 %.4f V, 출구 5/12 %.4f V -> 셀 전력 %+.2f MW, 전기 가열 %+.2f MW, P_in 그대로\n', ...
            ch.cell.E_rev, E_ch_out, ch.cell.I*(E_ch_out - ch.cell.E_rev)*1e-6, -ch.cell.I*(E_ch_out - ch.cell.E_rev)*1e-6);
    fprintf('  SOFC E_rev: 입구 19/27 %.4f V, 출구 20/28 %.4f V -> P_out %.2f -> %.2f MW, eta_RT %.2f -> %.2f %%\n', ...
            dis.cell.E_rev, E_dis_out, dis.P_out*1e-6, P_out_ref*1e-6, 100*B.eta_RT, ...
            100*(P_out_ref/dis.nC)/(ch.P_in/ch.nC));
end
