function ext_heat_integration(varargin)
% EXT_HEAT_INTEGRATION  공정도에 없는 열회수를 추가하면?   (cf. 확장 개념, 과제 가정 밖)
%
%   ext_heat_integration()          % 기준 조건
%   ext_heat_integration(B, BI)     % 여러 결과(run_roundtrip)를 차례로
%
% (f) 에서 남은 손실 중 "열은 뜨거운데 그냥 버리는" 항목을, 전기 가열이 필요한 곳으로 보내는 상상 실험.
%   A. 산소 회수 열교환기: SOEC 산소(12, 셀 온도)로 H1 입구 가스(3)를 예열     [HEX 와 같은 식, 유용도 eff_hex]
%   B. 반응기 잉여열 -> H1: link 로 SOEC 에 주고 남은 반응기 열을 H1 에도 준다   [thermal link 와 같은 규칙]
%      (반응기 온도 >= H1 출구 온도(셀 온도) + 20 K 일 때만, 85 % 까지)
%   두 경우 모두 H1 과 산소 쿨러는 link 대상이 아니므로, 회수한 열만큼 H1 전기 가열이 줄어
%   P_in 이 그대로 줄어든다 (다른 스트림의 조성/유량은 바뀌지 않는다).
%   C. 송풍기 일 추정: 과제는 재순환 송풍기 일을 무시한다. ① TB,ch 870 에서 재순환량이 5 배가 되므로
%      루프 압력손실 dP 를 25 degC 가역 등온 압축으로 되돌리는 최소 일 W = n R T0 ln(P/(P - dP)) 를 더해 본다.
% 실제 설계에서는 열교환기 면적, 산소 열교환 재료, 송풍기 효율 등을 따로 검토해야 한다.

    if nargin == 0, varargin = {run_roundtrip(noon_config())}; end
    gas = Solution('gri30.yaml');
    for k = 1:numel(varargin)
        C = varargin{k};  cfg = C.cfg;  ch = C.ch;  dis = C.dis;
        T0 = cfg.T0_C + 273.15;
        fprintf('--- cf. 추가 열회수 (TB,ch %g, lambda %g, eff_hex %g, TB,dis %g; eta_RT = %.2f %%) ---\n', ...
                cfg.TBch_C, cfg.lambda_O2, cfg.eff_hex, cfg.TBdis_C, 100*C.eta_RT);
        Q_H1 = ch.units([ch.units.name] == "Heater H1").Q;          % H1 전기 가열 [W]
        rx   = ch.units([ch.units.name] == "Carbon reactor");

        % A. 산소(12) -> H1 입구(3) 열교환:  Q = eff Q_max,  Q_max 는 입구 엔탈피 기준 (과제 HEX 정의)
        s3 = ch.st{3};  s12 = ch.st{12};
        hot_at_Tc  = s12;  hot_at_Tc.T  = s3.T;
        cold_at_Th = s3;   cold_at_Th.T = s12.T;
        Qmax = min(H(s12, gas) - H(hot_at_Tc, gas), H(cold_at_Th, gas) - H(s3, gas));
        Q_A  = min(cfg.eff_hex*Qmax, Q_H1);

        % B. 반응기 잉여열 -> H1 (link 와 같은 규칙: 85 %, 20 K)
        Q_B = 0;
        if rx.Q < 0 && (rx.T - (cfg.Tcell_C + 273.15)) >= cfg.dT_link - 1e-9
            surplus = cfg.f_link*(-rx.Q) - ch.link.Q;               % SOEC 에 주고 남은 회수 가능 열
            Q_B = max(0, min(surplus, Q_H1 - Q_A));
        end
        eta = @(Pin, Pout) (Pout/dis.nC)/(Pin/ch.nC);
        fprintf('  A. 산소 회수 HEX   : %6.2f MW  -> eta_RT %.2f %%\n', Q_A*1e-6, 100*eta(ch.P_in - Q_A, dis.P_out));
        fprintf('  B. 반응기 잉여 -> H1: %6.2f MW  (반응기 %g degC, 셀 + 20 K = %g degC 이상일 때만)\n', ...
                Q_B*1e-6, cfg.TBch_C, cfg.Tcell_C + cfg.dT_link);
        fprintf('  A + B              : P_in %.1f -> %.1f MW, eta_RT %.2f -> %.2f %%\n', ...
                ch.P_in*1e-6, (ch.P_in - Q_A - Q_B)*1e-6, 100*C.eta_RT, 100*eta(ch.P_in - Q_A - Q_B, dis.P_out));

        % C. 송풍기 일 (25 degC 재순환 스트림 9, 15 를 압력손실만큼 다시 올리는 최소 일)
        for dp = [0.01 0.05]                                        % 루프 압력손실 / P
            W_ch  = ch.eq.n_recycle*cfg.Ru*T0*log(1/(1 - dp));
            W_dis = dis.eq.n_recycle*cfg.Ru*T0*log(1/(1 - dp));
            fprintf('  C. 송풍기 (dP/P = %2.0f %%): 충전 %.2f MW (재순환 %.2f kmol/s), 방전 %.2f MW -> eta_RT %.2f %%\n', ...
                    100*dp, W_ch*1e-6, ch.eq.n_recycle, W_dis*1e-6, 100*eta(ch.P_in + W_ch, dis.P_out - W_dis));
        end
    end
end

function Hf = H(s, gas)
% 기체 스트림 엔탈피 유량 [W]
    set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
    Hf = s.moleFR*enthalpy_mole(gas);
end
