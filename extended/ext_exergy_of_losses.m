function ext_exergy_of_losses(varargin)
% EXT_EXERGY_OF_LOSSES  버리는 열의 "질" = 엑서지   (cf. 확장 개념, Lecture 8 Exergy)
%
%   ext_exergy_of_losses()          % 기준 조건
%   ext_exergy_of_losses(B, BI)     % 여러 결과(run_roundtrip)를 차례로
%
% (f) 의 손실 내역은 에너지(1법칙) 기준이라 "얼마나 버리는가" 만 보여준다.
% 같은 1 MJ 라도 650 degC 에서 버리는 열과 25 degC 에서 버리는 열은 쓸모가 다르다.
%   등온 장치(반응기, SOFC, 분리기, 압축기)의 방출열 Q 를 온도 T 에서 버리면
%       엑서지 = Q (1 - T0/T)                                     [Lecture 8: 열의 엑서지]
%   쿨러처럼 스트림을 T_in -> T_out 으로 식히며 버리면
%       엑서지 = (H_in - H_out) - T0 (S_in - S_out)              [Lecture 8: 유동 엑서지 변화]
% 엑서지 = 그 열로 (이상적인 열기관이) 만들 수 있는 최대 일.
%   -> 엑서지가 큰 손실은 열회수/열기관(예: Rankine 바닥 사이클, Lecture 10)으로 되살릴 여지가 있고,
%      엑서지가 0 인 손실(25 degC 압축기 열)은 열회수로는 못 줄이고 원인(공기량, 압력)을 줄여야 한다.
% 과제 규칙은 "방출열에 credit 없음" 이므로 이 계산은 과제 가정 밖의 상한 추정이다 (cf.).

    if nargin == 0, varargin = {run_roundtrip(noon_config())}; end
    for k = 1:numel(varargin)
        C = varargin{k};
        fprintf('--- cf. 손실의 엑서지 (TB,ch %g, lambda %g, eff_hex %g, TB,dis %g; eta_RT = %.2f %%) ---\n', ...
                C.cfg.TBch_C, C.cfg.lambda_O2, C.cfg.eff_hex, C.cfg.TBdis_C, 100*C.eta_RT);
        tab = exergy_table(C);
        disp(tab);
        Ex_ch  = sum(tab.Exergy_MJ(tab.Mode == "charging"));
        Ex_dis = sum(tab.Exergy_MJ(tab.Mode == "discharging"));
        e_in = C.e_in*1e-6;  e_out = C.e_out*1e-6;               % [MJ/kmol-C]
        fprintf('  버리는 열 %.1f MJ/kmol-C 중 엑서지 %.1f (%.0f %%)\n', ...
                sum(tab.Loss_MJ), Ex_ch + Ex_dis, 100*(Ex_ch + Ex_dis)/sum(tab.Loss_MJ));
        fprintf('  상한: 버리는 열의 엑서지를 전부 일로 바꾸면 eta_RT %.2f -> %.2f %% (실제 열기관은 이보다 낮음)\n', ...
                100*C.eta_RT, 100*(e_out + Ex_dis)/(e_in - Ex_ch));
        fprintf('  나머지 %.1f MJ/kmol-C 는 장치 안에서 사라진 엑서지 (과전압, 저항 가열, 유한 온도차 열교환,\n', ...
                e_in - e_out - (Ex_ch + Ex_dis));
        fprintf('    혼합/분리, 벤트 밸브, 대기로 내보낸 O2 등) -> 열회수로는 되살릴 수 없다.\n');
    end
end

function tab = exergy_table(C)
% C.loss 의 각 항목에 엑서지를 붙인다 [MJ/kmol-C]
    ch = C.ch;  dis = C.dis;  T0 = C.cfg.T0_C + 273.15;
    gas = Solution('gri30.yaml');  carbon = Solution('graphite.yaml');
    % 쿨러형 손실: {이름, 모드 결과, 입구 번호, 출구 번호}
    sensible = {"Trim 5-6", ch, 5, 6;  "Recycle cooler", ch, 8, 9;  "Carbon cooler", ch, 10, 11; ...
                "Oxygen cooler", ch, 12, 13;  "Cooler 21-22", dis, 21, 22};
    n = height(C.loss);
    Item = C.loss.Item;  Mode = C.loss.Mode;  Loss_MJ = C.loss.Loss_MJ_per_kmolC;
    Exergy_MJ = zeros(n, 1);  T_reject_C = strings(n, 1);
    for i = 1:n
        R = ch;  if Mode(i) == "discharging", R = dis; end
        j = find([sensible{:, 1}] == Item(i));
        if Item(i) == "Exhaust (stream 29) sensible heat"           % 29 -> 25 degC 까지 식힐 때
            s_in = dis.st{29};  s_out = s_in;  s_out.T = T0;
            ex = flow_exergy_drop(s_in, s_out, T0, gas, carbon);
            T_reject_C(i) = sprintf("%.0f -> 25", s_in.T - 273.15);
        elseif ~isempty(j)                                          % 쿨러형
            s_in = sensible{j, 2}.st{sensible{j, 3}};  s_out = sensible{j, 2}.st{sensible{j, 4}};
            ex = flow_exergy_drop(s_in, s_out, T0, gas, carbon);
            T_reject_C(i) = sprintf("%.0f -> %.0f", s_in.T - 273.15, s_out.T - 273.15);
        else                                                        % 등온 장치
            u = R.units([R.units.name] == Item(i));
            ex = u.Qrej*(1 - T0/u.T);
            T_reject_C(i) = sprintf("%.0f", u.T - 273.15);
        end
        Exergy_MJ(i) = ex/R.nC*1e-6;
    end
    Quality_pct = 100*Exergy_MJ./Loss_MJ;
    tab = table(Item, Mode, T_reject_C, Loss_MJ, Exergy_MJ, Quality_pct);
end

function ex = flow_exergy_drop(s_in, s_out, T0, gas, carbon)
% 스트림이 s_in -> s_out 으로 식으며 내놓는 열의 엑서지 = (H_in - H_out) - T0 (S_in - S_out) [W]
    [H1, S1] = HS(s_in, gas, carbon);
    [H2, S2] = HS(s_out, gas, carbon);
    ex = (H1 - H2) - T0*(S1 - S2);
end

function [H, S] = HS(s, gas, carbon)
% 엔탈피 유량 [W], 엔트로피 유량 [W/K]
    if strcmp(s.phase, 'graphite')
        set(carbon, 'T', s.T, 'P', s.P);
        H = s.moleFR*enthalpy_mole(carbon);  S = s.moleFR*entropy_mole(carbon);
    else
        set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
        H = s.moleFR*enthalpy_mole(gas);     S = s.moleFR*entropy_mole(gas);
    end
end
