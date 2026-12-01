function T = verify_hand_calcs(B)
% VERIFY_HAND_CALCS  코드 결과를 손으로 쓸 수 있는 식으로 다시 계산해 비교   (검산)
%
%   T = verify_hand_calcs()      % 기준 조건
%   T = verify_hand_calcs(B)     % B = run_roundtrip(cfg)
%
% 발표 질의응답에서 "이 값은 어떻게 나왔나" 를 한 줄 식으로 답할 수 있게 정리한 것이다.
% 코드 값과 손계산 값의 차이가 0 (반올림 오차 수준) 이면 통과.

    if nargin < 1, B = run_roundtrip(noon_config()); end
    cfg = B.cfg;  ch = B.ch;  dis = B.dis;
    gas = Solution('gri30.yaml');
    iCO = speciesIndex(gas, 'CO');  iCO2 = speciesIndex(gas, 'CO2');
    T0  = cfg.T0_C + 273.15;  P = cfg.P_bar*1e5;  P0 = cfg.P0_bar*1e5;
    f = cfg.nCO2_feed;  U = cfg.X_soec;  c = cfg.nC_dis;  Us = cfg.U_sofc;
    n9  = ch.st{9}.moleFR*ch.st{9}.X;                       % 충전 재순환 성분 유량
    n15 = dis.st{15}.moleFR*dis.st{15}.X;                   % 방전 재순환 성분 유량
    m   = [ch.streams.m_kg_s; dis.streams.m_kg_s];          % 질량유량 [kg/s] (번호 1~29 순서)
    Q_SOFC = dis.units([dis.units.name] == "SOFC").Q;
    Q_gas  = dis.units([dis.units.name] == "Carbon gasifier").Q;

    Item = strings(0, 1);  Formula = strings(0, 1);  Code = zeros(0, 1);  Hand = zeros(0, 1);
    add("충전 재순환 CO2 b [kmol/s]", "b = 2f/U - f  (CO2 닫힘 + CO 닫힘)",        n9(iCO2),        2*f/U - f);
    add("충전 y_CO(7) [-]",           "y = 2/(1 + sqrt(1 + 4 K_B P/p°))",         ch.eq.yCO,       2/(1 + sqrt(1 + 4*ch.eq.K_B*P/cfg.p0)));
    add("방전 재순환 CO a [kmol/s]",   "a = 2c(1 - U)/U  (CO 닫힘)",                n15(iCO),        2*c*(1 - Us)/Us);
    add("SOEC 전류 [A]",              "I = 4 F nC x 1000 (탄소 1 mol 당 전자 4 mol)", ch.cell.I,      4*cfg.F*f*1000);
    add("SOFC 전류 [A]",              "I = 4 F nC x 1000",                         dis.cell.I,      4*cfg.F*c*1000);
    add("SOEC 전력 [MW]",             "W = I (E_rev + 0.10)",                      ch.cell.W*1e-6,  ch.cell.I*(ch.cell.E_rev + cfg.dV_loss)*1e-6);
    add("SOFC 전력 [MW]",             "W = I (E_rev - 0.10)",                      dis.cell.W*1e-6, dis.cell.I*(dis.cell.E_rev - cfg.dV_loss)*1e-6);
    add("공기 압축 [MW]",             "W = (lambda nC/0.21) R T0 ln(P/P0)",        dis.elec.W_comp*1e-6, ...
        (cfg.lambda_O2*c/cfg.xO2_air)*cfg.Ru*T0*log(P/P0)*1e-6);
    add("CO2 분리 [MW]",              "W = nC R T0 ln(1/y_CO2,15)",                 dis.elec.W_sep*1e-6, ...
        c*cfg.Ru*T0*log(1/dis.sep.xCO2_15)*1e-6);
    add("방전 thermal link [MW]",     "min(0.85 |Q_SOFC|, Q_gasifier)",            dis.link.Q*1e-6, ...
        min(cfg.f_link*abs(Q_SOFC), Q_gas)*1e-6);
    add("충전 질량 [kg/s]",           "m1 = m11 + m13  (CO2 -> C + O2)",           m(1),            m(11) + m(13));
    add("방전 질량 [kg/s]",           "m14 + m24 = m23 + m29",                     m(14) + m(24),   m(23) + m(29));
    add("사이클 에너지 [MJ/kmol-C]",  "e_in - e_out = sum(방출열) + 배기 현열",     (B.e_in - B.e_out)*1e-6, ...
        sum(B.loss.Loss_MJ_per_kmolC));
    add("왕복 효율 [-]",              "eta_RT = eta_ch eta_dis = E_out/E_in",      B.eta_RT,        B.eta_RT_energy);

    Diff = Code - Hand;
    T = table(Item, Formula, Code, Hand, Diff);
    fprintf('--- 검산: 손계산 식과 코드 값 비교 ---\n');  disp(T);
    assert(all(abs(Diff) <= 1e-6*max(1, abs(Hand))), '손계산과 코드 값이 다른 항목이 있습니다.');

    function add(item, formula, code, hand)
        Item(end + 1, 1) = item;  Formula(end + 1, 1) = formula;
        Code(end + 1, 1) = code;  Hand(end + 1, 1) = hand;
    end
end
