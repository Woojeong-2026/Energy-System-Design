function verify_properties(cfg)
% VERIFY_PROPERTIES  Cantera 물성이 수업 식과 맞는지 확인   (검산 - 발표 본문 결과에는 영향 없음)
%
%   verify_properties()      % 기준 조건 온도에서
%   verify_properties(cfg)
%
%   1. g° = h° - T s°  (Cantera gibbs_mole 과 h, s 로 따로 계산한 값이 같은가)      [Lecture 5]
%   2. 298.15 K 생성엔탈피: Cantera vs NIST-JANAF 표                                 [Lecture 4]
%   3. Boudouard 2CO -> C + CO2 의 dH°, dS°, dG°, K_B (650 / 800 / 870 degC)          [Lecture 5]
%      -> 왜 충전은 낮은 온도(석출), 방전은 높은 온도(가스화)인가
%   4. CO + 1/2 O2 -> CO2 의 E°(T) = -dG°/2F 와 열중립 전압 -dH°/2F                    [Lecture 7]
%      -> 수업의 근사식 E(T) = E(T0) + dS (T - T0)/nF 와 비교

    if nargin < 1, cfg = noon_config(); end
    gas = Solution('gri30.yaml');  carbon = Solution('graphite.yaml');
    p0 = cfg.p0;  Ru = cfg.Ru;  F = cfg.F;

    %% 1. g° = h° - T s°
    fprintf('--- 물성 확인 1: g° = h° - T s° (Cantera, p° = 1 bar) ---\n');
    sp = ["CO", "CO2", "O2", "N2", "C(gr)"];                     % 과제 지정 물질
    for T = [cfg.TBch_C, cfg.TBdis_C, cfg.Tcell_C] + 273.15
        for k = 1:numel(sp)
            [h, s, g] = hsg(gas, carbon, sp(k), T, p0);           % [J/kmol], [J/(kmol K)]
            fprintf('  T = %6.1f K  %-6s  h = %9.2f MJ/kmol  s = %7.2f kJ/(kmol K)  g = %9.2f MJ/kmol  |g - (h - Ts)| = %.1e\n', ...
                    T, sp(k), h*1e-6, s*1e-3, g*1e-6, abs(g - (h - T*s)));
        end
    end

    %% 2. 298.15 K 생성엔탈피 (Cantera 엔탈피는 298.15 K 원소 기준 -> 이 값이 곧 생성엔탈피)
    fprintf('--- 물성 확인 2: 298.15 K 생성엔탈피, Cantera vs NIST-JANAF [MJ/kmol] ---\n');
    h_ref = [-110.53, -393.52, 0, 0, 0];                          % NIST-JANAF 표 값
    for k = 1:numel(sp)
        h = hsg(gas, carbon, sp(k), 298.15, p0);
        fprintf('  %-6s  Cantera %9.3f   NIST-JANAF %9.3f   차이 %7.3f\n', sp(k), h*1e-6, h_ref(k), h*1e-6 - h_ref(k));
    end

    %% 3. Boudouard 평형: dG° = dH° - T dS°,  K_B = exp(-dG°/RT)
    fprintf('--- 물성 확인 3: Boudouard 2CO -> C(s) + CO2 ---\n');
    for T = [cfg.TBch_C, cfg.TBdis_C, 870] + 273.15
        [hC, sC]   = hsg(gas, carbon, "C(gr)", T, p0);
        [h2, s2]   = hsg(gas, carbon, "CO2",   T, p0);
        [h1, s1]   = hsg(gas, carbon, "CO",    T, p0);
        dH = hC + h2 - 2*h1;  dS = sC + s2 - 2*s1;  dG = dH - T*dS;     % [J/kmol], [J/(kmol K)]
        fprintf('  %4.0f degC: dH° = %7.1f kJ/mol, dS° = %6.1f J/(mol K), dG° = %6.1f kJ/mol, K_B = %.4f\n', ...
                T - 273.15, dH*1e-6, dS*1e-3, dG*1e-6, exp(-dG/(Ru*T)));
    end
    fprintf('  dH° < 0 (발열), dS° < 0 (기체 2 -> 1 mol): T 가 오르면 -T dS° 항이 커져 K_B 감소\n');
    fprintf('  -> 낮은 온도는 석출(충전), 높은 온도는 가스화(방전)에 유리. K_B = 1 이 되는 온도 ≈ dH°/dS°\n');

    %% 4. 셀 반응 CO + 1/2 O2 -> CO2 의 표준 전압
    fprintf('--- 물성 확인 4: E° = -dG°/(2F), 열중립 전압 = -dH°/(2F) ---\n');
    [dH0, dS0] = cell_rxn(gas, carbon, 298.15, p0);               % 25 degC 값 [J/kmol]
    E0_298 = -(dH0 - 298.15*dS0)/1000/(2*F);
    for T = [750 800 850 900] + 273.15
        [dH, dS] = cell_rxn(gas, carbon, T, p0);
        E0   = -(dH - T*dS)/1000/(2*F);                           % Cantera 값 [V]
        Elin = E0_298 + (dS0/1000)*(T - 298.15)/(2*F);            % 수업 근사 (dH, dS 일정 가정)
        fprintf('  %4.0f degC: E° = %.4f V (근사 %.4f V),  열중립 -dH°/2F = %.4f V\n', ...
                T - 273.15, E0, Elin, -dH/1000/(2*F));
    end
    fprintf('  dS° < 0 이라 온도가 오르면 E° 감소 ((e) 셀 온도 스윕에서 전압이 내려가는 이유)\n');
end

function [h, s, g] = hsg(gas, carbon, name, T, p0)
% 순수 물질의 몰 엔탈피, 엔트로피, Gibbs 에너지 (p° = 1 bar) [J/kmol], [J/(kmol K)]
    if name == "C(gr)"
        ph = carbon;  set(ph, 'T', T, 'P', p0);
    else
        ph = gas;     set(ph, 'T', T, 'P', p0, 'X', char(name + ":1"));
    end
    h = enthalpy_mole(ph);  s = entropy_mole(ph);  g = gibbs_mole(ph);
end

function [dH, dS] = cell_rxn(gas, carbon, T, p0)
% CO + 1/2 O2 -> CO2 의 표준 반응 엔탈피 / 엔트로피 [J/kmol], [J/(kmol K)]
    [h2, s2] = hsg(gas, carbon, "CO2", T, p0);
    [h1, s1] = hsg(gas, carbon, "CO",  T, p0);
    [hO, sO] = hsg(gas, carbon, "O2",  T, p0);
    dH = h2 - h1 - 0.5*hO;  dS = s2 - s1 - 0.5*sO;
end
