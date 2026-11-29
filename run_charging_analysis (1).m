function R = run_charging_analysis(cfg, th)
% RUN_CHARGING_ANALYSIS  충전 모드의 물질수지, 에너지수지 및 성능 계산 (Stream 1~13)
%
%   R = run_charging_analysis()         : 기준 조건 계산 및 결과 출력
%   R = run_charging_analysis(cfg)      : 지정 조건의 결과 구조체 R 반환
%   R = run_charging_analysis(cfg, th)  : main / run_roundtrip 호출 형식
%   R = run_charging_analysis('report') : 압력·온도 비교 및 개선안 CSV/PNG 저장
%
% noon_config.m과 같은 폴더에서 실행한다. MATLAB + Cantera 3.0.0 legacy toolbox 필요.
% cfg는 운전 조건이며, th는 호출 형식 호환용으로 계산에 사용하지 않는다.
% 물성은 지역 함수에서 Cantera 상태를 설정한 후 직접 조회한다.
%
% 스트림 정의: T [K], P [Pa], X [NSP x 1 몰분율], moleFR [kmol/s], phase.
% 기체는 phase='gas', sum(X)=1. 고체 탄소는 phase='graphite', X=zeros(NSP,1).
% 고체의 0 벡터는 기체 조성이 없음을 뜻하며, 물성은 별도 graphite 객체로 구한다.
% 장치 반환 순서: [출구 스트림(번호 순), Q, W, 상세]. 없는 항은 생략한다.
% Q,W [W]는 장치로 들어오면 양수이며, 에너지수지는 Hin+Q+W-Hout=0이다.
% HEX의 Q_transfer는 내부 전달열이므로 HEX 전체 경계에서는 Q=W=0이다.
% R.P_in은 SOEC 전력과 열회수 후 남은 전기 가열의 합이다.
%
% 계산 순서: 조성·유량 결정 -> 장치의 온도와 Q,W 계산 -> 순환·평형 확인
%          -> 열회수·전기 가열 정산 -> 장치 및 전체 수지 확인 -> 결과 반환.
% 검산 허용오차: 원소 1e-8*max(1,최대 총유량), 에너지 0.1+1e-8*P_in,
% |lnK 잔차|<1e-8, 재순환 유량 차이<1e-7 kmol/s, HEX 내부 온도차>0.
% set(gas,'H',...)의 H는 비엔탈피 [J/kg]이며 엔탈피 유량 [W]가 아니다.

%% 0. 입력 조건과 Cantera 객체 ==========================================
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
assert(exist('noon_config','file') == 2, ...
    'noon_config.m 옆에 이 파일을 저장하고 실행하세요.');
if nargin == 1 && (ischar(cfg) || (isstring(cfg) && isscalar(cfg)))
    assert(strcmpi(string(cfg),"report"), '문자 입력은 ''report''만 지원합니다.');
    R = charging_report(projectRoot);
    return
end
if nargin < 1 || isempty(cfg), cfg = noon_config(); end
showResults = (nargin == 0);
validate_config(cfg);

T_amb = cfg.T0_C + 273.15;  P_op = cfg.P_bar*1e5;
T_cell = cfg.Tcell_C + 273.15;  T_B = cfg.TBch_C + 273.15;
p0 = cfg.p0;  Ru = cfg.Ru;  F = cfg.F;
f = cfg.nCO2_feed;                         % 신선 CO2 공급 [kmol/s]
U_soec = cfg.X_soec;                       % 입구 CO2의 1회 통과 전환율 (기준 0.70)

gas = Solution('gri30.yaml');
carbon = Solution('graphite.yaml');
NSP = nSpecies(gas);
iCO = speciesIndex(gas,'CO');  iCO2 = speciesIndex(gas,'CO2');
iO2 = speciesIndex(gas,'O2');  iN2 = speciesIndex(gas,'N2');

%% 1. 재순환 루프의 조성 / 유량 ========================================
% stream 9: CO=a, CO2=b. 신선 CO2=f. 탄소 석출량=c [kmol/s].
% stream 2~4: CO=a, CO2=f+b
% stream 5~6: CO=a+U(f+b), CO2=(1-U)(f+b)
% stream 7  : CO=a+U(f+b)-2c, CO2=(1-U)(f+b)+c
% stream 7->8->9는 반응이 없고 가스 전량 재순환한다.
% 식 1: a = a+U(f+b)-2c,  식 2: b = (1-U)(f+b)+c
% -> c=f, b=2f/U-f. 나머지 a는 stream 7의 평형식으로 결정한다.
% 식 3: K_B = (y_CO2 P/p0)/(y_CO P/p0)^2, y_CO=a/(a+b), graphite 활동도=1.
% K_B*(P/p0)*y^2+y-1=0의 양의 근 y=2/(1+sqrt(1+4K_B*P/p0)).
% 이 모델은 해석해가 있으므로 Symbolic Math / Optimization Toolbox가 필요 없다.
dG_B = g0_carbon(carbon,T_B,p0) + g0_gas(gas,'CO2',T_B,p0) ...
       - 2*g0_gas(gas,'CO',T_B,p0);                % 표준 반응 Gibbs 에너지 [J/kmol]
K_B = exp(-dG_B/(Ru*T_B));                         % 석출 방향 2CO -> C + CO2
y_CO = 2/(1 + sqrt(1 + 4*K_B*P_op/p0));
c = f;  b = 2*f/U_soec - f;  a = b*y_CO/(1-y_CO);
assert(all(isfinite([a b c K_B])) && all([a b c K_B] > 0), '비물리적인 재순환 해입니다.');
res_loop_eq = loop_equations([a;b;c],U_soec,f,K_B,P_op,p0);
eqScale = [max(1,a+b+f); max(1,a+b+f); max(1,b*(a+b)*p0/P_op+K_B*a^2)];
assert(max(abs(res_loop_eq)./eqScale) < 1e-10, '재순환 연립식이 만족되지 않습니다.');

% 7번은 등온 반응기의 출구이므로 조성/유량과 T_B가 정해지면 HEX 입구로 먼저 사용할 수 있다.
% 아래에서 실제 반응기 계산으로 구한 7번이 이 값과 같은지 독립적으로 비교한다.
n1 = zeros(NSP,1);  n1(iCO2) = f;
stream1 = make_gas_stream(T_amb,P_op,n1);
n7 = zeros(NSP,1);  n7(iCO) = a;  n7(iCO2) = b;
stream7 = make_gas_stream(T_B,P_op,n7);
stream9 = make_gas_stream(T_amb,P_op,n7);

%% 2. 공정도 순서로 장치 연결 ==========================================
[stream2]                         = mixer(stream1,stream9,gas);
[stream3,stream8,Q_HEX1,hx1]        = HEX(stream2,stream7,cfg.eff_hex,gas);
[stream4,Q_H1]                     = heater(stream3,T_cell,gas);
[stream5,stream12,Q_SOEC,W_SOEC,soec] = SOEC(stream4,U_soec,cfg.dV_loss,p0,Ru,F,gas);
[stream6,Q_trim]                   = heater(stream5,T_B,gas);  % 5->6: 지정 반응기 온도로 조절
[stream7c,stream10,Q_reactor,depo]  = carbon_reactor(stream6,T_B,K_B,p0,gas,carbon);
[stream9c,Q_recycle]               = cooler(stream8,T_amb,gas);
[stream11,Q_carbon]                = cooler(stream10,T_amb,gas,carbon);
[stream13,Q_oxygen]                = cooler(stream12,T_amb,gas);
hx1.name = "HEX 1";
% 모든 충전 번호 스트림은 시스템 압력. 13은 벤트 밸브 전이며 일 회수는 없다.

% 처음 결정한 재순환 해와 장치를 통과시킨 실제 결과를 비교한다.
res_tear7 = max(abs(stream7c.moleFR*stream7c.X - stream7.moleFR*stream7.X));
res_tear9 = max(abs(stream9c.moleFR*stream9c.X - stream9.moleFR*stream9.X));
res_loop = max([res_tear7 res_tear9]);
res_carbon = abs(depo.xi - c);
assert(res_loop < 1e-7 && res_carbon < 1e-7, '재순환 또는 탄소 생성량이 닫히지 않습니다.');
stream7 = stream7c;  stream9 = stream9c;            % 이후 표/수지는 장치가 계산한 실제 출력 사용
y7_CO = stream7.X(iCO);  y7_CO2 = stream7.X(iCO2);
res_lnK = log((y7_CO2*P_op/p0)/(y7_CO*P_op/p0)^2) - log(K_B);
assert(abs(res_lnK) < 1e-8, 'stream 7이 Boudouard 평형을 만족하지 않습니다.');
assert(hx1.dTmin > 0, 'HEX 1 내부에서 고온측/저온측 온도가 역전되거나 접촉합니다.');

%% 3. Thermal link / 전기 가열 / 방출열 ==================================
% Q에는 생성엔탈피가 이미 들어 있다. 별도의 반응열을 또 더하지 않는다.
unitNames = ["Heater H1";"SOEC";"Trim 5-6";"Carbon reactor"; ...
             "Recycle cooler";"Carbon cooler";"Oxygen cooler"];
unitQ = [Q_H1;Q_SOEC;Q_trim;Q_reactor;Q_recycle;Q_carbon;Q_oxygen];
unitT = [NaN;T_cell;NaN;T_B;NaN;NaN;NaN];
units = struct('name',cellstr(unitNames),'Q',num2cell(unitQ),'T',num2cell(unitT));
for k=1:numel(units), units(k).name=unitNames(k); end
[units,link] = thermal_link(units,2,4,cfg);         % SOEC=2, 탄소 반응기=4
Qel_tot = sum([units.Qel]);  Qrej_tot = sum([units.Qrej]);
% 기준: 반응기 650 degC -> 셀 850 degC로 열을 보낼 수 없으므로 link=0.
% HEX 회수열은 stream3의 온도에 이미 반영되어 있다. 전력에서 다시 빼면 중복 계산이다.

%% 4. 충전 입력과 효율 ==================================================
P_in = W_SOEC + Qel_tot;                         % SOEC 및 남은 저항 가열 전력 [W]
nC = stream11.moleFR;                            % 실제 저장 탄소 [kmol/s]
eta_ch = nC*cfg.LHV_C/P_in;                       % 탄소 LHV 에너지 / 투입 전기
res_power = P_in - W_SOEC - Qel_tot;
assert(isfinite(P_in) && P_in > 0, '충전 입력 전력이 양수가 아닙니다.');
% 산소와 방출열에 효율 credit은 없다. 탄소 재고와 충·방전 운전시간은 run_roundtrip에서 연결한다.

%% 5. 스트림 표 (과제 a) =================================================
st = cell(29,1);                                 % st{스트림 번호}로 각 상태에 접근
st(1:13) = {stream1;stream2;stream3;stream4;stream5;stream6;stream7; ...
            stream8;stream9;stream10;stream11;stream12;stream13};
desc = strings(29,1);
desc(1:13) = ["CO2 feed";"Mixer outlet";"HEX cold outlet";"SOEC inlet"; ...
    "SOEC fuel outlet";"Reactor inlet";"Reactor gas outlet";"HEX hot outlet"; ...
    "Recycle";"Deposited carbon";"Stored carbon";"SOEC oxygen";"O2 before vent valve"];
streams = stream_table(st,1:13,desc,gas,carbon,[iCO iCO2 iO2 iN2]);
H_MW = zeros(13,1);
for k=1:13
    sk = st{k};
    assert(isfinite(sk.moleFR) && sk.moleFR>0 && all(isfinite(sk.X)) && all(sk.X>=0), ...
        '유량/조성에 음수 또는 비유한 값이 있습니다.');
    if strcmp(sk.phase,'gas')
        assert(abs(sum(sk.X)-1)<1e-12, '기체 몰분율의 합이 1이 아닙니다.');
    else
        assert(all(sk.X==0), 'graphite 스트림의 기체 조성은 0 벡터여야 합니다.');
    end
    H_MW(k) = H_flow(sk,gas,carbon)*1e-6;
end
streams_detail = [streams,table(H_MW)];

%% 6. 장치별 / 전체 원소수지와 에너지수지 (과제 a) =======================
% 각 행 = {장치, 입구 번호, 출구 번호, Q, W}. HEX의 내부 전달열은 외부 Q가 아니다.
U = {"Mixer",[1 9],2,0,0; "HEX 1",[2 7],[3 8],0,0; ...
     "Heater H1",3,4,Q_H1,0; "SOEC",4,[5 12],Q_SOEC,W_SOEC; ...
     "Trim 5-6",5,6,Q_trim,0; "Carbon reactor",6,[7 10],Q_reactor,0; ...
     "Recycle cooler",8,9,Q_recycle,0; "Carbon cooler",10,11,Q_carbon,0; ...
     "Oxygen cooler",12,13,Q_oxygen,0; ...
     "CHARGING SYSTEM",1,[11 13],-Qrej_tot,P_in};
balance = balance_table(st,U,gas,carbon);
n_max = max(cellfun(@(s) s.moleFR,st(1:13)));
tol_atm = 1e-8*max(1,n_max);  tol_E = 0.1 + 1e-8*P_in;
res_atm = max(abs([balance.res_C;balance.res_O;balance.res_N]));
res_E = max(abs(balance.res_E_W));
assert(res_atm<=tol_atm,'원소수지 잔차가 큽니다: %.3e kmol/s.',res_atm);
assert(res_E<=tol_E,'에너지수지 잔차가 큽니다: %.3e W.',res_E);
MWgas = molecularWeights(gas);
m_in = stream1.moleFR*(MWgas'*stream1.X);
m_out = nC*meanMolecularWeight(carbon) + stream13.moleFR*(MWgas'*stream13.X);
E_scale = abs(H_MW(1)*1e6)+abs(H_MW(11)*1e6)+abs(H_MW(13)*1e6)+P_in+Qrej_tot;
residuals = struct('elements_kmol_s',[balance.res_C(end);balance.res_O(end);balance.res_N(end)], ...
    'mass_kg_s',m_in-m_out,'energy_W',balance.res_E_W(end), ...
    'energy_relative',balance.res_E_W(end)/max(1,E_scale),'electric_W',res_power, ...
    'equilibrium_lnK',res_lnK,'loop_kmol_s',res_loop,'carbon_kmol_s',res_carbon, ...
    'max_unit_atom_kmol_s',res_atm,'max_unit_energy_W',res_E);

%% 7. 결과 구조체 =======================================================
heat = table(unitNames,([units.T]'-273.15),[units.Q]'*1e-6,[units.Qlink]'*1e-6, ...
    [units.Qel]'*1e-6,[units.Qrej]'*1e-6, ...
    'VariableNames',{'Unit','T_C','Q_MW','Qlink_MW','Qel_MW','Qrej_MW'});
R.mode = 'charging';  R.cfg = cfg;  R.st = st;
R.streams = streams;  R.streams_detail = streams_detail;
R.balance = balance;  R.residuals = residuals;
R.units = units;  R.heat = heat;  R.link = link;  R.hex = hex_fields(hx1);
R.eq = struct('T_C',cfg.TBch_C,'dG',dG_B/1000,'K_B',K_B, ...
    'yCO',y7_CO,'yCO2',y7_CO2,'res_lnK',res_lnK, ...
    'n_recycle',stream9.moleFR,'n_cell_in',stream4.moleFR, ...
    'X_pass',2*depo.xi/(stream6.moleFR*stream6.X(iCO)), ... % 탄소 반응기의 CO 전환율
    'a',a,'b',b,'c',depo.xi);
R.cell = struct('E0',soec.E0,'E_rev',soec.E_rev,'V',soec.V,'V_tn',soec.V_tn, ...
    'I',soec.I,'W',W_SOEC,'W_voltage_loss',soec.I*cfg.dV_loss, ...
    'fuel_voltage_stream',4,'oxygen_voltage_stream',12);
R.elec = struct('W_cell',W_SOEC,'Qel_tot',Qel_tot,'W_sep',0,'W_comp',0);
R.duties = struct('H1',Q_H1,'SOEC',Q_SOEC,'trim',Q_trim,'reactor',Q_reactor, ...
    'recycle_cooler',Q_recycle,'carbon_cooler',Q_carbon,'oxygen_cooler',Q_oxygen,'HEX1',Q_HEX1);
R.Qel_tot = Qel_tot;  R.Qrej_tot = Qrej_tot;  R.P_in = P_in;
R.nC = nC;  R.eta_ch = eta_ch;  R.model_revision = 'revV4';

%% 8. 단독 실행 시 기준 결과 출력 =======================================
if showResults
    fprintf('\n=========== CHARGING revV4 (P=%g bar, Tcell=%g C, TB,ch=%g C) ===========\n', ...
        cfg.P_bar,cfg.Tcell_C,cfg.TBch_C);
    fprintf('[1단계] K_B=%.6f, a(CO)=%.6f, b(CO2)=%.6f, c(C)=%.6f kmol/s\n',K_B,a,b,nC);
    fprintf('  stream 7: yCO=%.6f, 재순환=%.6f, 셀 입구=%.6f kmol/s\n', ...
        y7_CO,stream9.moleFR,stream4.moleFR);
    fprintf('\n[스트림 1~13] H_MW는 엔탈피 유량\n'); disp(streams_detail);
    fprintf('[HEX 1] Q=%.3f MW, Qmax=%.3f MW, 최소 온도차=%.3f K\n', ...
        Q_HEX1/1e6,hx1.Qmax/1e6,hx1.dTmin);
    fprintf('[SOEC: revV4의 4/12번 조성] E0=%.6f, Erev=%.6f, V=%.6f, Vtn=%.6f V\n', ...
        soec.E0,soec.E_rev,soec.V,soec.V_tn);
    fprintf('  I=%.6e A, 셀 입력=%.6f MW, 셀 열부하=%.6f MW\n',soec.I,W_SOEC/1e6,Q_SOEC/1e6);
    fprintf('\n[열부하 / 열회수 / 전기 가열 / 방출열] MW\n'); disp(heat);
    fprintf('  Thermal link=%.6f MW (%s -> %s)\n',link.Q/1e6,link.from,link.to);
    fprintf('\n[전력/효율] SOEC %.6f + 전기 가열 %.6f = P_in %.6f MW\n', ...
        W_SOEC/1e6,Qel_tot/1e6,P_in/1e6);
    fprintf('  탄소 저장 %.6f kmol/s, eta_ch=%.6f %%, 방출열 %.6f MW\n',nC,100*eta_ch,Qrej_tot/1e6);
    fprintf('\n[장치별 / 전체 수지 잔차]\n'); disp(balance);
    fprintf('  최대 원소 %.3e kmol/s, 최대 에너지 %.3e W, 평형 lnK %.3e, 순환 %.3e kmol/s\n', ...
        res_atm,res_E,res_lnK,res_loop);
    fprintf('  전체 질량 %.3e kg/s, 에너지 %.3e W (상대 %.3e)\n', ...
        residuals.mass_kg_s,residuals.energy_W,residuals.energy_relative);
    fprintf('\n(d)-(f) 충전 비교 CSV/PNG: run_charging_analysis(''report'')\n');
    fprintf('방전 및 같은 탄소 재고의 왕복 효율은 팀 main을 실행하세요.\n');
end
end


%% =====================================================================
%  충전 물질수지 / 장치 함수 (각 장치의 입력으로 출구, Q, W를 계산)
%  =====================================================================
function Fv = loop_equations(x,U,f,K_B,P,p0)
% x=[a;b;c]. CO / CO2 재순환 물질수지와 stream 7 평형의 잔차.
    a=x(1); b=x(2); c=x(3);
    Fv = [a-(a+U*(f+b)-2*c); b-((1-U)*(f+b)+c); ...
          b*(a+b)*(p0/P)-K_B*a^2];
end

function [out] = mixer(in1,in9,gas)
% 단열 혼합기 1+9 -> 2. 입력: 두 스트림의 T,P,X,moleFR. 출력: 혼합 스트림.
%   무반응: n2_i=n1_i+n9_i, X2_i=n2_i/sum(n2_i).
%   압력손실 없음: P2=P1=P9. 단열/무축일: H2=H1+H9 -> (h2,P2,X2)로 T2 역산.
%   두 입구가 모두 25 degC이면 T2도 25 degC. 임의의 온도 평균으로 지정하지 않는다.
    assert(strcmp(in1.phase,'gas') && strcmp(in9.phase,'gas') && in1.P==in9.P, ...
        'Mixer: 같은 압력의 기체만 혼합합니다.');
    n = in1.moleFR*in1.X + in9.moleFR*in9.X;
    out = make_gas_stream(in1.T,in1.P,n);
    H_target = H_flow(in1,gas) + H_flow(in9,gas);
    out.T = T_from_H(H_target,out,gas);
end

function [out,Q] = heater(in,T_out,gas,carbon)
% H1: 3->4, Trim: 5->6. 지정 온도로 바꾸고 필요한 열 Q=Hout-Hin을 계산.
% X,moleFR,P는 유지. T_out이 낮으면 Q<0인 냉각 장치가 된다.
% graphite 냉각에도 같은 에너지식을 쓰므로 선택 인자 carbon을 받는다.
    if nargin<4, carbon=[]; end
    out=in; out.T=T_out;
    Q=H_flow(out,gas,carbon)-H_flow(in,gas,carbon);
end

function [out,Q] = cooler(in,T_out,gas,carbon)
% 8->9 재순환, 10->11 탄소, 12->13 산소 냉각. 단순 현열 차이, Q<0.
    if nargin<4, carbon=[]; end
    [out,Q]=heater(in,T_out,gas,carbon);
end

function [fuel_out,oxygen_out,Q,W,soec] = SOEC(fuel_in,U,dV,p0,Ru,F,gas)
% SOEC 4 -> 5+12. 입력 CO2의 U만큼 CO2 -> CO + 0.5 O2. 기체 출구는 별도 유로.
%   그대로: 연료측 총유량(CO2->CO는 1:1), P,T. 바뀜: 연료 X, 산소 생성 유량.
%   반응량은 입구 CO2 몰유량과 전환율 U의 곱으로 계산한다.
%   Nernst 전압은 연료 입구 4번과 순수 O2 12번의 조성으로 계산한다.
%   I=2F*n_rxn*1000 [A], V=E_rev+dV [V], W=IV>0 [W], Q=H5+H12-H4-W.
    iCO=speciesIndex(gas,'CO'); iCO2=speciesIndex(gas,'CO2'); iO2=speciesIndex(gas,'O2');
    T=fuel_in.T; P=fuel_in.P;
    nf=fuel_in.moleFR*fuel_in.X;
    n_rxn=U*nf(iCO2);                          % 실제 전해 CO2 [kmol/s]
    assert(n_rxn>0 && nf(iCO)>0, 'SOEC의 CO/CO2 입구 유량이 양수여야 합니다.');
    nf_out=nf; nf_out(iCO)=nf(iCO)+n_rxn; nf_out(iCO2)=nf(iCO2)-n_rxn;
    no=zeros(size(nf)); no(iO2)=n_rxn/2;
    fuel_out=make_gas_stream(T,P,nf_out);
    oxygen_out=make_gas_stream(T,P,no);

    dG0=(g0_gas(gas,'CO2',T,p0)-g0_gas(gas,'CO',T,p0)-0.5*g0_gas(gas,'O2',T,p0))/1000;
    R=Ru/1000;                               % J/(mol K), dG0는 J/mol
    pCO=fuel_in.X(iCO)*P/p0;                 % stream 4의 무차원 분압
    pCO2=fuel_in.X(iCO2)*P/p0;
    pO2=oxygen_out.X(iO2)*P/p0;              % stream 12의 무차원 분압
    soec.E0=-dG0/(2*F);
    soec.E_rev=soec.E0+R*T/(2*F)*log(pCO*sqrt(pO2)/pCO2);
    soec.V=soec.E_rev+dV;
    soec.I=2*F*n_rxn*1000;                   % kmol/s를 mol/s로 변환하는 1000
    W=soec.I*soec.V;                         % 전기분해: 전력 투입 +
    dH=H_flow(fuel_out,gas)+H_flow(oxygen_out,gas)-H_flow(fuel_in,gas);
    Q=dH-W;
    soec.V_tn=dH/soec.I;                     % V<Vtn이면 추가 열이 필요
end

function [gas_out,carbon_out,Q,depo] = carbon_reactor(in,T_B,K_B,p0,gas,carbon)
% 탄소 반응기/완전 분리기 6 -> 7+10. 2CO -> C(s)+CO2가 xi kmol/s만큼 진행.
%   입구 CO=m, CO2=n, 총유량=N이면 출구는 CO=m-2xi, CO2=n+xi, 총유량=N-xi.
%   평형식 (n+xi)(N-xi)(p0/P)=K_B*(m-2xi)^2 를 xi에 대해 푼다.
%   A xi^2 - B xi + C = 0:
%      A=r+4K_B, B=r(N-n)+4K_B*m, C=K_B*m^2-r*n*N, r=p0/P.
%   물리적인 작은 양의 근 xi=2C/(B+sqrt(B^2-4AC)) (뺄셈 오차를 줄인 식).
%   Q=H7+H10-H6. 생성엔탈피가 포함되므로 반응열을 별도로 추가하지 않는다.
    iCO=speciesIndex(gas,'CO'); iCO2=speciesIndex(gas,'CO2');
    rates=in.moleFR*in.X; m=rates(iCO); n=rates(iCO2); N=in.moleFR;
    assert(abs(N-m-n)<=1e-10*max(1,N), '반응기 연료에는 CO/CO2만 허용됩니다.');
    r=p0/in.P; Aq=r+4*K_B; Bq=r*(N-n)+4*K_B*m; Cq=K_B*m^2-r*n*N;
    D=Bq^2-4*Aq*Cq;
    assert(Cq>0 && D>=0, '주어진 입구에서 물리적인 탄소 석출 해를 찾을 수 없습니다.');
    xi=2*Cq/(Bq+sqrt(D));
    assert(xi>0 && xi<m/2, '탄소 석출 진행도가 CO 공급량과 맞지 않습니다.');
    rates(iCO)=m-2*xi; rates(iCO2)=n+xi;
    gas_out=make_gas_stream(T_B,in.P,rates);
    carbon_out=make_carbon_stream(T_B,in.P,xi,numel(in.X));
    Q=H_flow(gas_out,gas)+H_flow(carbon_out,gas,carbon)-H_flow(in,gas);
    depo.xi=xi;
end

function validate_config(cfg)
% 잘못된 단위/범위를 초기에 확인. 지정 조건은 noon_config가 제공한다.
    names={'P_bar','P0_bar','T0_C','Tcell_C','TBch_C','nCO2_feed','X_soec', ...
        'eff_hex','f_link','dT_link','dV_loss','p0','Ru','F','LHV_C'};
    for k=1:numel(names)
        validateattributes(cfg.(names{k}),{'numeric'},{'real','finite','scalar'});
    end
    assert(cfg.P0_bar>0 && cfg.P_bar>=cfg.P0_bar, '시스템 압력은 주위 압력 이상이어야 합니다.');
    assert(cfg.nCO2_feed>0 && cfg.X_soec>0 && cfg.X_soec<1, '공급량>0, 0<X_soec<1이어야 합니다.');
    assert(cfg.eff_hex>=0 && cfg.eff_hex<=1 && cfg.f_link>=0 && cfg.f_link<=1, '열회수 비율은 0~1입니다.');
    assert(cfg.dT_link>=0 && cfg.dV_loss>=0 && cfg.p0==1e5 && cfg.Ru>0 && cfg.F>0 && cfg.LHV_C>0, ...
        '과제의 표준압력/상수/손실 조건을 확인하세요.');
    ts=[cfg.T0_C cfg.Tcell_C cfg.TBch_C]+273.15;
    assert(min(ts)>=200 && max(ts)<=3500 && all(ts(2:3)>ts(1)), '온도 범위를 확인하세요.');
end



%% 물성, 열교환 및 결과 표 함수 ========================================

function s = make_gas_stream(T, P, n)
% 성분별 몰유량 벡터 n (NSP x 1) [kmol/s]으로 기체 스트림을 구성한다.
    assert(iscolumn(n) && all(isfinite(n)) && all(n>=0) && sum(n)>0, '유효한 성분별 몰유량이 필요합니다.');
    s.T = T;                % [K]
    s.P = P;                % [Pa]
    s.X = n/sum(n);         % 몰분율 (gri30 화학종 순서)
    s.moleFR = sum(n);      % 전체 몰유량 [kmol/s]
    s.phase = 'gas';
end


function s = make_carbon_stream(T, P, nC, NSP)
% 고체 탄소 스트림. 기체 조성이 없으므로 X는 0 벡터.
    s.T = T;  s.P = P;  s.X = zeros(NSP, 1);  s.moleFR = nC;  s.phase = 'graphite';
end


function H = H_flow(s, gas, carbon)
% 스트림의 엔탈피 유량 H = mdot * h_mass [W]   (set 으로 상태를 맞추고 get 으로 꺼낸다)
%   Cantera 엔탈피는 생성엔탈피를 포함하므로 반응 엔탈피가 수지에 반영된다.
    if strcmp(s.phase, 'graphite')
        set(carbon, 'T', s.T, 'P', s.P);
        H = s.moleFR*meanMolecularWeight(carbon)*enthalpy_mass(carbon);
    else
        set(gas, 'T', s.T, 'P', s.P, 'X', s.X);
        H = s.moleFR*meanMolecularWeight(gas)*enthalpy_mass(gas);
    end
end


function T = T_from_H(H, s, gas)
% 에너지수지로 얻은 엔탈피 유량 H [W] -> 온도 [K]
%   X, P 는 그대로이고 h = H/mdot 이므로 (h, P, X) 로 상태가 정해진다.
    set(gas, 'T', s.T, 'P', s.P, 'X', s.X);          % 조성을 먼저 맞춘다
    mdot = s.moleFR*meanMolecularWeight(gas);          % [kg/s]
    set(gas, 'H', H/mdot, 'P', s.P);                   % (h [J/kg], P) 로 상태 결정
    % 큰 유량에서 HP 기본 수렴오차가 수지표에 남지 않도록 같은 상태를 정밀화한다.
    % 조성/압력 고정일 때 dh/dT=cp이므로 T_new=T-(h-h_target)/cp (최대 3회).
    for j=1:3
        dh=enthalpy_mass(gas)-H/mdot;
        if abs(mdot*dh)<1e-4, break; end
        set(gas,'T',temperature(gas)-dh/cp_mass(gas),'P',s.P);
    end
    T = temperature(gas);
end


function g = g0_gas(gas, name, T, p0)
% 순수 기체의 표준 몰 Gibbs 에너지 g°(T) [J/kmol] (1 bar 순수 성분 상태)
    set(gas, 'T', T, 'P', p0, 'X', [name ':1']);
    g = gibbs_mole(gas);
end


function g = g0_carbon(carbon, T, p0)
% 흑연의 표준 몰 Gibbs 에너지 g°(T) [J/kmol]
    set(carbon, 'T', T, 'P', p0);
    g = gibbs_mole(carbon);
end


%% =====================================================================
%  열교환기 및 열회수 함수
%  Q, W 는 수지 부호 [W]: 장치로 들어가면 +
%  =====================================================================

function [cold_out, hot_out, Q_transfer, hx] = HEX(cold_in, hot_in, eff, gas)
% 단열 향류 열교환기 (충전 HEX 1: 2, 7 -> 3, 8)
%   충전에서는 저온측 2번, 고온측 7번이므로 (cold, hot) 순서 = 번호 오름차순.
%   장치 경계의 Q = W = 0 (단열). Q_transfer 는 고온측 -> 저온측 내부 전달열 [W] (> 0).
%   그대로 : 양쪽 모두 moleFR, X, P      바뀜 : T 만
%   식     : Q_max = min( 고온측이 Tc,in 까지 식을 때 내놓는 열 ,
%                         저온측이 Th,in 까지 데워질 때 받는 열 )   (입구 엔탈피 기준)
%            Q = eff * Q_max,  H_c,out = H_c,in + Q,  H_h,out = H_h,in - Q  ->  (h, P, X) 로 출구 T
    assert(hot_in.T > cold_in.T, '열교환기: 고온측 입구가 저온측 입구보다 뜨거워야 합니다.');
    Hh_in = H_flow(hot_in, gas);
    Hc_in = H_flow(cold_in, gas);

    hot_at_Tc  = hot_in;   hot_at_Tc.T  = cold_in.T;
    cold_at_Th = cold_in;  cold_at_Th.T = hot_in.T;
    Qmax_h = Hh_in - H_flow(hot_at_Tc, gas);
    Qmax_c = H_flow(cold_at_Th, gas) - Hc_in;
    Qmax   = min(Qmax_h, Qmax_c);
    Q_transfer = eff*Qmax;

    hot_out  = hot_in;   hot_out.T  = T_from_H(Hh_in - Q_transfer, hot_in, gas);
    cold_out = cold_in;  cold_out.T = T_from_H(Hc_in + Q_transfer, cold_in, gas);

    % 열교환기 내부에서 고온측과 저온측의 온도차를 확인한다.
    %   저온측 입구 끝에서부터 누적 전달열 q 에 대해, 향류라 같은 위치에서 맞닿는 두 유체 온도를 비교
    Np = 20;  dT = zeros(Np + 1, 1);
    for j = 0:Np
        q = Q_transfer*j/Np;
        Tc = T_from_H(Hc_in + q, cold_in, gas);
        Th = T_from_H(Hh_in - Q_transfer + q, hot_in, gas);
        dT(j + 1) = Th - Tc;
    end

    hx.name = "";  hx.Q = Q_transfer;  hx.Qmax = Qmax;  hx.dTmin = min(dT);
    hx.Th_in = hot_in.T;  hx.Th_out = hot_out.T;  hx.Tc_in = cold_in.T;  hx.Tc_out = cold_out.T;
    if Qmax_c <= Qmax_h, hx.limit = "저온"; else, hx.limit = "고온"; end
end


function [units, link] = thermal_link(units, iCell, iRx, cfg)
% 열회수 조건
%   (1) 음(-)의 열부하 장치(donor) -> 양(+)의 열부하 장치(receiver) 로만 전달
%   (2) donor 온도가 receiver 보다 dT_link 이상 높을 때만
%   (3) Q_link = min(f_link x |Q_donor|, Q_receiver)
%   (4) 남은 양(+)의 열부하는 전부 전기 저항 가열 (효율 100 %)
%   (5) 남은 음(-)의 열부하는 전부 방출
    Qc = units(iCell).Q;  Tc = units(iCell).T;
    Qr = units(iRx).Q;    Tr = units(iRx).T;
    link = struct('Q', 0, 'from', 'none', 'to', 'none');
    dQ = zeros(numel(units), 1);                  % link 로 받은 열(+) / 내준 열(-)
    tol = 1e-9;
    if Qc < 0 && Qr > 0 && (Tc - Tr) >= cfg.dT_link - tol
        link.Q = min(cfg.f_link*(-Qc), Qr);
        link.from = char(units(iCell).name);  link.to = char(units(iRx).name);
        dQ(iCell) = -link.Q;  dQ(iRx) = link.Q;
    elseif Qr < 0 && Qc > 0 && (Tr - Tc) >= cfg.dT_link - tol
        link.Q = min(cfg.f_link*(-Qr), Qc);
        link.from = char(units(iRx).name);  link.to = char(units(iCell).name);
        dQ(iRx) = -link.Q;  dQ(iCell) = link.Q;
    end
    for u = 1:numel(units)
        units(u).Qlink = dQ(u);
        units(u).Qel   = max(units(u).Q, 0)  - max(dQ(u), 0);    % 전기 가열 [W]
        units(u).Qrej  = max(-units(u).Q, 0) - max(-dQ(u), 0);   % 방출열 [W]
    end
end


function tab = stream_table(st, nums, desc, gas, carbon, idx)
% 스트림별 온도, 압력, 몰유량, 질량유량 및 조성 표.
    MWgas = molecularWeights(gas);                % [kg/kmol], NSP x 1
    nr = numel(nums);
    No = nums(:);  Desc = desc(nums);
    T_C = zeros(nr, 1); P_bar = zeros(nr, 1); n_kmol_s = zeros(nr, 1); m_kg_s = zeros(nr, 1);
    x_CO = zeros(nr, 1); x_CO2 = zeros(nr, 1); x_O2 = zeros(nr, 1); x_N2 = zeros(nr, 1); x_C = zeros(nr, 1);
    for k = 1:nr
        s = st{nums(k)};
        T_C(k) = s.T - 273.15;  P_bar(k) = s.P/1e5;  n_kmol_s(k) = s.moleFR;
        if strcmp(s.phase, 'graphite')
            m_kg_s(k) = s.moleFR*meanMolecularWeight(carbon);
            x_C(k) = 1;
        else
            m_kg_s(k) = s.moleFR*(MWgas'*s.X);
            x_CO(k) = s.X(idx(1)); x_CO2(k) = s.X(idx(2)); x_O2(k) = s.X(idx(3)); x_N2(k) = s.X(idx(4));
        end
    end
    tab = table(No, Desc, T_C, P_bar, n_kmol_s, m_kg_s, x_CO, x_CO2, x_O2, x_N2, x_C);
end


function a = atom_flow(s, gas)
% 스트림의 C, O, N 원자 유량 [kmol/s]  (Cantera nAtoms 로 화학종별 원자 수를 읽는다)
    if strcmp(s.phase, 'graphite')
        a = [s.moleFR; 0; 0];  return
    end
    eC = elementIndex(gas, 'C');  eO = elementIndex(gas, 'O');  eN = elementIndex(gas, 'N');
    n = s.moleFR*s.X;
    a = zeros(3, 1);
    for k = find(n' ~= 0)
        a = a + n(k)*[nAtoms(gas, k, eC); nAtoms(gas, k, eO); nAtoms(gas, k, eN)];
    end
end


function tab = balance_table(st, U, gas, carbon)
% 과제 (a) 장치별 / 전체 수지 잔차 (수지 부호)
%   원소 잔차   = sum(원자 유량 in) - sum(원자 유량 out)   [kmol/s]
%   에너지 잔차 = sum(H_in) + Q + W - sum(H_out)            [W]
    nu = size(U, 1);
    Unit = strings(nu, 1);  Q_W = zeros(nu, 1);  W_W = zeros(nu, 1);
    res_C = zeros(nu, 1);  res_O = zeros(nu, 1);  res_N = zeros(nu, 1);  res_E_W = zeros(nu, 1);
    for u = 1:nu
        Unit(u) = U{u, 1};
        atoms = zeros(3, 1);  Hsum = 0;
        for k = U{u, 2}
            atoms = atoms + atom_flow(st{k}, gas);   Hsum = Hsum + H_flow(st{k}, gas, carbon);
        end
        for k = U{u, 3}
            atoms = atoms - atom_flow(st{k}, gas);   Hsum = Hsum - H_flow(st{k}, gas, carbon);
        end
        Q_W(u) = U{u, 4};  W_W(u) = U{u, 5};
        res_C(u) = atoms(1);  res_O(u) = atoms(2);  res_N(u) = atoms(3);
        res_E_W(u) = Hsum + Q_W(u) + W_W(u);
    end
    tab = table(Unit, Q_W, W_W, res_C, res_O, res_N, res_E_W);
end


function h = hex_fields(hx)
% main.m에서 [ch.hex; dis.hex]로 결합할 수 있도록 열교환기 필드 순서를 고정한다.
    h = struct('name', hx.name, 'Q', hx.Q, 'Qmax', hx.Qmax, 'dTmin', hx.dTmin, ...
               'Th_in', hx.Th_in, 'Th_out', hx.Th_out, 'Tc_in', hx.Tc_in, 'Tc_out', hx.Tc_out);
end

%% =====================================================================
%  선택 실행: 압력·온도 변화 및 개선안 비교 결과 저장
%  =====================================================================
function base = charging_report(projectRoot)
% baseline 및 압력/셀 온도 조건마다 (a)~(c)를 다시 계산한다. 다른 조건은 cfg 기본값 유지.
% 비교 조건 자체는 PDF (d),(e), 개선안은 (f)의 설계 제안이며 기본 조건과 구분한다.
    outdir=fullfile(projectRoot,'results','charging_analysis');
    if ~isfolder(outdir), mkdir(outdir); end
    conditions=[5 850;1 850;2 850;10 850;5 750;5 800;5 900];
    tags=["base";"P1";"P2";"P10";"T750";"T800";"T900"];
    rows=cell(size(conditions,1),1);
    for j=1:size(conditions,1)
        cfg=noon_config('P_bar',conditions(j,1),'Tcell_C',conditions(j,2));
        r=run_charging_analysis(cfg,[]);
        rows{j}=result_row(r,tags(j));
        save_case(r,outdir,tags(j));
        if j==1, base=r; end
    end
    summary=vertcat(rows{:});
    pressure=summary([2 3 1 4],:); temperatureCases=summary([5 6 1 7],:);
    writetable(summary,fullfile(outdir,'summary.csv'));
    writetable(pressure,fullfile(outdir,'pressure_sweep.csv'));
    writetable(temperatureCases,fullfile(outdir,'temperature_sweep.csv'));

    % 개선 (f): 한 번에 하나 변경하고, 마지막에 조합도 확인한다.
    % 반응기 870 C는 셀 850 C보다 20 K 높아 thermal link 가능. 평형/유량도 반드시 재계산.
    % 이상화된 모델의 비교이며 실제 장치의 반응속도/재료/비용 타당성까지 입증한 것은 아니다.
    configs={noon_config('eff_hex',0.95),noon_config('TBch_C',870), ...
             noon_config('eff_hex',0.95,'TBch_C',870)};
    labels=["HEX_0.95";"Reactor_870C";"Combined"];
    improvedRows=cell(4,1); improvedRows{1}=result_row(base,"base");
    for j=1:numel(configs)
        r=run_charging_analysis(configs{j},[]);
        improvedRows{j+1}=result_row(r,labels(j));
        save_case(r,outdir,labels(j));
    end
    improvements=vertcat(improvedRows{:});
    writetable(improvements,fullfile(outdir,'improvement_comparison.csv'));
    make_plot(pressure,'P_bar','Pressure [bar]',fullfile(outdir,'pressure_sweep.png'));
    make_plot(temperatureCases,'Tcell_C','Cell temperature [degC]',fullfile(outdir,'temperature_sweep.png'));
    fprintf('\n[revV4 charging: (a)-(e)]\n'); disp(summary);
    fprintf('[(f) 충전 개선안 비교]\n'); disp(improvements);
    fprintf('CSV/PNG 저장: %s\n',outdir);
    fprintf('전압 기준은 모든 조건에서 stream 4/12입니다. 전체 왕복 효율은 팀 main으로 계산하세요.\n');
end

function save_case(r,outdir,label)
    folder=fullfile(outdir,label);
    if ~isfolder(folder), mkdir(folder); end
    writetable(r.streams,fullfile(folder,'streams.csv'));
    writetable(r.streams_detail,fullfile(folder,'streams_detail.csv'));
    writetable(r.balance,fullfile(folder,'balances.csv'));
    writetable(r.heat,fullfile(folder,'heat_duties.csv'));
    writetable(result_row(r,label),fullfile(folder,'performance.csv'));
    h=r.hex;
    hexTable=table(h.Q/1e6,h.Qmax/1e6,h.Th_in-273.15,h.Th_out-273.15, ...
        h.Tc_in-273.15,h.Tc_out-273.15,h.dTmin, ...
        'VariableNames',{'Q_MW','Qmax_MW','HotIn_C','HotOut_C','ColdIn_C','ColdOut_C','MinDT_K'});
    writetable(hexTable,fullfile(folder,'heat_exchanger.csv'));
end

function row=result_row(r,label)
    s.Case=string(label); s.P_bar=r.cfg.P_bar; s.Tcell_C=r.cfg.Tcell_C;
    s.TBch_C=r.cfg.TBch_C; s.eff_hex=r.cfg.eff_hex;
    s.K_B=r.eq.K_B; s.yCO7=r.eq.yCO; s.Recycle_kmol_s=r.eq.n_recycle;
    s.CellIn_kmol_s=r.eq.n_cell_in; s.Erev_V=r.cell.E_rev; s.Vch_V=r.cell.V;
    s.Current_A=r.cell.I; s.CellPower_MW=r.cell.W/1e6;
    s.ElectricHeat_MW=r.Qel_tot/1e6; s.Pin_MW=r.P_in/1e6;
    s.ChargeEfficiency_pct=100*r.eta_ch;
    s.HEX_MW=r.hex.Q/1e6; s.ThermalLink_MW=r.link.Q/1e6; s.RejectedHeat_MW=r.Qrej_tot/1e6;
    s.MaxAtomResidual_kmol_s=r.residuals.max_unit_atom_kmol_s;
    s.MaxEnergyResidual_W=r.residuals.max_unit_energy_W;
    s.Equilibrium_lnK=r.residuals.equilibrium_lnK; s.LoopResidual_kmol_s=r.residuals.loop_kmol_s;
    s.VoltageFuelStream=r.cell.fuel_voltage_stream; s.VoltageOxygenStream=r.cell.oxygen_voltage_stream;
    row=struct2table(s);
end

function make_plot(t,xname,xlabelText,filename)
    fig=figure('Visible','off'); tiledlayout(2,3);
    names={'yCO7','CellIn_kmol_s','Vch_V','ElectricHeat_MW','Pin_MW','ChargeEfficiency_pct'};
    labels={'Reactor outlet CO fraction','Cell inlet [kmol/s]','Cell voltage [V]', ...
        'Electrical heating [MW]','Charging input [MW]','Charging efficiency [%]'};
    for j=1:numel(names)
        nexttile; plot(t.(xname),t.(names{j}),'o-'); grid on;
        xlabel(xlabelText); ylabel(labels{j});
    end
    exportgraphics(fig,filename,'Resolution',180); close(fig);
end
