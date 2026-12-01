function C = run_roundtrip(cfg)
% RUN_ROUNDTRIP  충전 + 방전을 같은 조건으로 풀고 효율과 손실 내역을 계산한다   (팀원 3, 과제 c, f)
%
%   C = run_roundtrip(cfg)      cfg = noon_config(...)
%   C.ch, C.dis   : run_charging_analysis / run_discharging_analysis 결과
%   C.t_ratio     : t_dis / t_ch   (N_C,stored = N_C,consumed 가 되도록 맞춘 운전 시간 비)
%   C.eta_ch, C.eta_dis, C.eta_RT, C.eta_RT_energy (= E_out/E_in 직접 계산, eta_RT 와 같아야 함)
%   C.loss        : 손실 내역표 (탄소 1 kmol 기준 [MJ/kmol-C], 충전 입력 대비 [%])
%   C.closure     : 사이클 에너지 닫힘 잔차 [J/kmol-C]  (0 이어야 함)
%
% 과제 (c)  eta_ch = N_C LHV_C / E_in,   eta_dis = E_out / (N_C LHV_C),   eta_RT = E_out / E_in = eta_ch eta_dis

    ch  = run_charging_analysis(cfg);         % Stream 1~13
    dis = run_discharging_analysis(cfg);      % Stream 14~29
    check_mode_result(ch,  'charging');       % 연결 지점(이름, 단위, 부호) 검사 (verification 폴더)
    check_mode_result(dis, 'discharging');

    % 운전 시간 맞추기: N_C = nC_ch t_ch = nC_dis t_dis  ->  t_dis/t_ch = nC_ch/nC_dis  (기준: 1)
    t_ratio = ch.nC/dis.nC;

    % 탄소 1 kmol 당 전기 에너지 [J/kmol-C]  (같은 N_C 로 맞추면 시간이 약분된다)
    e_in  = ch.P_in/ch.nC;                    % E_in  / N_C
    e_out = dis.P_out/dis.nC;                 % E_out / N_C
    eta_ch  = cfg.LHV_C/e_in;
    eta_dis = e_out/cfg.LHV_C;
    eta_RT  = eta_ch*eta_dis;
    eta_RT_energy = (dis.P_out*t_ratio)/ch.P_in;      % E_out/E_in = (P_out t_dis)/(P_in t_ch)

    % 손실 내역 (과제 f: 어디서 잃는가)
    %   사이클 전체 에너지수지: 들어온 전기 - 나간 전기 = 방출열(충전 + 방전) + 배기(29) 현열
    %   탄소, CO2 는 25 degC 로 돌아오므로 사이클을 한 바퀴 돌면 화학 에너지 변화는 0 이다.
    Item = [[ch.units.name]'; [dis.units.name]'; "Exhaust (stream 29) sensible heat"];
    Mode = [repmat("charging", numel(ch.units), 1); repmat("discharging", numel(dis.units) + 1, 1)];
    q    = [[ch.units.Qrej]'/ch.nC; [dis.units.Qrej]'/dis.nC; dis.Q_exhaust/dis.nC];   % [J/kmol-C]
    keep = q > 0;                                     % 방출이 있는 항목만
    Item = Item(keep);  Mode = Mode(keep);  q = q(keep);
    Loss_MJ_per_kmolC = q*1e-6;
    Share_of_Ein_pct  = 100*q/e_in;                   % 충전 입력 전기 대비 [%]
    loss = sortrows(table(Item, Mode, Loss_MJ_per_kmolC, Share_of_Ein_pct), 'Loss_MJ_per_kmolC', 'descend');

    C.cfg = cfg;  C.ch = ch;  C.dis = dis;  C.t_ratio = t_ratio;
    C.e_in = e_in;  C.e_out = e_out;
    C.eta_ch = eta_ch;  C.eta_dis = eta_dis;  C.eta_RT = eta_RT;  C.eta_RT_energy = eta_RT_energy;
    C.loss = loss;
    C.closure = e_in - e_out - sum(q);                % [J/kmol-C]
end
