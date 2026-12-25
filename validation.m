% Compare the models with real rockets.
%
% 1) Flight: Gemini IV, with the masses, thrusts and burn times NASA measured.
%    Source: Gemini Program Mission Report, Gemini IV, MSC-G-R-65-3 (1965).
% 2) Flight: payload that an expendable Falcon 9 can bring to orbit.
%    Sources: spacex.com/vehicles/falcon-9 and wevolver.com (Falcon 9 v1.2).
%    The fairing mass of 1.9 t is an estimate.
% 3) Mass: empty mass of the stages of Falcon 9 and Gemini-Titan.
clc, clear, close all
parameters;
lb = 0.45359237; lbf = 4.4482216; ft = 0.3048; p_sl = 101325;

%% 1) Gemini IV
t_1 = 152.43; t_2 = 181.32;             % Burn times [s]
m0 = 336000*lb;                         % Mass at lift-off [kg]
s1.F_vac = 2138e3;                      % Gives the measured average thrust of 467,870 lbf during the flight
s1.Ae = (s1.F_vac-442433*lbf)/p_sl;     % From the measured thrust at sea level
s1.m_prop = (336000-85000)*lb;
s1.m_dot = s1.m_prop/t_1;
s1.m_drop = (85000-73400)*lb;
s1.S = pi*(10*ft/2)^2;
s2 = s1;
s2.F_vac = 103103*lbf; s2.Ae = 0;       % Fires only in vacuum
s2.m_prop = (73400-13300)*lb;
s2.m_dot = s2.m_prop/t_2;
s2.m_drop = 0;
v_rot_gemini = 395;                     % Launch azimuth of 72 deg [m/s]

fly = @(kick) ascent([s1 s2],m0,10,kick,v_rot_gemini);
kick = levelKick(fly);
traj = fly(kick);

i_1 = find(traj.stage==1,1,'last');
model = [traj.y(1,i_1)/1e3, traj.v_inertial(i_1), traj.y(1,end)/1e3, traj.v_end, traj.q_max/1e3];
real_ = [214450*ft/1e3, 9847*ft, 531202*ft/1e3, 25659*ft, 726*lbf/ft^2/1e3];
names = {'1st stage cutoff: altitude [km]','1st stage cutoff: velocity [m/s]', ...
    'Orbit insertion: altitude [km]','Orbit insertion: velocity [m/s]','Peak dynamic pressure [kPa]'};
fprintf('\nGEMINI IV (kick of %.2f deg)\n%-34s %8s %8s %8s\n',rad2deg(kick),'','Flight','Model','Error')
for i = 1:length(names)
    fprintf('%-34s %8.1f %8.1f %+7.0f%%\n',names{i},real_(i),model(i),100*(model(i)/real_(i)-1))
end

%% 2) Falcon 9 payload
f1.F_vac = 8227e3; f1.Ae = (8227e3-7607e3)/p_sl; f1.m_prop = 395700;
f1.m_dot = f1.F_vac/(311*g0); f1.m_drop = 25600; f1.S = pi*2.6^2;
f2 = f1;
f2.F_vac = 981e3; f2.Ae = 0; f2.m_dot = f2.F_vac/(348*g0);
fairing = 1900;
% The fairing is dropped 195 s after lift-off, so the second burn has two parts
f2.m_prop = f2.m_dot*(195-f1.m_prop/f1.m_dot); f2.m_drop = fairing;
f3 = f2; f3.m_prop = 92670-f2.m_prop; f3.m_drop = 0;
no_payload = f1.m_prop + f1.m_drop + 92670 + 3900 + fairing;

% Largest payload that still arrives at circular orbit velocity, with and without
% the rotation of the Earth
for v = [v_rot, 0]
    lo = 10e3; hi = 35e3;
    for i = 1:12
        payload = (lo+hi)/2;
        fly = @(kick) ascent([f1 f2 f3],no_payload+payload,10,kick,v);
        traj_f = fly(levelKick(fly));
        v_circ = sqrt(gravity(traj_f.h_end)*(6371e3+traj_f.h_end));
        if traj_f.v_end > v_circ, lo = payload; else, hi = payload; end
    end
    fprintf('\nFALCON 9, launch site moving at %.0f m/s: payload %.1f t to %.0f km (published: 22.8 t to low Earth orbit)', ...
        v,payload/1e3,traj_f.h_end/1e3)
end

%% 3) Empty mass of real stages
% Diameter [m], length [m], wall [m], engines [kg], propellant [kg], real empty mass [kg].
% Walls are estimates. The Titan masses are those at burnout, with leftover propellant.
stages = {'Falcon 9 v1.1, 1st stage', 3.66, 47.7, 0.0047, 9*470, 395700, 23100;
          'Falcon 9 v1.2, 2nd stage', 3.66, 13.8, 0.0047,   490,  92670,  3900;
          'Gemini-Titan, 1st stage',  3.05, 21.6, 0.003,   1678, (336000-85000)*lb, (85000-73400)*lb;
          'Gemini-Titan, 2nd stage',  3.05,  5.8, 0.003,    565, (73400-13300)*lb, (13300-7879)*lb};
fprintf('\n\n%-34s %8s %8s %8s\n','EMPTY MASS [t]','Real','Model','Error')
for i = 1:size(stages,1)
    [D,Len,wall,m_eng,m_p,m_real] = stages{i,2:7};
    m_model = rho*pi*(D-wall)*wall*Len + m_eng + M_fix + k_prop*m_p;
    fprintf('%-34s %8.1f %8.1f %+7.0f%%\n',stages{i,1},m_real/1e3,m_model/1e3,100*(m_model/m_real-1))
end

%% Plot
if ~exist('figures','dir'), mkdir('figures'); end
fig = figure('visible','off','color','w','position',[100 100 1000 380]);
blue = [0.16 0.47 0.84]; red = [0.76 0.25 0.05];
t_real = [t_1, 333.75];
data = {traj.y(1,:)/1e3, traj.v_inertial/1e3}; points = {real_([1 3]), real_([2 4])/1e3};
labels = {'Altitude [km]','Inertial velocity [km/s]'};
for k = 1:2
    subplot(1,2,k); hold on; grid on
    plot(traj.t,data{k},'color',blue,'linewidth',2)
    plot(t_real,points{k},'o','color',red,'markerfacecolor',red,'markersize',8)
    xlabel('Time [s]'); ylabel(labels{k}); xlim([0 350])
end
legend({'Model','Gemini IV, measured'},'Location','northwest')
print(fig,'figures/validation.png','-dpng','-r130'); close(fig)
