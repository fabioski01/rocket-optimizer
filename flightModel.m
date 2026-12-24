function traj = flightModel(phi,n_st,n_e,M_prop,M_str,kick_time,kick_angle)
% FLIGHTMODEL Ascent with a gravity turn, from lift-off to the last burnout.
% Jan Canet, Fabio Meloni
%
% The rocket climbs vertically until kick_time [s], tilts by kick_angle [rad]
% and then follows a gravity turn. Vectors are ordered [last stage ... 1st stage].
%   M_prop  propellant mass of each stage [kg]
%   M_str   [fairing, structural mass of each stage] [kg]
%
% A fixed number of integration steps keeps the result a smooth function of the
% inputs, which the optimizer needs to compute gradients.

parameters;

eng_sl = engine(21,0.0094); % Sea level engine (1st stage)
eng_vac = engine(116,0);    % Vacuum engine (upper stages)

m = sum(M_prop) + sum(M_str) + M_pl;    % Lift-off mass [kg]
y = [0.001; 0.001; deg2rad(90)];        % Altitude [m], velocity [m/s], flight path angle [rad]
t = 0;
traj.t = []; traj.y = zeros(3,0); traj.stage = [];

for i = n_st:-1:1
    if i == n_st
        eng = eng_sl;  n_eng = n_e;
    else
        eng = eng_vac; n_eng = 1;
    end
    S = pi*(max([phi(1:i), phi_pl])/2)^2;   % Largest cross-section still attached, fairing included [m^2]
    t_burn = M_prop(i)/(eng.m_dot*n_eng);   % Burn time of this stage [s]

    if i == n_st
        % The burn is split at the kick, but the mass keeps decreasing through it
        [ta,ya] = rk4(@(t,y) Fsyst(t,y,m,eng,n_eng,S),[0 kick_time],y,40);
        y = ya(:,end); y(3) = y(3) - kick_angle;
        [tb,yb] = rk4(@(t,y) Fsyst(t,y,m,eng,n_eng,S),[kick_time t_burn],y,120);
        ts = [ta tb]; ys = [ya yb];
    else
        [ts,ys] = rk4(@(t,y) Fsyst(t,y,m,eng,n_eng,S),[0 t_burn],y,120);
    end

    traj.t = [traj.t, t+ts];
    traj.y = [traj.y, ys];
    traj.stage = [traj.stage, (n_st-i+1)*ones(size(ts))];
    y = ys(:,end);
    t = t + t_burn;
    m = m - M_prop(i) - M_str(i+1);         % Drop the empty stage
end

traj.h_end = y(1);
traj.v_end = y(2);
traj.gamma_end = y(3);
traj.Ae = [eng_vac.Ae, eng_sl.Ae];

rho_ext = zeros(size(traj.t));
for k = 1:length(traj.t)
    [~,rho_ext(k)] = Compute_P_rho_Text(max(traj.y(1,k),0));
end
traj.q = 0.5*rho_ext.*traj.y(2,:).^2;       % Dynamic pressure [Pa]
traj.q_max = max(traj.q);

end

function [t,y] = rk4(f,tspan,y0,n)
% Fixed step 4th order Runge-Kutta
t = linspace(tspan(1),tspan(2),n+1);
dt = (tspan(2)-tspan(1))/n;
y = zeros(length(y0),n+1);
y(:,1) = y0;
for k = 1:n
    k1 = f(t(k),y(:,k));
    k2 = f(t(k)+dt/2,y(:,k)+dt/2*k1);
    k3 = f(t(k)+dt/2,y(:,k)+dt/2*k2);
    k4 = f(t(k)+dt,y(:,k)+dt*k3);
    y(:,k+1) = y(:,k) + dt/6*(k1+2*k2+2*k3+k4);
end
end
