function traj = ascent(stages,m0,kick_time,kick_angle,v_rot)
% ASCENT Flight from lift-off to the last burnout.
%
% The rocket climbs vertically until kick_time [s], tilts by kick_angle [rad]
% and then follows a gravity turn. The rotation of the Earth is included by adding
% the velocity of the launch site, v_rot [m/s], to the final horizontal velocity.
%
%   m0      lift-off mass [kg]
%   stages  struct array in order of flight, with fields
%     F_vac   thrust in vacuum, all engines [N]
%     Ae      nozzle exit area, all engines [m^2]
%     m_dot   mass flow rate, all engines [kg/s]
%     m_prop  propellant mass [kg]
%     m_drop  mass dropped after the burn [kg]
%     S       aerodynamic reference area [m^2]
%
% A fixed number of integration steps keeps the result a smooth function of the
% inputs, which the optimizer needs to compute gradients.

m = m0;
y = [0.001; 0.001; deg2rad(90)];        % Altitude [m], velocity [m/s], flight path angle [rad]
t = 0;
traj.t = []; traj.y = zeros(3,0); traj.stage = [];

for i = 1:length(stages)
    f = @(t,y) Fsyst(t,y,m,stages(i));
    t_burn = stages(i).m_prop/stages(i).m_dot;

    if i == 1
        % The burn is split at the kick, but the mass keeps decreasing through it
        [ta,ya] = rk4(f,[0 kick_time],y,40);
        y = ya(:,end); y(3) = y(3) - kick_angle;
        [tb,yb] = rk4(f,[kick_time t_burn],y,120);
        ts = [ta tb]; ys = [ya yb];
    else
        [ts,ys] = rk4(f,[0 t_burn],y,120);
    end

    traj.t = [traj.t, t+ts];
    traj.y = [traj.y, ys];
    traj.stage = [traj.stage, i*ones(size(ts))];
    y = ys(:,end);
    t = t + t_burn;
    traj.cutoff(:,i) = [t; y];          % Time and state at the end of each burn
    m = m - stages(i).m_prop - stages(i).m_drop;
end

% Velocity and flight path angle seen by an observer who doesn't rotate with the Earth
v_hor = traj.y(2,:).*cos(traj.y(3,:)) + v_rot;
v_ver = traj.y(2,:).*sin(traj.y(3,:));
traj.v_inertial = sqrt(v_hor.^2+v_ver.^2);
traj.gamma_inertial = atan2(v_ver,v_hor);

traj.h_end = y(1);
traj.v_end = traj.v_inertial(end);
traj.gamma_end = y(3);

rho_ext = zeros(size(traj.t));
for k = 1:length(traj.t)
    [~,rho_ext(k)] = Compute_P_rho_Text(max(traj.y(1,k),0));
end
traj.q = 0.5*rho_ext.*traj.y(2,:).^2;   % Dynamic pressure [Pa]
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
