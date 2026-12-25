% Find the lightest rocket that brings the payload to orbit.
% Payload, target orbit, engines and material are set in parameters.m.
% Vectors are ordered [2nd stage, 1st stage].
clc, clear, close all

n_st = 2;                       % Number of stages
n_e = 5;                        % Number of engines in the 1st stage

% Starting design. With a different number of stages or engines, start from a rocket
% that can take off and stay in the air, or the optimizer has no useful gradients.
phi = [4.6, 4.8];               % Stage diameter [m]
th = [0.0035, 0.0045];          % Wall thickness [m]
L = [11.5, 14];                 % Stage length [m]
kick_time = 10;                 % Start of the gravity turn [s]
kick_angle = deg2rad(3);        % Kick angle, only a first guess [rad]

x = optimizeRocket([phi, th, L, kick_time, kick_angle],n_st,n_e);

[phi,th,L,kick_time,kick_angle] = unpack(x,n_st);
[g,h,res] = constraints(phi,th,L,n_st,n_e,kick_time,kick_angle);

fprintf('\nStructural mass:   %.0f kg\n',structural_mass(phi,th,L,n_st,n_e))
fprintf('Lift-off mass:     %.1f t\n',res.M_0/1e3)
fprintf('Propellant [t]:    %s\n',mat2str(res.M_prop/1e3,4))
fprintf('Diameter [m]:      %s\n',mat2str(phi,3))
fprintf('Thickness [mm]:    %s\n',mat2str(th*1e3,3))
fprintf('Length [m]:        %s\n',mat2str(L,3))
fprintf('Kick:              %.2f deg at %.1f s\n',rad2deg(kick_angle),kick_time)
fprintf('Final altitude:    %.1f km\n',res.traj.h_end/1e3)
fprintf('Final velocity:    %.0f m/s\n',res.traj.v_end)
fprintf('Final path angle:  %.3f deg\n',rad2deg(res.traj.gamma_end))
fprintf('Largest violation: %.1e\n',max([g, abs(h)]))

plotRocket(phi,th,L,n_st,n_e,kick_time,kick_angle,'figures')
