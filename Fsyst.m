function Z = Fsyst(t,y,m0,stage)
% FSYST Equations of motion of a point mass over a spherical Earth, with
% thrust along the velocity (gravity turn).
%   t      time since the start of the stage burn [s]
%   y      [altitude [m]; velocity relative to the ground [m/s]; flight path angle [rad]]
%   m0     mass at the start of the stage burn [kg]
%   stage  stage data, see ascent.m

Rt = 6371e3; % Radius of the Earth [m]

m = m0 - stage.m_dot*t;

% The optimizer may try rockets that stall or fall back to the ground. Limiting the
% altitude and velocity used here keeps the equations finite in those cases.
alt = max(y(1),0);
v = max(y(2),1);

[Pa,rho_ext,Text] = Compute_P_rho_Text(alt);
M = v/sqrt(1.4*287*Text);    % Flight Mach number, in air
Cd = ComputeCd(M);
g = gravity(alt);

thrust = stage.F_vac - Pa*stage.Ae;
drag = 0.5*rho_ext*v^2*stage.S*Cd;

Z = [y(2)*sin(y(3));
     (thrust - drag)/m - g*sin(y(3));
     -(g/v - v/(Rt+alt))*cos(y(3))];

end
