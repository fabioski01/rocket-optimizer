function traj = flightModel(phi,n_st,n_e,M_prop,M_str,kick_time,kick_angle)
% FLIGHTMODEL Ascent of the designed rocket.
% Jan Canet, Fabio Meloni
%
% Vectors are ordered [last stage ... 1st stage].
%   M_prop  propellant mass of each stage [kg]
%   M_str   [fairing, structural mass of each stage] [kg]

parameters;

eng_sl = engine(21,0.0094); % Sea level engine (1st stage)
eng_vac = engine(116,0);    % Vacuum engine (upper stages)

for i = n_st:-1:1
    if i == n_st
        eng = eng_sl;  n_eng = n_e;
    else
        eng = eng_vac; n_eng = 1;
    end
    s.F_vac = n_eng*eng.F_vac;
    s.Ae = n_eng*eng.Ae;
    s.m_dot = n_eng*eng.m_dot;
    s.m_prop = M_prop(i);
    s.m_drop = M_str(i+1);
    s.S = pi*(max([phi(1:i), phi_pl])/2)^2; % Largest cross-section still attached, fairing included
    stages(n_st-i+1) = s;
end

m0 = sum(M_prop) + sum(M_str) + M_pl;       % Lift-off mass [kg]
traj = ascent(stages,m0,kick_time,kick_angle,v_rot);
traj.Ae = [eng_vac.Ae, eng_sl.Ae];          % Exit area of one engine [m^2]

end
