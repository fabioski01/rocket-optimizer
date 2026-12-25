function eng = engine(Ae_At,pa_pc)
% ENGINE Rocket engine performance, from ideal nozzle theory and an efficiency, for a given exit to throat area ratio.
% The throat is sized so that the engine gives thrust_1e at the ambient to
% chamber pressure ratio pa_pc (0 for an engine that works in vacuum).

parameters;

gamma = 1.1488;         % Heat capacity ratio of the combustion gases
Pc = 10.8e6;            % Chamber pressure [Pa]
Tc = 3655.73;           % Chamber temperature [K]
Rg = 8.314472/(22.686/1000); % Gas constant of the combustion gases [J/kgK]

% Exit Mach number. The area ratio has a subsonic and a supersonic solution:
% the bracket selects the supersonic one.
c1 = (2/(gamma+1))^(0.5*(gamma+1)/(gamma-1));
area_ratio = @(M) c1/M*(1+(gamma-1)/2*M^2)^(0.5*(gamma+1)/(gamma-1)) - Ae_At;
Me = fzero(area_ratio,[1.01 30]);

mfp = @(M) sqrt(gamma)*M/(1+(gamma-1)/2*M^2)^(0.5*(gamma+1)/(gamma-1));
CF_vac = eta_eng*c1*(gamma*Me+1/Me)/sqrt(1+(gamma-1)/2*Me^2);

eng.Ae_At = mfp(1)/mfp(Me);                     % Area ratio
eng.At = thrust_1e/(Pc*(CF_vac-pa_pc*eng.Ae_At)); % Throat area [m^2]
eng.Ae = eng.At*eng.Ae_At;                      % Exit area [m^2]
eng.m_dot = mfp(1)*Pc*eng.At/sqrt(Rg*Tc);       % Mass flow rate [kg/s]
eng.F_vac = CF_vac*Pc*eng.At;                   % Vacuum thrust [N]
eng.Isp_vac = eng.F_vac/(eng.m_dot*g0);  % Vacuum specific impulse [s]

end
