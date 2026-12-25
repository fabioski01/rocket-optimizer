% Check the rocket found by main.m. Run it right after main.m.
% The reference mass was obtained with Octave.
reference = 13142; % Structural mass with 2 stages and 5 engines [kg]

m = structural_mass(phi,th,L,n_st,n_e);
violation = max([g, abs(h)]);
assert(violation < 1e-3, 'A constraint is violated by %.1e', violation)
assert(abs(m/reference-1) < 0.01, 'Structural mass is %.0f kg instead of about %.0f kg', m, reference)
fprintf('Check passed: %.0f kg, largest violation %.1e\n', m, violation)
