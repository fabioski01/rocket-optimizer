function gfd_mass(phi,th,L,n_st,n_e)

% Use of logarithmic sensitivities?
% Complex perturbations needed?

% Define constant parameters
parameters;

% Analytical sensitivity values (used as reference)
dM_dphi = rho*L.*pi.*th; dM_dphi(1) = dM_dphi(1) + 1/32*pi*L_pl*th_pl*rho;
dM_dth = rho*L.*pi.*(phi-2*th);
dM_dL = rho*pi*((phi/2).^2 -(phi/2-th).^2);

% Contribution of the mass that depends on the propellant
L_tank = L - [L_eng_vac*ones(1,n_st-1), L_eng_sl];
dM_dphi = dM_dphi + k_prop*rho_prop*pi*(phi/2-th).*L_tank;
dM_dth = dM_dth - 2*k_prop*rho_prop*pi*(phi/2-th).*L_tank;
dM_dL = dM_dL + k_prop*rho_prop*pi*(phi/2-th).^2;

% Relative design perturbations
pert = 10.^[-15:-1];

% Compute forward finite difference sensitivities
disp('Forward finite differences')
tic
sens_forward = ffd(pert,phi,th,L,n_st,n_e);
toc

% Compute central finite difference sensitivities
disp('Central finite differences')
tic
sens_central = cfd(pert,phi,th,L,n_st,n_e);
toc

% Compute relative error [%]
for j = 1:n_st
    Effd_phi(j,:) = 100*(sens_forward(j,:)-dM_dphi(j))/dM_dphi(j);
    Effd_th(j,:) = 100*(sens_forward(j+n_st,:)-dM_dth(j))/dM_dth(j);
    Effd_L(j,:) = 100*(sens_forward(j+n_st*2,:)-dM_dL(j))/dM_dL(j);
    
    Ecfd_phi(j,:) = 100*(sens_central(j,:)-dM_dphi(j))/dM_dphi(j);
    Ecfd_th(j,:) = 100*(sens_central(j+n_st,:)-dM_dth(j))/dM_dth(j);
    Ecfd_L(j,:) = 100*(sens_central(j+n_st*2,:)-dM_dL(j))/dM_dL(j);
end

% Plot the results
for j = 1:n_st
    % Sensitivity wrt phi
    figure('color','w')
    subplot(3,1,1)
    semilogx(pert, Effd_phi(j,:),'ro--');
    hold on
    semilogx(pert, Ecfd_phi(j,:),'b*--');
    % Some additional lines
    semilogx(pert, zeros(size(pert)),'k--');
    semilogx(pert, ones(size(pert)),'k--');
    semilogx(pert, -ones(size(pert)),'k--');
    
    xlabel('Relative design perturbation');
    ylabel('Error [%] in dM/dphi')
    legend('Forward FD','Central FD');
    
    set(gca,'ylim',[-5 5]);
    title(sprintf('Error of finite difference sensitivities (stage %d of %d, %d engines)',n_st-(j-1),n_st,n_e))
    
    % Sensitivity wrt th
    subplot(3,1,2)
    semilogx(pert, Effd_th(j,:),'ro--');
    hold on
    semilogx(pert, Ecfd_th(j,:),'b*--');
    % Some additional lines
    semilogx(pert, zeros(size(pert)),'k--');
    semilogx(pert, ones(size(pert)),'k--');
    semilogx(pert, -ones(size(pert)),'k--');
    
    xlabel('Relative design perturbation');
    ylabel('Error [%] in dM/dth')
    legend('Forward FD','Central FD');
    
    set(gca,'ylim',[-5 5]);
    
    % Sensitivity wrt L
    subplot(3,1,3)
    semilogx(pert, Effd_L(j,:),'ro--');
    hold on
    semilogx(pert, Ecfd_L(j,:),'b*--');
    % Some additional lines
    semilogx(pert, zeros(size(pert)),'k--');
    semilogx(pert, ones(size(pert)),'k--');
    semilogx(pert, -ones(size(pert)),'k--');
    
    xlabel('Relative design perturbation');
    ylabel('Error [%] in dM/dL')
    legend('Forward FD','Central FD');
    
    set(gca,'ylim',[-5 5]);
end

end