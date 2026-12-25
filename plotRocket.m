function plotRocket(phi,th,L,n_st,n_e,kick_time,kick_angle,folder)
% PLOTROCKET Plot the ascent and the structural loads, and save the figures in folder.

parameters;
[~,~,res] = constraints(phi,th,L,n_st,n_e,kick_time,kick_angle);
traj = res.traj;
if ~exist(folder,'dir'), mkdir(folder); end

data = {traj.y(1,:)/1e3, traj.v_inertial/1e3, rad2deg(traj.gamma_inertial), traj.q/1e3};
labels = {'Altitude [km]','Inertial velocity [km/s]','Flight path angle [deg]','Dynamic pressure [kPa]'};
target = [h_tar/1e3, v_tar/1e3, 0, NaN];
colors = [0.16 0.47 0.84; 0.76 0.25 0.05; 0.10 0.50 0.35];

fig = figure('visible','off','color','w','position',[100 100 1000 700]);
for k = 1:4
    subplot(2,2,k); hold on; grid on
    for s = 1:n_st
        id = traj.stage == s;
        plot(traj.t(id),data{k}(id),'color',colors(s,:),'linewidth',2)
    end
    if ~isnan(target(k))
        plot([0 traj.t(end)],target(k)*[1 1],'k--')
    end
    xlabel('Time [s]'); ylabel(labels{k}); xlim([0 traj.t(end)])
    if k == 1
        names = arrayfun(@(s) sprintf('Stage %d',s),1:n_st,'UniformOutput',false);
        legend([names,{'Target'}],'Location','southeast')
    end
end
print(fig,fullfile(folder,'trajectory.png'),'-dpng','-r130'); close(fig)

fig = figure('visible','off','color','w','position',[100 100 900 700]);
loads = {res.axial/1e3, res.shear/1e3, res.bending/1e3};
labels = {'Axial force [kN]','Shear force [kN]','Bending moment [kNm]'};
for k = 1:3
    subplot(3,1,k); hold on; grid on
    plot(res.pos(:),loads{k}(:),'color',colors(1,:),'linewidth',2)
    plot([0 max(res.pos(:))],[0 0],'k-')
    ylabel(labels{k}); xlim([0 max(res.pos(:))])
end
xlabel('Distance from the nose [m]')
print(fig,fullfile(folder,'loads.png'),'-dpng','-r130'); close(fig)

end
