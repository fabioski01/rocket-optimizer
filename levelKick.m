function kick = levelKick(fly)
% LEVELKICK Kick angle [rad] for which the flight ends horizontally.
%   fly  function that returns the trajectory for a given kick angle

kicks = deg2rad(logspace(log10(0.02),1,30));
lo = kicks(1);
for hi = kicks(2:end)
    if angleAtEnd(fly,hi) < 0, break, end
    lo = hi;
end
for i = 1:18
    mid = (lo+hi)/2;
    if angleAtEnd(fly,mid) > 0, lo = mid; else, hi = mid; end
end
kick = lo;

end

function gamma = angleAtEnd(fly,kick)
traj = fly(kick);
gamma = traj.gamma_end;
end
