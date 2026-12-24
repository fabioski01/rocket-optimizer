function [phi,th,L,kick_time,kick_angle] = unpack(x,n_st)
% UNPACK Split the design vector into its parts
phi = x(1:n_st);
th = x(n_st+1:2*n_st);
L = x(2*n_st+1:3*n_st);
kick_time = x(end-1);
kick_angle = x(end);
end
