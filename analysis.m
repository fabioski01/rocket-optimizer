% Effect of single design variables on the structural mass, and accuracy of its
% finite difference sensitivities.
clc, clear, close all

phi = [4, 4, 4]; th = [0.005, 0.005, 0.005]; L = [10, 10, 10]; % [3rd, 2nd, 1st stage]
n_st = 3; n_e = 6;

gfd_mass(phi,th,L,n_st,n_e)

range_phi = 12; range_th = 0.05; range_L = 50; n_e_range = 15;
fun_analysis_mass(phi,range_phi,0.01*range_phi,th,range_th,0.01*range_th,L,range_L,0.01*range_L,n_st,3,n_e,n_e_range)
