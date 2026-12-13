%% Run all cases (MATLAB R2020b or newer; uses exportgraphics and xline)
addpath(fileparts(mfilename('fullpath')));
case1_tdma_steady_conduction();
case2_gauss_seidel_sor();
