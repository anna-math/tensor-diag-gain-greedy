% all experiments 
close all
clc
clear

sigVec = [0.001, 0.01, 0.1, 1, 2];
%nnVec = [50 100];
nnVec = [50];

for jj = 1:length(nnVec)
    for ii = 1:length(sigVec)
        sig = sigVec(ii);
        nn = nnVec(jj);
        [nn sig]
        exp_compare_baseline(nn,sig);
        exp_compare_fixed(nn,sig);
        exp_compare_rand_noise(nn,sig);
    end
end