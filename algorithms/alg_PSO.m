function [bestval, bestx, curve_val, curve_fes] = alg_PSO(fhd, func_num, D, MaxFEs, lb, ub)
% ALG_PSO  PSO goc lam moc so sanh: trong so quan tinh giam tuyen tinh
% 0.9 -> 0.2 (Shi & Eberhart, 1999), c1 = c2 = 2, hoc tu gbest, Vmax = 0.2*(ub - lb),
% NP = 40. La alg_ATPSODE voi moi cai tien bi tat.
    [bestval, bestx, curve_val, curve_fes] = alg_ATPSODE(fhd, func_num, D, MaxFEs, lb, ub, ...
        struct('topp', false, 'vmaxa', false, 'wsr', false, 'de', false));
end
